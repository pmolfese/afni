#!/usr/bin/env python3
"""Run the frozen C2 reference/leakage suite against THD_cca_train C state.

The test-only adapter reconstructs a fit per process, then destroys its training
buffers and exercises full-batch and reversed single-row projections on that
same fit. Every state field is emitted before/after. Python retains no C pointers.
The reference, its protocol and tolerances are not modified on disk.
"""
import argparse
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import subprocess
from types import MappingProxyType

import numpy as np
from numpy.testing import assert_array_equal
import cca_heldout_reference as ref
import test_cca_heldout as audit


@dataclass(frozen=True)
class Model:
    state: object
    inputs: tuple
    native: dict


class Backend:
    def __init__(self, driver):
        self.driver = driver
        self.calls = 0

    def invoke(self, x, y, z, tx, ty, tz, px=0, py=0):
        """Transport float matrices; projection itself occurs in the C adapter."""
        n, p = x.shape; q = y.shape[1]; nz = 0 if z is None else z.shape[1]
        assert len(y) == n and len(tx) == len(ty)
        header = f'{n} {p} {q} {nz} {px} {py} {len(tx)}\n'
        blocks = [x, y] + ([] if z is None else [z]) + [tx, ty] + ([] if tz is None else [tz])
        data = header+'\n'.join(' '.join(format(float(v), '.9g') for v in np.asarray(b, np.float32).flat) for b in blocks)+'\n'
        result = subprocess.run([str(self.driver)], input=data, capture_output=True, text=True)
        self.calls += 1
        assert 'AddressSanitizer' not in result.stderr and 'runtime error:' not in result.stderr, result.stderr
        if result.returncode:
            # Map diagnostics to the reference adapter's stable error categories.
            message = result.stderr
            for old, new in [('requires nonzero residual rank in both blocks', 'zero training feature rank'),
                             ('PCA cap splits a tied singular subspace', 'tied PCA cutoff'),
                             ('training nuisance leaves fewer than two residual dimensions', 'insufficient training residual dimension')]:
                message = message.replace(old, new)
            raise ValueError(message)
        result = json.loads(result.stdout)
        assert result['before'] == result['after'], 'projection mutated frozen C state'
        k = result['before']['k']
        return result['before'], np.array(result['xs']).reshape(-1, k), np.array(result['ys']).reshape(-1, k)

    def fit(self, x, y, z=None, px=0, py=0):
        """Expose the C model through the existing reference suite's shape API."""
        x, y = ref.matrix(x), ref.matrix(y)
        z = None if z is None else ref.matrix(z)
        # These adapter-only shape checks cannot be encoded by its compact
        # wire format. C pointer/count guards are exercised by test_cca.c.
        if len(x) < 3: raise ValueError('insufficient training residual dimension')
        if px < 0 or py < 0: raise ValueError('invalid PCA caps')
        native, _, _ = self.invoke(x, y, z, x, y, z, px, py)
        s = {key: native[key] for key in ('n', 'p', 'q', 'px', 'py', 'df', 'nuisance_rank', 'forced')}
        s.update(nuisance=z is not None, _native=native)
        for key in ('zmean', 'zscale', 'rho'): s[key] = np.array(native[key], float)
        w = native['nz']+1
        s['design_projector'] = np.array(native['design_projector']).reshape(w, w)
        # The established C model uses ZERO=1/TIED=2; C2 metric bits are 2/4.
        s['flags'] = np.array(native['flags'], int)*2
        for block in ('x', 'y'):
            t = native[block]
            s[block+'_mean'] = np.array(t['mean'])
            s[block+'_beta'] = np.array(t['beta']).reshape(w, t['p'])
            s[block+'_excluded'] = np.array(t['excluded'], bool)
            s[block+'_singular'] = np.array(t['singular'])
            s[block+'_pca'] = np.array(t['pca']).reshape(t['p'], t['retained'])
            s[block+'_weights'] = np.array(t['weight']).reshape(t['p'], native['k'])
            s[block+'_rank'], s[block+'_retained'] = t['rank'], t['retained']
        return Model(MappingProxyType({k: ref.immutable(v) if isinstance(v, np.ndarray) else v for k, v in s.items()}),
                     (x.copy(), y.copy(), None if z is None else z.copy()), native)

    def project(self, model, value, block, z=None):
        value = ref.matrix(value)
        if value.shape[1] != model.state['p' if block == 'x' else 'q']:
            raise ValueError('held-out feature dimensions differ')
        if model.state['nuisance'] and z is None: raise ValueError('missing held-out nuisance')
        if not model.state['nuisance'] and z is not None: raise ValueError('unexpected held-out nuisance')
        tx = value if block == 'x' else np.zeros((len(value), model.state['p']))
        ty = value if block == 'y' else np.zeros((len(value), model.state['q']))
        native, xs, ys = self.invoke(*model.inputs, tx, ty, z, model.state['px'], model.state['py'])
        assert native == model.native, 'held-out changes altered fitted C state'
        return xs if block == 'x' else ys


def reference_state(backend, python_fit, python_project, x, y, z, plans):
    """Compare all identifiable state, PCA subspaces and held-out scores directly."""
    max_error = 0.
    for nuisance in (False, True):
        for px, py in ((0, 0), (2, 2)):
            for split in plans:
                train, test = split.train, split.test
                zz = z[train] if nuisance else None; tz = z[test] if nuisance else None
                expected = python_fit(x[train], y[train], zz, px, py)
                actual = backend.fit(x[train], y[train], zz, px, py)
                for key, value in expected.state.items():
                    if key.endswith('_pca'):
                        other = actual.state[key]
                        audit.close(other@other.T, value@value.T)
                    else:
                        audit.close(actual.state[key], value)
                for block, data in [('x', x), ('y', y)]:
                    scores = backend.project(actual, data[test], block, tz)
                    other = python_project(expected, data[test], block, tz)
                    audit.close(scores, other)
                    max_error = max(max_error, float(np.max(abs(scores-other))))
    audit.checked('16 C frozen-state/PCA-subspace and held-out-score comparisons to frozen Python reference')
    return max_error


def wide_cases(backend, python_fit, python_project):
    """Exercise original-row residual df, wide PCA, unit roots and rank loss."""
    rng = np.random.default_rng(ref.PROTOCOL['seed']+2)
    maximum = 0.
    for name, n, p, q, nz, px, py in [
        ('wide-pca', 18, 32, 5, 2, 3, 2),
        ('wide-unit', 18, 32, 1, 2, 0, 0),
        ('minimum-df', 4, 6, 1, 1, 1, 0),
        ('duplicate-features', 24, 4, 3, 0, 0, 0)]:
        x = ref.matrix(rng.normal(size=(n+6, p)))
        y = ref.matrix(rng.normal(size=(n+6, q)))
        z = ref.matrix(rng.normal(size=(n+6, nz))) if nz else None
        if name == 'duplicate-features':
            x = np.column_stack((x, x[:, 0], np.ones(len(x))))
        trainz, testz = (None, None) if z is None else (z[:n], z[n:])
        expected = python_fit(x[:n], y[:n], trainz, px, py)
        actual = backend.fit(x[:n], y[:n], trainz, px, py)
        assert actual.state['df'] == n-(nz+1)
        assert actual.state['x_rank'] == expected.state['x_rank']
        assert actual.state['y_rank'] == expected.state['y_rank']
        assert_array_equal(actual.state['flags'], expected.state['flags'])
        audit.close(actual.state['rho'], expected.state['rho'])
        for block, data in [('x', x), ('y', y)]:
            audit.close(actual.state[block+'_weights'], expected.state[block+'_weights'])
            scores = backend.project(actual, data[n:], block, testz)
            other = python_project(expected, data[n:], block, testz)
            audit.close(scores, other)
            maximum = max(maximum, float(np.max(abs(scores-other))))
    audit.checked('four wide/PCA/unit-root/minimum-df/duplicate-feature held-out cases')
    return maximum


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--driver', type=Path, required=True)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    backend = Backend(args.driver.resolve(strict=True))
    x, y, z, ids, units, labels, order, plans = audit.fixture()
    original_fit, original_project = ref.fit, ref.project
    maximum = reference_state(backend, original_fit, original_project, x, y, z, plans)
    maximum = max(maximum, wide_cases(backend, original_fit, original_project))
    # Run exactly the already-frozen numerical/leakage/degeneracy suite with
    # C fitting/projection. Group planning and evaluation metrics stay Python;
    # no production fold orchestration or metric implementation is claimed.
    ref.fit, ref.project = backend.fit, backend.project
    try:
        audit.numerical_reference(x, y, z, plans)
        audit.leakage(x, y, z, plans)
        audit.folds_and_boundaries(x, y, z, ids, units, labels, order, plans)
        audit.degenerate_and_metrics(x, y, z, plans)
    finally:
        ref.fit, ref.project = original_fit, original_project
    report = dict(protocol_sha256=ref.PROTOCOL_SHA256, driver=str(backend.driver),
                  driver_sha256=hashlib.sha256(backend.driver.read_bytes()).hexdigest(),
                  adapter_calls=backend.calls, maximum_absolute_heldout_score_error=maximum,
                  checks=audit.CHECKS, production_training_and_projection_tested=True,
                  production_fold_orchestration_or_metrics_tested=False)
    if args.report: args.report.write_text(json.dumps(report, indent=2)+'\n')
    print(f'PASS {backend.calls} C adapter calls; maximum held-out score error {maximum:.3g}', flush=True)


if __name__ == '__main__':
    main()
