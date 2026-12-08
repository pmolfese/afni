#!/usr/bin/env python3
"""Run frozen M9a oracles/leakage against the C fixed ridge fit/project API.

Only reference orchestration is Python. C reconstructs each training-only fit,
then destroys caller training buffers before projection and compares its entire
owned state before/after batch and reversed single-row requests. Production
nested tuning, metrics, file provenance and CLI are intentionally not implied.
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
import cca_heldout_reference as c2
import cca_ridge_reference as ref
import test_cca_ridge as audit

REFERENCE_FIT = ref.fit
REFERENCE_PROJECT = c2.project


@dataclass(frozen=True)
class Model:
    state: object
    inputs: tuple
    native: dict


class Backend:
    def __init__(self, driver):
        self.driver = driver
        self.calls = 0
        self.comparisons = 0
        self.maximum_score_error = 0.

    def invoke(self, x, y, z, tx, ty, tz, ax, ay, px, py):
        n, p = x.shape; q = y.shape[1]; nz = 0 if z is None else z.shape[1]
        header = f'{n} {p} {q} {nz} {px} {py} {len(tx)} {ax:.17g} {ay:.17g}\n'
        blocks = [x, y]+([] if z is None else [z])+[tx, ty]+([] if tz is None else [tz])
        data = header+'\n'.join(' '.join(format(float(v), '.9g') for v in np.asarray(b, np.float32).flat) for b in blocks)+'\n'
        result = subprocess.run([str(self.driver)], input=data, capture_output=True, text=True)
        self.calls += 1
        assert 'AddressSanitizer' not in result.stderr and 'runtime error:' not in result.stderr, result.stderr
        if result.returncode:
            raise ValueError(result.stderr)
        result = json.loads(result.stdout)
        assert result['before'] == result['after'], 'C ridge projection changed frozen state'
        native = result['before']; k = native['k']
        return native, np.array(result['xs']).reshape(-1, k), np.array(result['ys']).reshape(-1, k)

    def fit(self, x, y, z=None, alpha_x=0., alpha_y=0., px=0, py=0, solver='primal'):
        # The frozen audit's second solver remains the independent SciPy dual.
        if solver == 'dual': return REFERENCE_FIT(x, y, z, alpha_x, alpha_y, px, py, solver)
        if solver != 'primal' or any(type(v) is not int or v < 0 for v in (px, py)):
            raise ValueError('invalid ridge controls')
        ax, ay = ref.penalty(alpha_x), ref.penalty(alpha_y)
        x, y = c2.matrix(x), c2.matrix(y); z = None if z is None else c2.matrix(z)
        if len(x) != len(y) or (z is not None and len(z) != len(x)):
            raise ValueError('incompatible rows')
        native, xs, ys = self.invoke(x, y, z, x, y, z, ax, ay, px, py)
        state = {key: native[key] for key in ('n', 'p', 'q', 'px', 'py', 'df', 'nuisance_rank',
                 'alpha_x', 'alpha_y', 'tau_x', 'tau_y', 'lambda_x', 'lambda_y', 'identifiability_scale', 'support_intersection')}
        state.update(nuisance=z is not None, estimator=ref.PROTOCOL['protocol'], _native=native)
        for key in ('zmean', 'zscale', 'objective_roots'):
            state[key] = np.array(native[key])
        state['rho'] = state['objective_roots']
        state['training_score_correlations'] = np.array(native['training_correlations'])
        state['flags'] = np.array(native['flags'], int)*2  # C model bits 1/2 -> C2 reference bits 2/4
        state['design_projector'] = np.array(native['design_projector']).reshape(native['nz']+1, -1)
        for block in ('x', 'y'):
            t = native[block]; p = t['p']
            state[block+'_mean'] = np.array(t['mean'])
            state[block+'_beta'] = np.array(t['beta']).reshape(native['nz']+1, p)
            state[block+'_excluded'] = np.array(t['excluded'], bool)
            state[block+'_singular'] = np.array(t['singular'])
            state[block+'_pca'] = np.array(t['pca']).reshape(p, t['retained'])
            state[block+'_weights'] = np.array(t['weight']).reshape(p, native['k'])
            state[block+'_rank'] = t['rank']; state[block+'_retained'] = t['retained']
        model = Model(MappingProxyType({key: c2.immutable(value) if isinstance(value, np.ndarray) else value
                                       for key, value in state.items()}), (x.copy(), y.copy(), None if z is None else z.copy()), native)
        # State and scores are compared with the primal oracle too, not only roots.
        expected = REFERENCE_FIT(x, y, z, ax, ay, px, py)
        for key in ('zmean', 'zscale', 'design_projector', 'rho', 'tau_x', 'tau_y', 'lambda_x', 'lambda_y', 'identifiability_scale'):
            audit.close(state[key], expected.state[key])
        assert_array_equal(state['flags'], expected.state['flags'])
        for block, value, scores in (('x', x, xs), ('y', y, ys)):
            for part in ('mean', 'beta', 'singular'):
                audit.close(state[block+'_'+part], expected.state[block+'_'+part])
            assert_array_equal(state[block+'_excluded'], expected.state[block+'_excluded'])
            actual, target = state[block+'_pca'], expected.state[block+'_pca']
            audit.close(actual@actual.T, target@target.T)
            if not np.any(state['flags']):
                audit.close(state[block+'_weights'], expected.state[block+'_weights'])
                audit.close(scores, REFERENCE_PROJECT(expected, value, block, z))
            residual = ref.residual(model, value, block, z)
            audit.close(native[block+'score_sd'], np.linalg.norm(scores, axis=0)/np.sqrt(state['df']))
            # Loadings use the raw score variance; penalized-unit variance is not 1.
            centered = residual-residual.mean(0); centered_scores = scores-scores.mean(0)
            norm = np.linalg.norm(centered, axis=0)
            valid = norm > 0
            with np.errstate(invalid='ignore', divide='ignore'):
                loading = (centered.T@centered_scores)/(norm[:, None]*np.linalg.norm(centered_scores, axis=0))
            actual_loading = np.array(native[block]['loading'], float).reshape(loading.shape)
            audit.close(actual_loading[valid], loading[valid])
            assert np.isnan(actual_loading[~valid]).all()
        actual_corr = np.array([np.corrcoef(xs[:, i], ys[:, i])[0, 1] for i in range(native['k'])])
        audit.close(state['training_score_correlations'], actual_corr)
        self.comparisons += 1
        return model

    def project(self, model, value, block, z=None):
        if not isinstance(model, Model): return REFERENCE_PROJECT(model, value, block, z)
        value = c2.matrix(value); s = model.state
        if block not in ('x', 'y') or value.shape[1] != s['p' if block == 'x' else 'q']:
            raise ValueError('invalid projection block/dimensions')
        if (z is None) != (not s['nuisance']): raise ValueError('missing/unexpected nuisance')
        z = None if z is None else c2.matrix(z)
        if z is not None and (len(z) != len(value) or z.shape[1] != len(s['zmean'])):
            raise ValueError('nuisance dimensions differ')
        x, y, trainz = model.inputs
        tx = value if block == 'x' else np.zeros((len(value), s['p']))
        ty = value if block == 'y' else np.zeros((len(value), s['q']))
        native, xs, ys = self.invoke(x, y, trainz, tx, ty, z, s['alpha_x'], s['alpha_y'], s['px'], s['py'])
        assert native == model.native, 'projection request changed reconstructed training state'
        scores = xs if block == 'x' else ys
        expected = REFERENCE_PROJECT(model, value, block, z)
        audit.close(scores, expected)
        self.maximum_score_error = max(self.maximum_score_error, float(np.max(abs(scores-expected))))
        return scores


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--driver', type=Path, required=True)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args(); driver = args.driver.resolve(strict=True)
    backend = Backend(driver)
    ref.fit = backend.fit; c2.project = backend.project
    try:
        audit.algebra(); plan, grid = audit.leakage(); audit.boundaries(plan, grid)
    finally:
        ref.fit = REFERENCE_FIT; c2.project = REFERENCE_PROJECT
    report = dict(protocol_sha256=ref.PROTOCOL_SHA256, driver=str(driver),
                  driver_sha256=hashlib.sha256(driver.read_bytes()).hexdigest(),
                  calls=backend.calls, state_comparisons=backend.comparisons, checks=audit.CHECKS,
                  reference_cases=60, outer_poisons=40, inner_poisons=150,
                  maximum_absolute_comparison_error=audit.MAXIMUM,
                  maximum_projection_formula_error=backend.maximum_score_error,
                  production_ridge_fit_project_tested=True, production_tuning_tested=False, cli_added=False)
    if args.report: args.report.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__': main()
