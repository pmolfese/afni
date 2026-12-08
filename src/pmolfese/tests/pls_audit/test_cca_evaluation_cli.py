#!/usr/bin/env python3
"""C2 public CLI: frozen-reference numerics/leakage, strict JSON replay and guards."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shlex
import struct
import tempfile

import numpy as np
from test_cli import run, write_matrix
from test_cca_heldout import fixture
from test_cca_evaluation import Audit, degenerate
import cca_heldout_reference as ref


class CLI(Audit):
    def __init__(self, binary, root):
        super().__init__(binary, root)
        self.replays = 0
        self.serial = 0

    def prepare(self, x, y, z, ids, units, assignments, order, px=0, py=0,
                modes=2, fixed=False, subjects=None, sources=None):
        """Write actual float32 image/table inputs and return complete CLI controls."""
        n, p = x.shape
        full = np.zeros((n, 24), np.float32); full[:, :p] = x
        write_matrix(self.root/'input.nii', full)
        write_matrix(self.root/'mask.nii', np.array([[1]*p+[0]*(24-p)], np.int16))
        alias = self.root/'alias.nii'
        if not alias.exists(): alias.symlink_to(self.root/'input.nii')
        subjects = units if subjects is None else subjects
        sources = [f'{self.root}/input.nii[{i}]' for i in range(n)] if sources is None else sources
        yn = [f'y{j}' for j in range(y.shape[1])]
        zn = [] if z is None else [f'z{j}' for j in range(z.shape[1])]
        lines = [' '.join(['ID', 'Subj', 'Unit', 'Fold', *yn, *zn, 'InputFile'])]
        for i in range(n):
            values = list(np.asarray(y[i], np.float32)) + ([] if z is None else list(np.asarray(z[i], np.float32)))
            lines.append(' '.join([ids[i], subjects[i], units[i], assignments[i]]+
                                  [format(float(v), '.9g') for v in values]+[sources[i]]))
        (self.root/'table.txt').write_text('\n'.join(lines)+'\n')
        args = ['-dataTableFile', self.root/'table.txt', '-mask', self.root/'mask.nii',
                '-behav', ','.join(yn), '-row_id', 'ID', '-eval_unit', 'Unit',
                '-eval_fold', 'Fold', '-eval_modes', str(modes)]
        args += ['-eval_fixed'] if fixed else ['-eval_order', ','.join(order)]
        if px: args += ['-cca_pca_x', str(px)]
        if py: args += ['-cca_pca_y', str(py)]
        if zn: args += ['-nuisance', ','.join(zn)]
        return args

    def command(self, args, good=True, contains=None):
        """Every command has a new prefix; failures must leave no output."""
        self.serial += 1
        prefix = self.root/f'run{self.serial}'
        run(self.driver, [*args, '-prefix', str(prefix)+'.nii.gz'], good=good, contains=contains)
        outputs = list(self.root.glob(prefix.name+'.*'))
        if not good:
            self.negative += 1
            assert not outputs, outputs
            return None
        output = self.root/(prefix.name+'.cca_eval.json')
        assert outputs == [output], outputs
        self.last_output = output
        return json.loads(output.read_text())

    def invoke(self, *args, **kwargs):
        good = kwargs.pop('good', True)
        contains = kwargs.pop('contains', None)
        self.calls += 1
        return self.command(self.prepare(*args, **kwargs), good, contains)

    def replay(self, args, record):
        result = self.command([*args, '-eval_load', record])
        assert self.last_output.read_bytes() == record.read_bytes()
        self.replays += 1
        return result


def numerical(a):
    x, y, z, ids, units, labels, order, plans = fixture()
    for nz in (None, z):
        for px, py in ((0, 0), (2, 2)):
            args = a.prepare(x, y, nz, ids, units, labels, order, px, py)
            base = a.command(args); record = a.last_output
            a.compare(base, x, y, nz, ids, units, labels, order, px, py)
            assert base['format'] == '3dCCA_EVALUATION' and base['version'] == 1
            assert base['protocol'] == ref.PROTOCOL['protocol']
            assert base['xnames'] == [f'voxel_{j}' for j in range(x.shape[1])]
            np.testing.assert_array_equal(np.array(base['x']).reshape(x.shape), x)
            a.replay(args, record)
            for f, split in enumerate(plans):
                for block in ('x', 'y', 'z'):
                    if block == 'z' and nz is None: continue
                    xx, yy, zz = x.copy(), y.copy(), z.copy()
                    target = dict(x=xx, y=yy, z=zz)[block]
                    target[split.test] += np.arange(target[split.test].size).reshape(target[split.test].shape)+40
                    changed = a.invoke(xx, yy, zz if nz is not None else None, ids, units, labels, order, px, py)
                    assert changed['folds'][f]['model'] == base['folds'][f]['model']
                    if block == 'x': assert changed['folds'][f]['ys'] == base['folds'][f]['ys']
                    if block == 'y': assert changed['folds'][f]['xs'] == base['folds'][f]['xs']
                    a.compare(changed, xx, yy, zz if nz is not None else None, ids, units, labels, order, px, py)
    fixed = ['test' if v == order[0] else 'train' for v in labels]
    args = a.prepare(x, y, z, ids, units, fixed, ['train', 'test'], fixed=True)
    result = a.command(args); a.replay(args, a.last_output)
    a.compare(result, x, y, z, ids, units, fixed, ['train', 'test'], fixed=True)
    unequal = [f'u{i}' for i in range(48)]; unequal[1:3] = ['u0']*2
    result = a.invoke(x, y, z, ids, unequal, fixed, ['train', 'test'], fixed=True)
    a.compare(result, x, y, z, ids, unequal, fixed, ['train', 'test'], fixed=True)
    labels2 = ['f0' if i < 6 else 'f1' if i < 15 else 'f2' if i < 30 else 'f3' for i in range(48)]
    result = a.invoke(x, y, z, ids, units, labels2, order)
    a.compare(result, x, y, z, ids, units, labels2, order)
    values = np.array([f['values'][0] for f in result['folds']])
    sizes = np.array([len(f['test']) for f in result['folds']])
    assert abs(np.average(values, weights=sizes)-result['mean'][0]) > 1e-4
    print('PASS full/PCA ordinary/nuisance, fixed/unequal grouped evaluation, 40 held-out poisons and JSON replay', flush=True)


def failure_replay(a):
    """Undefined/failed folds are reproducible records, not silently omitted."""
    x, y, z, ids, units, labels, order, plans = fixture()
    for kind in ('all-failed', 'project-failed', 'constant-test'):
        xx, zz = x.copy(), z.copy()
        if kind == 'all-failed': xx[:] = 0
        elif kind == 'project-failed': zz[plans[0].train, 0] = 0
        else: xx[plans[0].test] = 1; zz = None
        args = a.prepare(xx, y, zz, ids, units, labels, order)
        result = a.command(args); a.replay(args, a.last_output)
        assert result['mean'][0] is None
    print('PASS exact failed-fit, failed-projection and undefined-metric replay', flush=True)


def replace(args, option, value=None):
    out = args.copy(); i = out.index(option)
    if value is None: del out[i:i+2]
    else: out[i+1] = value
    return out


def negatives(a):
    x, y, z, ids, units, labels, order, _ = fixture()
    base = (x, y, z, ids, units, labels, order)
    args = a.prepare(*base)
    a.command(args); record = a.last_output
    for missing in ('-eval_unit', '-eval_fold', '-eval_modes', '-row_id', '-eval_order'):
        a.command(replace(args, missing), False, 'evaluation requires')
    for extra in (['-eval_fixed'], ['-eval_modes', '2'], ['-eval_order', 'f0,f1,f2,f3'],
                  ['-cluster', 'Unit'], ['-cluster_intercepts'], ['-cluster_nuisance', 'z0'],
                  ['-member_role', 'ID'], ['-cluster_drop', 'u0'], ['-permute', '9'],
                  ['-permute_exact'], ['-permute_seed', '2'], ['-permute_save', a.root/'unused.idx'],
                  ['-permute_load', record], ['-permute_test']):
        a.command([*args, *extra], False)
    for flag, value in (('-eval_modes', '0'), ('-eval_modes', '1.5'), ('-eval_modes', '999999999999'),
                        ('-cca_pca_x', '-1'), ('-rank_tol', 'nan')):
        changed = replace(args, flag, value) if flag in args else [*args, flag, value]
        a.command(changed, False)
    for flag, value in (('-eval_order', 'f0,f0,f2,f3'), ('-eval_order', 'f0,f1,f2,f3,empty'),
                        ('-eval_order', 'f0,f1,f2'), ('-eval_unit', 'missing'), ('-eval_fold', 'missing'),
                        ('-row_id', 'Subj'), ('-behav', 'y0,y0'), ('-nuisance', 'z0,z0')):
        a.command(replace(args, flag, value), False)
    a.invoke(x, y, z, ids, units, ['f1']+labels[1:], order, good=False, contains='unit split')
    a.invoke(*base, subjects=['same']*48, good=False, contains='subject identity')
    small = ['test' if u == 'u0' else 'train' for u in units]
    a.invoke(x, y, z, ids, units, small, ['train', 'test'], fixed=True, good=False)
    sources = [f'{a.root}/input.nii[{i}]' for i in range(48)]
    sources[3] = f'{a.root}/alias.nii[0]'
    a.invoke(*base, sources=sources, good=False, contains='source selection crosses')
    # Every byte of inputs/state is bound, beyond source paths and dimensions.
    for block in ('x', 'y', 'z'):
        xx, yy, zz = x.copy(), y.copy(), z.copy()
        dict(x=xx, y=yy, z=zz)[block][0, 0] += 1
        changed = a.prepare(xx, yy, zz, ids, units, labels, order)
        a.command([*changed, '-eval_load', record], False, 'replay mismatch')
    args = a.prepare(*base)
    # Changed selected voxels or a common affine remain valid inputs but cannot replay.
    maskfile = a.root/'mask.nii'; original_mask = maskfile.read_bytes()
    write_matrix(maskfile, np.array([[0]+[1]*4+[0]*19], np.int16))
    a.command([*args, '-eval_load', record], False, 'replay mismatch')
    maskfile.write_bytes(original_mask)
    originals = {path: path.read_bytes() for path in (a.root/'input.nii', maskfile)}
    for path, data in originals.items():
        raw = bytearray(data)
        struct.pack_into('<f', raw, 268, 10.)  # qoffset_x
        struct.pack_into('<f', raw, 292, 10.)  # sform translation_x
        path.write_bytes(raw)
    a.command([*args, '-eval_load', record], False, 'replay mismatch')
    for path, data in originals.items(): path.write_bytes(data)
    for flag, value in (('-behav', 'y1,y0,y2'), ('-nuisance', 'z1,z0'),
                        ('-eval_order', 'f1,f0,f2,f3'), ('-eval_modes', '3')):
        a.command([*replace(args, flag, value), '-eval_load', record], False, 'replay mismatch')
    for extra in (['-cca_pca_x', '2'], ['-rank_tol', '1e-9']):
        a.command([*args, *extra, '-eval_load', record], False, 'replay mismatch')
    original = (a.root/'table.txt').read_text()
    for text in (original.replace('r0 ', 'changed ', 1),
                 original.replace(' u0 ', ' renamed ', 6),
                 original.replace(' f0 ', ' temp ').replace(' f1 ', ' f0 ').replace(' temp ', ' f1 '),
                 '\n'.join([original.splitlines()[0], *original.splitlines()[1:][::-1]])+'\n'):
        (a.root/'table.txt').write_text(text)
        a.command([*args, '-eval_load', record], False)
    (a.root/'table.txt').write_text(original)
    # Same resolved source aliases are accepted; a new canonical file is not.
    (a.root/'table.txt').write_text(original.replace('/input.nii[', '/alias.nii['))
    a.replay(args, record)
    (a.root/'copy.nii').write_bytes((a.root/'input.nii').read_bytes())
    (a.root/'table.txt').write_text(original.replace('/input.nii[', '/copy.nii['))
    a.command([*args, '-eval_load', record], False, 'replay mismatch')
    (a.root/'table.txt').write_text(original)
    # Tampered state, unsupported/legacy formats, truncation and trailing data.
    saved = record.read_bytes(); bad = a.root/'bad.json'
    start = saved.index(b'"weight":[')+len(b'"weight":[')
    end = saved.index(b',', start)
    tampered_weight = saved[:start]+b'999'+saved[end:]
    for payload in (saved+b'\n', saved[:-1], saved.replace(b'"version":1', b'"version":2', 1),
                    tampered_weight, b'3dCCA_CLUSTERS 1\n', b'3dPLS_CCA_RESIDUAL 1\n', b''):
        bad.write_bytes(payload)
        a.command([*args, '-eval_load', bad], False, 'replay mismatch')
    a.command([*args, '-eval_load', a.root/'missing.json'], False, 'cannot open')
    # Existing output and replay/output aliases must be preserved, even with overwrite enabled.
    prefix = str(record)[:-len('.cca_eval.json')]
    run(a.driver, [*args, '-prefix', prefix], good=False, contains='already exists')
    assert record.read_bytes() == saved; a.negative += 1
    link = a.root/'collision.cca_eval.json'; link.symlink_to(record)
    run(a.driver, [*args, '-eval_load', record, '-prefix', a.root/'collision'], good=False)
    assert record.read_bytes() == saved; a.negative += 1
    # Inline tables terminate at the new options too.
    inline = args.copy(); i = inline.index('-dataTableFile')
    inline[i:i+2] = ['-dataTable', *shlex.split(original)]
    a.replay(inline, record)
    assert not (a.root/'unused.idx').exists()
    for block in ('x', 'y', 'z'):
        xx, yy, zz = x.copy(), y.copy(), z.copy()
        dict(x=xx, y=yy, z=zz)[block][0, 0] = np.nan
        if block == 'x':
            # AFNI's standard volume extractor replaces invalid floats with zero.
            # C2 binds the delivered float32 analysis values, not raw file bytes.
            result = a.invoke(xx, yy, zz, ids, units, labels, order)
            assert result['x'][0] == 0.
            sanitized = a.last_output; xx[0, 0] = 0
            a.replay(a.prepare(xx, yy, zz, ids, units, labels, order), sanitized)
        else:
            a.invoke(xx, yy, zz, ids, units, labels, order, good=False)
    print('PASS CLI scope, grouping, provenance/value/schema/geometry changes, tampering, collisions and inline replay', flush=True)


def examples(a):
    """Execute all three published C2 commands against generated example maps."""
    helptext = run(a.driver, ['-help']).stdout
    body = helptext.split("cat > evaluation.txt <<'EOF'\n", 1)[1].split('\nEOF', 1)[0]
    def compressed_matrix(path, values):
        scratch = a.root/'example.nii'
        write_matrix(scratch, values)
        path.write_bytes(gzip.compress(scratch.read_bytes()))
    x, *_ = fixture()
    rows = body.splitlines()
    for i, row in enumerate(rows[1:]):
        values = np.zeros((1, 24), np.float32); values[0, :4] = x[i]
        compressed_matrix(a.root/row.split()[-1], values)
    (a.root/'evaluation.txt').write_text(body+'\n')
    compressed_matrix(a.root/'group_mask.nii.gz', np.array([[1]*4+[0]*20], np.int16))
    text = helptext.split('5a. Prespecified', 1)[1].split('Ridge CCA with nested', 1)[0].replace('\\\n', '')
    for line in text.splitlines():
        if not line.lstrip().startswith('3dCCA '): continue
        command = shlex.split(line)[1:]
        for flag in ('-dataTableFile', '-mask', '-eval_load', '-prefix'):
            if flag in command:
                i = command.index(flag); command[i+1] = a.root/command[i+1]
        # Table paths resolve against cwd, so make example sources absolute.
        table = body
        for row in rows[1:]:
            name = row.split()[-1]; table = table.replace(name, str(a.root/name))
        (a.root/'evaluation.txt').write_text(table+'\n')
        run(a.driver, command)
    assert (a.root/'holdout.cca_eval.json').read_bytes() == (a.root/'holdout_replay.cca_eval.json').read_bytes()
    print('PASS three help examples including written-out table and serialized replay', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin', required=True, type=Path)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args(); binary = args.bin.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix='cca-c2-cli-') as tmp:
        a = CLI(binary, Path(tmp))
        numerical(a); degenerate(a); failure_replay(a); negatives(a); examples(a)
    report = dict(binary=str(binary), binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                  protocol_sha256=ref.PROTOCOL_SHA256, commands=a.serial, negative_cases=a.negative,
                  exact_replays=a.replays, heldout_poisons=40, help_examples=3,
                  maximum_absolute_score_error=a.maximum)
    if args.report: args.report.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__': main()
