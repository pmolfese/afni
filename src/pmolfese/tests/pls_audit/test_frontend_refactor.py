#!/usr/bin/env python3
"""Compare PLS frontend refactors to an explicitly supplied same-build baseline.

Tables/index streams and map values must agree exactly; JSON differs only in
argv[0]. NIfTI geometry/scaling/intent are compared separately from command
history. All fixtures are synthetic and no reference files are updated.
"""
import argparse
import csv
import json
from pathlib import Path
import resource
import signal
import subprocess
import tempfile

import numpy as np
from numpy.testing import assert_array_equal
from test_cli import read_map, run, write_matrix


def snapshot(root):
    """Read numerical outputs, retaining all metadata except executable identity."""
    result = {}
    for path in sorted(root.glob('result.*')):
        if path.name.endswith('.nii'):
            values, header = read_map(path)
            result[path.name] = (values, tuple(header[a:b] for a,b in ((40,108),(112,148),(252,328))))
        elif path.suffix == '.json':
            value = json.loads(path.read_text())
            value['command' if 'command' in value else 'argv'][0] = '<explicit executable>'
            result[path.name] = value
        else:
            result[path.name] = path.read_bytes()
    return result


def compare(baseline, binary, root):
    """Exercise both estimators, all interval methods and undefined summaries."""
    rng = np.random.default_rng(2026120119)
    nsubject, ncondition = 24, 2
    subject = np.repeat(np.arange(nsubject), ncondition)
    condition = np.tile(np.arange(ncondition), nsubject)
    group = subject // 12
    n = len(subject)
    x = rng.normal(size=(n, 24)).astype(np.float32)
    y = (x[:, :4] @ rng.normal(size=(4, 2)) + rng.normal(size=(n, 2))*.3).astype(np.float32)
    write_matrix(root/'mask.nii', np.array([[1]*4+[0]*20], np.int16))
    with (root/'table.txt').open('w') as stream:
        writer = csv.writer(stream, delimiter=' ', lineterminator='\n')
        writer.writerow(['Subj','Group','Condition','Fold','Half','Inner','y0','y1','InputFile'])
        for row in range(n):
            writer.writerow([f's{subject[row]}',f'g{group[row]}',f'c{condition[row]}',
                             f'f{subject[row]%3}',f'h{subject[row]%2}',f'i{subject[row]%4}',
                             *y[row], f'{root}/input.nii[{row}]'])
    behavior = ['-mode','behavior','-behav','y0,y1']
    boot = ['-bootstrap','19','-bootstrap_seed','42','-bootstrap_save',root/'result.index']
    contrasts = ['-mode','task','-contrast','difference','SYM: +g0/c0 -g0/c1 +g1/c0 -g1/c1']
    cases = [
        ('behavior-percentile', ['-method','pls']+behavior+boot+['-cv_fold','Fold','-permute','19','-permute_save',root/'result.permutations','-permute_test'], x),
        ('behavior-cone', ['-method','pls']+behavior+boot+['-bootstrap_interval','cone','-split_half','Half'], x),
        ('behavior-nested', ['-method','pls']+behavior+boot+['-bootstrap_interval','nested','-bootstrap_inner','29'], x),
        ('task', ['-method','pls']+contrasts+boot+['-cv_fold','Fold','-permute','19','-permute_save',root/'result.permutations','-permute_test'], x),
        ('regression-fixed', ['-method','plsr']+behavior+['-pls_components','1','-cv_fold','Fold'], x),
        ('regression-nested', ['-method','plsr']+behavior+boot+['-cv_fold','Fold','-pls_components_grid','1,2,3','-inner_cv_fold','Inner'], x),
        ('regression-zero', ['-method','plsr']+behavior+boot, np.zeros_like(x)),
    ]
    deficient = np.zeros_like(x); deficient[0, 0] = 1
    cases.append(('regression-rank-loss', ['-method','plsr']+behavior+boot, deficient))
    for name, options, data in cases:
        write_matrix(root/'input.nii', data)
        arguments = options+['-mask',root/'mask.nii','-dataTableFile',root/'table.txt','-prefix',root/'result.nii']
        run(baseline, arguments)
        before = snapshot(root)
        for path in root.glob('result.*'):
            path.unlink()
        run(binary, arguments)
        after = snapshot(root)
        assert before.keys() == after.keys(), name
        for output in before:
            if output.endswith('.nii'):
                assert_array_equal(before[output][0], after[output][0], err_msg=name+': '+output)
                assert before[output][1] == after[output][1], name+': map metadata '+output
            else:
                assert before[output] == after[output], name+': '+output
        for path in root.glob('result.*'):
            path.unlink()
        print('PASS exact baseline output:', name, flush=True)


def write_failure(binary, root):
    """A size-limited uncompressed map write must fail, not report success.

    Text outputs are small; a large mostly-masked volume reaches the file-size
    limit during map writing. Ignore SIGXFSZ to exercise returned I/O errors.
    """
    shape = (32, 32, 32)
    data = np.zeros((4, np.prod(shape)), np.float32)
    data[:, 0] = [-3, -1, 1, 3]
    mask = np.zeros((1, np.prod(shape)), np.int16); mask[0, 0] = 1
    write_matrix(root/'input.nii', data, shape=shape)
    write_matrix(root/'mask.nii', mask, shape=shape)
    with (root/'table.txt').open('w') as stream:
        stream.write('Subj y InputFile\n')
        for row in range(4):
            stream.write(f's{row} {row} {root}/input.nii[{row}]\n')

    def limit_output():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (8192, 8192))

    for method in ('plsr', 'pls'):
        for path in root.glob('result.*'):
            path.unlink()
        command = [str(binary),'-method',method,'-mode','behavior','-behav','y',
                   '-mask',str(root/'mask.nii'),'-dataTableFile',str(root/'table.txt'),
                   '-prefix',str(root/'result.nii')]
        result = subprocess.run(command, capture_output=True, text=True, preexec_fn=limit_output)
        assert result.returncode != 0, ('map write failure was reported as success', method, result.stderr)
        assert 'failed writing' in result.stderr, result.stderr
        metadata = root/('result.plsr.json' if method == 'plsr' else 'result.json')
        assert metadata.exists(), 'failure occurred before map writing'
        print('PASS failed map write returns an error:', method, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin', type=Path, required=True)
    parser.add_argument('--baseline', type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='pls-refactor-') as directory:
        root = Path(directory)
        compare(args.baseline.resolve(strict=True), args.bin.resolve(strict=True), root)
        write_failure(args.bin.resolve(strict=True), root)


if __name__ == '__main__':
    main()
