#!/usr/bin/env python3
"""CCA command extraction: migration aliases, PLS boundary and exact baseline parity.

With --baseline, compare all unrestricted and nuisance fixtures to the saved
pre-extraction 3dPLS. Only executable identity and redundant selectors differ.
"""
import argparse
from pathlib import Path
import tempfile
import shlex

import numpy as np
from numpy.testing import assert_array_equal
from test_cli import run,table,write_matrix
from test_frontend_refactor import snapshot
from test_cca_inference import fixtures as full_fixtures
from test_cca_partial import fixtures as partial_fixtures
from test_cca_partial_cli import inputs


def normalized(root):
    """Normalize only the executable and optional CCA selectors, never numerical fields."""
    result=snapshot(root)
    for name,value in result.items():
        if name.endswith('.json'):
            args=value['command']
            for flag,value_expected in (('-method','cca'),('-mode','behavior')):
                if flag in args:
                    i=args.index(flag);assert args[i+1]==value_expected;del args[i:i+2]
    return result


def compare(before,after,allow_version_change=False):
    """Demand exact tables, replay streams, map values and geometry/metadata."""
    assert before.keys()==after.keys()
    for name in before:
        if name.endswith('.nii'):
            assert_array_equal(before[name][0],after[name][0]);assert before[name][1]==after[name][1]
        else:
            if name.endswith('.json') and allow_version_change and before[name]['program_version']!=after[name]['program_version']:
                assert (before[name]['program_version'],after[name]['program_version']) in (('M8c','M8d'), ('M8d','C2'))
                before[name]['program_version']=after[name]['program_version']
            assert before[name]==after[name],name


def audit(binary,root,baseline=None,allow_version_change=False):
    """Exercise both independent-row and residual-coordinate command paths."""
    cases=[(name,x,y,None,px,py,exact) for name,x,y,px,py,exact,_ in full_fixtures()]
    cases += [('partial-'+name,x,y,z,px,py,exact) for name,x,y,z,px,py,exact,_ in partial_fixtures()]
    if baseline is None:cases=[cases[3],cases[-10]]
    for name,x,y,z,px,py,exact in cases:
        if z is not None:args=inputs(root,x,y,z)
        else:
            x,y=np.asarray(x,np.float32),np.asarray(y,np.float32)
            full=np.zeros((len(x),24),np.float32);full[:,:x.shape[1]]=x
            write_matrix(root/'input.nii',full)
            write_matrix(root/'mask.nii',np.array([[1]*x.shape[1]+[0]*(24-x.shape[1])],np.int16))
            table(root/'table.txt',root/'input.nii',y)
            args=['-behav',','.join(f'y{j}' for j in range(y.shape[1])),
                  '-mask',root/'mask.nii','-dataTableFile',root/'table.txt']
        args += (['-cca_pca_x',px] if px else [])+(['-cca_pca_y',py] if py else [])
        args += ['-prefix',root/'result.nii','-permute_test',
                 *(['-permute_exact'] if exact else ['-permute','199','-permute_seed','13']),
                 '-permute_save',root/'result.indices']
        run(baseline or binary,['-method','cca','-mode','behavior',*args]);before=normalized(root)
        saved=(root/'result.indices').read_bytes()
        for path in root.glob('result.*'):path.unlink()
        run(binary,args);after=normalized(root);compare(before,after,allow_version_change)
        # The narrower option list must still terminate an inline table at
        # subsequent options, with exactly the same input ordering and fit.
        if name in ('mc-x-wide','partial-mc-x-wide'):
            for path in root.glob('result.*'):path.unlink()
            inline=args.copy();i=inline.index('-dataTableFile')
            inline[i:i+2]=['-dataTable',*shlex.split((root/'table.txt').read_text())]
            run(binary,inline);inline_result=normalized(root)
            for key in inline_result:
                if key.endswith('.json'):
                    inline_result[key]['command']=after[key]['command']
            compare(after,inline_result)
        # Old CCA exports must remain replayable without rewriting their format.
        for path in root.glob('result.*'):path.unlink()
        (root/'saved.idx').write_bytes(saved)
        replay=args.copy();i=replay.index('-permute_exact' if exact else '-permute')
        count=1 if exact else 4;del replay[i:i+count]
        i=replay.index('-permute_save');replay[i:i+2]=['-permute_load',root/'saved.idx']
        run(binary,replay)
        for suffix in ('.cca_inference.1D','.cca_permutation.1D','.cca_scores.1D'):
            assert (root/('result'+suffix)).read_bytes()==before['result'+suffix]
        for path in root.glob('result.*'):path.unlink()
        print('PASS exact CCA extraction/default/aliases/replay',name,flush=True)
    for args in (['-method','pls'],['-method','plsr'],['-mode','task']):
        run(binary,args,good=False,contains='only classical CCA')
    pls=binary.with_name('3dPLS')
    run(pls,['-method','cca','-mode','behavior'],good=False,contains='moved to 3dCCA')
    run(pls,['-method','cca','-mode','behavior','-cca_pca_x','2'],good=False,contains='moved to 3dCCA')
    helptext=run(binary,['-help']).stdout
    assert '3dCCA -behav' in helptext and 'PLS REGRESSION:' not in helptext
    assert 'CLASSICAL CCA:' not in run(pls,['-help']).stdout
    print('PASS separate command/help boundaries',flush=True)


def cluster_legacy(binary, baseline, root):
    """Compare 14 pre-C2 M8d streams/results exactly, including restricted replay."""
    from test_cca_cluster_cli import inputs as cluster_inputs
    from test_cca_restricted import fixtures
    for case in fixtures():
        args, _, _ = cluster_inputs(root, case)
        output = ['-prefix', root/'result.nii', '-permute_test']
        run(baseline, [*args, *output, '-permute_exact', '-permute_save', root/'result.indices'])
        before = normalized(root)
        (root/'saved.idx').write_bytes((root/'result.indices').read_bytes())
        for path in root.glob('result.*'): path.unlink()
        run(binary, [*args, *output, '-permute_load', root/'saved.idx', '-permute_save', root/'result.indices'])
        after = normalized(root)
        # The recorded command changes from generation to replay; all other
        # fields except the declared program version must be exactly identical.
        for name in after:
            if name.endswith('.json'): after[name]['command'] = before[name]['command']
        compare(before, after, allow_version_change=True)
        for path in root.glob('result.*'): path.unlink()
        print('PASS exact pre-C2 cluster replay', case['name'], flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--bin',type=Path,required=True)
    parser.add_argument('--baseline',type=Path)
    parser.add_argument('--cluster-baseline',type=Path,help='Saved M8d binary for 14 exact restricted replay comparisons')
    parser.add_argument('--allow-version-change',action='store_true',help='Allow only the M8c to M8d or M8d to C2 JSON version transition')
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='cca-extraction-') as folder:
        audit(args.bin.resolve(strict=True),Path(folder),args.baseline.resolve(strict=True) if args.baseline else None,args.allow_version_change)
    if args.cluster_baseline:
        with tempfile.TemporaryDirectory(prefix='cca-cluster-legacy-') as folder:
            cluster_legacy(args.bin.resolve(strict=True), args.cluster_baseline.resolve(strict=True), Path(folder))
