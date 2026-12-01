#!/usr/bin/env python3
"""Run the frozen M4d family against a production-code calibration adapter.

Build with `make -C src thd_pls_calibration`. Supply --bin and an empty --out
folder. Defaults execute the full manifest budget; --smoke uses 3 datasets and
19 draws and cannot complete the release gate. Records are flushed per dataset.
NumPy is the only Python dependency. Workers are separate processes; each C
invocation generates permutations serially, with seeds keyed to dataset ID.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np
import oracle


def synthetic(protocol, scenario, scenario_id, dataset_id, alternative):
    """Independent subject profiles under the null; rank-one effects for power.

    Shared random intercepts produce exchangeable condition dependence. Within
    each block, a shared feature factor induces correlation without coupling X
    to Y. Group variance differences preserve within-group exchangeability.
    """
    rng = np.random.default_rng(np.random.SeedSequence(
        [protocol['seed'], scenario_id, dataset_id, int(alternative)]))
    sizes = scenario['group_sizes']; ns = sum(sizes); nc = scenario['conditions']
    groups = np.repeat(np.arange(len(sizes)), sizes)
    scale = np.array(scenario['group_scales'])[groups, None, None]
    def block(width):
        common=protocol['feature_common_variance_fraction']
        subject=protocol['subject_variance_fraction']
        def correlated(shape):
            return (np.sqrt(1-common)*rng.normal(size=shape) +
                    np.sqrt(common)*rng.normal(size=(*shape[:-1], 1)))
        return scale*(np.sqrt(subject)*correlated((ns, 1, width)) +
                      np.sqrt(1-subject)*correlated((ns, nc, width)))
    x = block(protocol['features']); y = block(protocol['behaviors'])
    if scenario['mode'] == 'behavior':
        x += np.arange(nc)[None, :, None]*.3
        y += np.arange(nc)[None, :, None]*.2
        if alternative:
            x[:, :, 0] += 1.5*y[:, :, 0]
    elif alternative:
        x[:, :, 0] += 1.5*(np.arange(nc)-(nc-1)/2)[None, :]
    seed = int(rng.integers(1, 2147483647))
    return x.reshape(ns*nc, -1).astype(np.float32), y.reshape(ns*nc, -1).astype(np.float32), groups, seed


def evaluate(job):
    """Run a single reproducible dataset; retain failures instead of redrawing."""
    binary, protocol, scenario, sid, did, draws, alternative = job
    record = dict(scenario=scenario['name'], dataset=did, alternative=alternative)
    try:
        x, y, groups, seed = synthetic(protocol, scenario, sid, did, alternative)
        task = scenario['mode'] == 'task'; nc = scenario['conditions']
        head = [int(task), int(scenario['normalization']=='covariance'), len(groups),
                len(scenario['group_sizes']), nc, x.shape[1], y.shape[1], draws, seed]
        text = ' '.join(map(str,head))+'\n'+' '.join(map(str,groups))+'\n'
        text += ' '.join(format(float(z), '.9g') for z in x.ravel())+'\n'
        if not task: text += ' '.join(format(float(z), '.9g') for z in y.ravel())+'\n'
        check_oracle = did == 0 and not alternative
        proc = subprocess.run([binary]+(['--dump'] if check_oracle else []), input=text,
                              text=True, capture_output=True, env={**os.environ,'OMP_NUM_THREADS':'1'})
        if proc.returncode: raise RuntimeError(proc.stderr)
        lines = proc.stdout.splitlines(); result = list(map(float,lines[0].split()))
        if len(result)!=4 or not all(0 < p <= 1 for p in result[2:]):
            raise ValueError('invalid driver result')
        np.testing.assert_allclose(result[2:],np.array(result[:2])/(draws+1),rtol=0,atol=1e-15)
        if check_oracle:
            values = np.loadtxt(lines[1:], ndmin=2)
            subjects = [f's{i}' for i in np.repeat(np.arange(len(groups)),nc)]
            gs = [str(g) for g in np.repeat(groups,nc)]
            cs = [str(c) for c in np.tile(np.arange(nc),len(groups))]
            expected=[]
            for row in values:
                indices=row[2:].astype(int)
                fit=(oracle.task(x[indices],subjects,gs,cs) if task else
                     oracle.behavior(x,y[indices],subjects,gs,cs,scenario['normalization']))
                expected.append([fit['s']@fit['s'],fit['s'][0]])
            expected=np.array(expected)
            np.testing.assert_allclose(values[:,:2],expected,rtol=1e-10,atol=1e-12)
            counts=np.sum((expected>=expected[0]) | (expected[0]-expected <=
                          64*np.finfo(float).eps*np.maximum(expected,expected[0])),axis=0)
            np.testing.assert_array_equal(counts,result[:2])
        record.update(seed=seed, counts=result[:2], p=result[2:], oracle_checked=check_oracle)
    except Exception as exc:
        record['failure']=str(exc)
    return record


def binomial_tail(n, k, p, upper):
    """Exact binomial tail via log PMF summation; no normal approximation."""
    indices=range(k,n+1) if upper else range(k+1)
    return min(1.,math.fsum(math.exp(math.lgamma(n+1)-math.lgamma(i+1)-
        math.lgamma(n-i+1)+i*math.log(p)+(n-i)*math.log1p(-p)) for i in indices))


def bound(n,k,tail,lower):
    """Invert the binomial tail for a Clopper-Pearson confidence bound."""
    if lower and k==0: return 0.
    if not lower and k==n: return 1.
    lo,hi=0.,1.
    for _ in range(55):
        mid=(lo+hi)/2; value=binomial_tail(n,k,mid,lower)
        if (value<tail)==lower: lo=mid
        else: hi=mid
    return (lo+hi)/2


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--smoke',action='store_true')
    args=parser.parse_args()
    if args.workers<1: parser.error('--workers must be positive')
    binary=str(args.bin.resolve(strict=True)); args.out.mkdir(parents=True,exist_ok=True)
    protocol=json.loads(Path(__file__).with_name('manifest.json').read_text())['m4d_protocol']
    datasets,draws=(3,19) if args.smoke else (protocol['datasets'],protocol['draws'])
    config=dict(protocol=protocol,binary=binary,smoke=args.smoke,datasets=datasets,draws=draws,
                python=sys.version,python_executable=sys.executable,numpy=np.__version__,
                platform=platform.platform(),workers=args.workers,
                revision=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip())
    with (args.out/'config.json').open('x') as stream: json.dump(config,stream,indent=2)
    scenarios=protocol['scenarios']; jobs=[]
    for sid,sc in enumerate(scenarios):
        jobs.extend((binary,protocol,sc,sid,i,draws,False) for i in range(datasets))
    for sid in (0,10):
        jobs.extend((binary,protocol,scenarios[sid],sid,i,draws,True)
                    for i in range(3 if args.smoke else 100))
    start=time.monotonic(); records=[]
    with (args.out/'datasets.jsonl').open('x') as stream, ProcessPoolExecutor(max_workers=args.workers) as pool:
        for r in pool.map(evaluate,jobs,chunksize=10):
            records.append(r); stream.write(json.dumps(r)+'\n'); stream.flush()
            if len(records)%100==0: print(f'{len(records)}/{len(jobs)} datasets; {time.monotonic()-start:.1f}s',flush=True)
    summaries=[]
    for alternative in (False,True):
        for sc in scenarios:
            selected=[r for r in records if r['scenario']==sc['name'] and r['alternative']==alternative]
            if not selected: continue
            failures=sum('failure' in r for r in selected); n=len(selected)-failures
            endpoints=[]
            for j in range(2):
                k=sum(r['p'][j]<=protocol['alpha'] for r in selected if 'p' in r)
                lower=bound(n,k,.01/protocol['diagnostic_family_size'],True) if n else None
                endpoints.append(dict(endpoint=['omnibus_primary','leading_exploratory'][j],
                    rejections=k,n_success=n,rate=k/n if n else None,
                    ci95=[bound(n,k,.025,True),bound(n,k,.025,False)] if n else None,
                    family_lower99=lower if not alternative else None,
                    inflation_flag=lower>protocol['alpha'] if n and not alternative else None))
            summaries.append(dict(scenario=sc['name'],alternative=alternative,failures=failures,endpoints=endpoints))
    report=dict(config=config,elapsed_seconds=time.monotonic()-start,summaries=summaries,
                failures=sum('failure' in r for r in records),
                interpretation='Smoke only' if args.smoke else 'Calibration diagnostics; absence of flagged inflation is not proof of validity')
    (args.out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:report[k] for k in ('elapsed_seconds','failures','interpretation')}))
    return int(report['failures']>0)


if __name__=='__main__':
    sys.exit(main())
