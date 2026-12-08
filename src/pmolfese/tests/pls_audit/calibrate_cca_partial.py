#!/usr/bin/env python3
"""Frozen M8c partial CCA production calibration; full runs are 8 x 2000 x 1999 draws.

--smoke executes three datasets/scenario and 19 random draws, never a gate.
Failures/undefined outcomes are retained. No adaptive seeds, budgets or retries.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.stats import beta
from test_cca_partial import driver_fit

SEED, DATASETS, DRAWS, ALPHA, FAMILY = 2026120217, 2000, 1999, .05, 16
SCENARIOS = [
    dict(name='gaussian_null_equal',p=3,q=3,rho=[]),
    dict(name='gaussian_null_x_wide',p=5,q=3,rho=[]),
    dict(name='gaussian_null_y_wide',p=3,q=5,rho=[]),
    dict(name='gaussian_rank_one',p=5,q=3,rho=[.8]),
    dict(name='gaussian_rank_two',p=5,q=3,rho=[.85,.6]),
    dict(name='t5_null',p=5,q=3,rho=[],distribution='t5'),
    dict(name='pca_null',p=10,q=8,rho=[],px=5,py=3),
    dict(name='pca_rank_one',p=10,q=8,rho=[.8],px=5,py=3),
]


def synthetic(scenario_id, dataset_id):
    """Independent rows; cross-block population rank is fixed before PCA fitting."""
    sc=SCENARIOS[scenario_id]
    rng=np.random.default_rng(np.random.SeedSequence([SEED,scenario_id,dataset_id]))
    if sc.get('distribution')=='t5':
        x=rng.standard_t(5,size=(60,sc['p']))*np.sqrt(3/5)
        y=rng.standard_t(5,size=(60,sc['q']))*np.sqrt(3/5)
    else:
        x=rng.normal(size=(60,sc['p']));y=rng.normal(size=(60,sc['q']))
    for j,rho in enumerate(sc['rho']): y[:,j]=rho*x[:,j]+np.sqrt(1-rho*rho)*y[:,j]
    if sc.get('px') and sc['rho']:
        x[:,0]*=4;y[:,0]*=4
    # Fixed nonsingular within-block transforms preserve population rank while
    # exposing unequal covariance and the coefficient null-space requirement.
    x=x@np.triu(np.eye(sc['p'])+.2*np.ones((sc['p'],sc['p'])))
    y=y@np.triu(np.eye(sc['q'])+.15*np.ones((sc['q'],sc['q'])))
    # Fixed design and coefficients do not use or adapt to the realized errors.
    trend=np.linspace(-1,1,60)
    z=np.column_stack((trend, np.arange(60)%2, trend*trend)).astype(np.float32)
    bx=np.arange(1,3*sc['p']+1).reshape(3,sc['p'])/(3*sc['p'])
    by=np.arange(1,3*sc['q']+1).reshape(3,sc['q'])[:,::-1]/(3*sc['q'])
    x+=4*z@bx+2;y+=4*z@by-3
    return x.astype(np.float32),y.astype(np.float32),z


def evaluate(job):
    """Use production AFNI permutation generation and CCA inference for one dataset."""
    binary,scenario_id,dataset_id,draws=job
    sc=SCENARIOS[scenario_id];x,y,z=synthetic(scenario_id,dataset_id)
    seed=int(np.random.SeedSequence([SEED,scenario_id,dataset_id,1]).generate_state(1)[0]%2147483647)
    row=dict(scenario=sc['name'],scenario_id=scenario_id,dataset_id=dataset_id,seed=seed)
    try:
        fit=driver_fit(binary,x,y,z,draws=draws,seed=seed,px=sc.get('px',0),py=sc.get('py',0),dump=False)
        row.update({key:fit[key].tolist() for key in ('rho','p','p_fwer','mode_flags','test_flags')})
        row['null_start']=len(sc['rho'])
    except Exception as error: row['failure']=str(error)
    return row


def summarize(records, smoke):
    """Apply unchanged one-sided exact binomial inflation diagnostics to all outcomes."""
    result=[];passed=not smoke
    for sc in SCENARIOS:
        selected=[r for r in records if r['scenario']==sc['name']]
        failed=[r for r in selected if 'failure' in r]
        valid=[r for r in selected if 'failure' not in r]
        undefined=sum(any(r['test_flags']) or not np.isfinite(r['p_fwer']).all() for r in valid)
        endpoints=[]
        for name in ('fwer','first_true_null_raw'):
            count=0
            for r in valid:
                first=r['null_start']
                count+=int(any(p<=ALPHA for p in r['p_fwer'][first:]) if name=='fwer' else r['p'][first]<=ALPHA)
            n=len(selected)  # failed/undefined datasets are never silently removed
            lower=float(beta.ppf(.01/FAMILY,count,n-count+1)) if count else 0.
            ci=[float(beta.ppf(.025,count,n-count+1)) if count else 0.,
                float(beta.ppf(.975,count+1,n-count)) if count<n else 1.]
            endpoints.append(dict(name=name,rejections=count,n=n,rate=count/n,
                                  ci95=ci,family_lower99=lower,inflation_flag=lower>ALPHA))
        power=(sum(r['p_fwer'][0]<=ALPHA for r in valid)/len(selected)) if sc['rho'] else None
        result.append(dict(scenario=sc['name'],failures=len(failed),undefined=undefined,
                           endpoints=endpoints,first_mode_power=power))
        passed &= len(selected)==DATASETS and not failed and not undefined and not any(e['inflation_flag'] for e in endpoints)
    return result,bool(passed)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--driver',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--smoke',action='store_true')
    args=parser.parse_args();args.out.mkdir(parents=True,exist_ok=False)
    binary=args.driver.resolve(strict=True)
    budget,draws=(3,19) if args.smoke else (DATASETS,DRAWS)
    config=dict(seed=SEED,datasets_per_scenario=budget,draws=draws,alpha=ALPHA,family=FAMILY,
                scenarios=SCENARIOS,smoke=args.smoke,driver=str(binary),
                driver_sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
    (args.out/'config.json').write_text(json.dumps(config,indent=2)+'\n')
    records=[];start=time.monotonic()
    jobs=((str(binary),s,d,draws) for s in range(len(SCENARIOS)) for d in range(budget))
    with (args.out/'datasets.jsonl').open('w') as stream,ProcessPoolExecutor(max_workers=args.workers) as pool:
        for record in pool.map(evaluate,jobs,chunksize=4):
            records.append(record);stream.write(json.dumps(record)+'\n');stream.flush()
            if len(records)%100==0 or len(records)==budget*len(SCENARIOS):
                print(f'{len(records)}/{budget*len(SCENARIOS)} datasets; {time.monotonic()-start:.1f}s',flush=True)
    results,passed=summarize(records,args.smoke)
    report=dict(config=config,complete=True,passed=passed,elapsed_seconds=time.monotonic()-start,results=results)
    (args.out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(dict(passed=passed,smoke=args.smoke,results=results)),flush=True)
    return int(not args.smoke and not passed)


if __name__=='__main__':
    raise SystemExit(main())
