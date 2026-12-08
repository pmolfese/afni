#!/usr/bin/env python3
"""Frozen M8d production null/FWER calibration; never tune or discard outcomes.

The checked JSON protocol is the authority for seeds, scenarios and budgets.
--smoke runs 3 datasets/scenario with 19 draws and can never pass the full gate.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.stats import beta
from test_cca_restricted_production import driver_fit

PROTOCOL_PATH=Path(__file__).with_name('cca_restricted_calibration_protocol.json')
PROTOCOL_SHA256='f3092e18ca2fbc7c4898c0344c84bc0f4a2d7d123b319bd04b0d6af39541f8e1'
if hashlib.sha256(PROTOCOL_PATH.read_bytes()).hexdigest()!=PROTOCOL_SHA256:
    raise RuntimeError('frozen M8d calibration protocol was modified')
PROTOCOL=json.loads(PROTOCOL_PATH.read_text())
SCENARIOS=PROTOCOL['scenarios']
SEED=PROTOCOL['seed']


def synthetic(scenario_id,dataset_id):
    """Generate the fixed cluster Gaussian/t5 model and role-saturated nuisance."""
    sc=SCENARIOS[scenario_id];g,m,p,q=(sc[k] for k in ('g','m','p','q'))
    rng=np.random.default_rng(np.random.SeedSequence([SEED,scenario_id,dataset_id]))
    if sc.get('distribution')=='t5':
        x=rng.standard_t(5,size=(g,m,p))*np.sqrt(3/5)
        y=rng.standard_t(5,size=(g,m,q))*np.sqrt(3/5)
    else:
        x=rng.normal(size=(g,m,p));y=rng.normal(size=(g,m,q))
    for j,rho in enumerate(sc['rho']):
        y[:,:,j]=rho*x[:,:,j]+np.sqrt(1-rho*rho)*y[:,:,j]
    scales=np.linspace(1,2,m)
    covariance=scales[:,None]*(.6**np.abs(np.arange(m)[:,None]-np.arange(m)))*scales[None,:]
    chol=np.linalg.cholesky(covariance)
    x=np.einsum('ab,gbp->gap',chol,x).reshape(g*m,p)
    y=np.einsum('ab,gbp->gap',chol,y).reshape(g*m,q)
    x=x@np.triu(np.eye(p)+.2*np.ones((p,p)))
    y=y@np.triu(np.eye(q)+.15*np.ones((q,q)))
    c=None;dropped=None
    if sc['nc']:
        trend=np.linspace(-1,1,g)
        c=np.column_stack((np.ones(g),trend,trend*trend))[:,:sc['nc']]
        design=np.kron(c,np.eye(m));r=design.shape[1]
        bx=np.arange(1,r*p+1).reshape(r,p)/(r*p)
        by=np.arange(1,r*q+1).reshape(r,q)[:,::-1]/(r*q)
        x+=4*design@bx+2;y+=4*design@by-3
        if sc['nc']==2:dropped=[0,g-1]
        elif sc['nc']==3:dropped=[0,g//2,g-1]
    return x.astype(np.float32),y.astype(np.float32),c,dropped


def evaluate(job):
    """Keep the identity-inclusive production result or its complete failure message."""
    binary,sid,did,draws=job
    sc=SCENARIOS[sid];x,y,c,dropped=synthetic(sid,did)
    seed=int(np.random.SeedSequence([SEED,sid,did,1]).generate_state(1)[0]%2147483647)
    record=dict(scenario=sc['name'],scenario_id=sid,dataset_id=did,seed=seed,null_start=len(sc['rho']))
    try:
        fit=driver_fit(binary,x,y,c,sc['m'],dropped,draws=draws,seed=seed,
                       px=sc.get('px',0),py=sc.get('py',0),dump=False)
        record.update({key:fit[key].tolist() for key in ('rho','count','p','p_fwer','mode_flags','test_flags')})
        record['arrangements']=fit['nperm']
        record['is_exact']=fit['is_exact']
    except Exception as error:
        record['failure']=str(error)
    return record


def summarize(records,smoke):
    """Count all datasets; failed/undefined outcomes independently fail the gate."""
    result=[];passed=not smoke
    alpha=PROTOCOL['alpha'];family=PROTOCOL['diagnostic_family']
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
                count+=int(any(p<=alpha for p in r['p_fwer'][first:]) if name=='fwer' else r['p'][first]<=alpha)
            n=len(selected)
            lower=float(beta.ppf(PROTOCOL['family_error']/family,count,n-count+1)) if count else 0.
            ci=[float(beta.ppf(.025,count,n-count+1)) if count else 0.,
                float(beta.ppf(.975,count+1,n-count)) if count<n else 1.]
            endpoints.append(dict(name=name,rejections=count,n=n,rate=count/n,ci95=ci,
                                  family_lower99=lower,inflation_flag=lower>alpha))
        power=sum(r['p_fwer'][0]<=alpha for r in valid)/len(selected) if sc['rho'] else None
        result.append(dict(scenario=sc['name'],failures=len(failed),undefined=undefined,
                           endpoints=endpoints,first_mode_power=power))
        passed &= len(selected)==PROTOCOL['datasets_per_scenario'] and not failed and not undefined and not any(e['inflation_flag'] for e in endpoints)
    return result,bool(passed)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--driver',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--smoke',action='store_true')
    args=parser.parse_args();binary=args.driver.resolve(strict=True)
    args.out.mkdir(parents=True,exist_ok=False)
    budget,draws=(3,19) if args.smoke else (PROTOCOL['datasets_per_scenario'],PROTOCOL['random_draws'])
    config=dict(protocol=PROTOCOL,protocol_sha256=PROTOCOL_SHA256,
                driver=str(binary),driver_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                adapter_sha256=hashlib.sha256(Path(__file__).with_name('test_cca_restricted_production.py').read_bytes()).hexdigest(),
                datasets_per_scenario=budget,random_draws=draws,smoke=args.smoke,workers=args.workers,
                numpy=np.__version__)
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
