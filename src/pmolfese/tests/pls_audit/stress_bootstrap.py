#!/usr/bin/env python3
"""Frozen degeneracy-policy stress audit, separate from coverage validation."""
import argparse,json,os,subprocess
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np

PROTOCOL=dict(version='m5_degeneracy_stress_v1',seed=2026113006,datasets=200,draws=499,
 cases=['small_continuous_behavior','discrete_behavior','tied_task','equal_population_behavior'],
 purpose='Report strict-policy undefined rates without redraw; equal population modes have no unique coordinate estimand even if empirical spectra separate. No coverage gate.')


def evaluate(job):
 binary,case,did,interval=job;rng=np.random.default_rng(np.random.SeedSequence([PROTOCOL['seed'],PROTOCOL['cases'].index(case),did]))
 task=case=='tied_task';nc=3 if task else 1;ns=4 if case=='small_continuous_behavior' else 8 if case in ('discrete_behavior','tied_task') else 32
 if task:
  x=np.tile([[1,0,0],[-.5,np.sqrt(.75),0],[-.5,-np.sqrt(.75),0]],(ns,1));y=np.zeros((ns*nc,2))
 elif case=='discrete_behavior':x=rng.integers(-1,2,(ns,3));y=rng.integers(-1,2,(ns,2))
 else:
  x=rng.normal(size=(ns,3));y=.6*x[:,:2]+.8*rng.normal(size=(ns,2))
 x=x.astype(np.float32);y=y.astype(np.float32);seed=int(rng.integers(1,2147483647))
 text=' '.join(map(str,[int(task),1,len(x),ns,1,nc,3,2,PROTOCOL['draws'],seed,1]))+'\n'
 text+='\n'.join(f'{i//nc} 0 {i%nc}' for i in range(len(x)))+'\n'+' '.join(map(str,x.ravel()))+'\n'
 if not task:text+=' '.join(map(str,y.ravel()))+'\n'
 proc=subprocess.run([binary],input=text,text=True,capture_output=True,env={**os.environ,'PLS_AUDIT_SUMMARY':'1','PLS_AUDIT_COVERAGE':'1','PLS_AUDIT_INTERVAL':interval,'OMP_NUM_THREADS':'1'})
 rec=dict(case=case,dataset=did,seed=seed)
 if proc.returncode:rec['failure']=proc.stderr;return rec
 lines=[np.fromstring(line,sep=' ') for line in proc.stdout.splitlines()]
 k,_,nu,_=lines[0].astype(int)
 expected=np.broadcast_to(lines[7]==0,(nu,k))
 np.testing.assert_array_equal(lines[6].reshape(nu,k),expected)
 for bound in lines[4:6]:np.testing.assert_array_equal(np.isfinite(bound.reshape(nu,k)),expected)
 if interval=='cone':np.testing.assert_array_equal(np.isfinite(lines[9]),lines[7]==0)
 rec.update(modes=int(lines[0][0]),valid_modes=int(np.sum(lines[7]==0)),flags=lines[7].astype(int).tolist(),refit_counts=lines[8].astype(int).tolist())
 return rec


def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--bin',required=True);ap.add_argument('--out',required=True);ap.add_argument('--interval',choices=['percentile','cone'],default='percentile');args=ap.parse_args()
 out=Path(args.out);out.mkdir(parents=True,exist_ok=False);(out/'protocol.json').write_text(json.dumps(dict(PROTOCOL,interval=args.interval),indent=2)+'\n')
 jobs=[(str(Path(args.bin).resolve(strict=True)),case,did,args.interval) for case in PROTOCOL['cases'] for did in range(PROTOCOL['datasets'])]
 with ProcessPoolExecutor(4) as pool:records=list(pool.map(evaluate,jobs,chunksize=10))
 (out/'datasets.jsonl').write_text(''.join(json.dumps(rec)+'\n' for rec in records))
 report={}
 for case in PROTOCOL['cases']:
  rows=[r for r in records if r['case']==case];good=[r for r in rows if 'failure' not in r]
  report[case]=dict(datasets=len(rows),reference_failures=len(rows)-len(good),modes=sum(r['modes'] for r in good),valid_modes=sum(r['valid_modes'] for r in good),refit_counts=np.sum([r['refit_counts'] for r in good],axis=0).tolist())
 (out/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':main()
