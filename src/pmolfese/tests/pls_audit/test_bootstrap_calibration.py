#!/usr/bin/env python3
"""Independent refit/interval oracle for dataset zero of each frozen coverage case."""
import argparse
from pathlib import Path
import numpy as np
import oracle
from calibrate_bootstrap import PROTOCOL,matrices
from test_bootstrap import run,check_summary


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--bin",required=True);parser.add_argument("--draws",type=int,default=19)
    parser.add_argument('--interval',choices=['percentile','cone'],default='percentile')
    args=parser.parse_args();binary=Path(args.bin).resolve(strict=True)
    if args.interval=='cone':
        from calibrate_cones import PROTOCOL as cone_protocol
        PROTOCOL['seed']=cone_protocol['seed']
    for sid,sc in enumerate(PROTOCOL['scenarios']):
        x,y,groups,truth,seed=matrices(sc,0,sid);ns=len(groups);nc=sc['nc'];nb=args.draws
        sub=np.repeat(np.arange(ns),nc);grp=np.repeat(groups,nc);cond=np.tile(np.arange(nc),ns)
        ids=[[str(v) for v in a] for a in (sub,grp,cond)]
        text=' '.join(map(str,[int(sc['mode']=='task'),int(sc['norm']=='covariance'),len(x),ns,len(sc['sizes']),nc,3,2,nb,seed,1]))+'\n'
        text+='\n'.join(' '.join(map(str,row)) for row in zip(sub,grp,cond))+'\n'+' '.join(map(str,x.ravel()))+'\n'
        if sc['mode']=='behavior':text+=' '.join(map(str,y.ravel()))+'\n'
        ref=oracle.task(x,*ids) if sc['mode']=='task' else oracle.behavior(x,y,*ids,sc['norm'])
        actual=run(binary,text);fits=[];status=[]
        for st,rows,values in actual.values():
            assert st==0
            fit=oracle.task(x[rows],*ids) if sc['mode']=='task' else oracle.behavior(x[rows],y[rows],*ids,sc['norm'])
            np.testing.assert_allclose(values[0],fit['r'].ravel(),rtol=1e-10,atol=1e-12)
            fits.append(fit);status.append(st)
        check_summary(binary,text,ref,fits,status,args.interval)
        print('PASS coverage dataset 0:',sc['name'],'all',nb,'refits and intervals',flush=True)


if __name__=="__main__":main()
