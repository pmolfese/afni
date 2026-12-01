#!/usr/bin/env python3
"""Subject-separated PLS fits/projection, split stability and leakage oracle."""
import argparse
import csv
import json
from pathlib import Path
import tempfile
import numpy as np
import oracle
from test_cli import run, write_matrix
from test_bootstrap import align


def fitted(x,y,g,c,train,mode,norm):
    """Independent training-only cell transforms in predeclared axis order."""
    nc=int(c.max())+1;ng=int(g.max())+1
    cells=[train & (g==gg) & (c==cc) for gg in range(ng) for cc in range(nc)]
    valid=np.ones(x.shape[1],bool)
    if mode=='behavior':
        for cell in cells:valid &= np.ptp(x[cell],axis=0)!=0
    xx=x[:,valid].astype(float);yy=y.astype(float);xm=[];xs=[];ym=[];ys=[];blocks=[]
    if mode=='behavior':
        for cell in cells:
            xm.append(xx[cell].mean(0));ym.append(yy[cell].mean(0))
            xs.append(xx[cell].std(0,ddof=1) if norm=='correlation' else np.ones(xx.shape[1]))
            ys.append(yy[cell].std(0,ddof=1) if norm=='correlation' else np.ones(yy.shape[1]))
            blocks.append(((yy[cell]-ym[-1])/ys[-1]).T @ ((xx[cell]-xm[-1])/xs[-1])/(cell.sum()-1))
        cross=np.vstack(blocks)
    else:
        means=np.array([xx[cell].mean(0) for cell in cells]);cross=means.copy()
        for gg in range(ng):cross[gg*nc:(gg+1)*nc]-=means[gg*nc:(gg+1)*nc].mean(0)
        xm=[means[gg*nc:(gg+1)*nc].mean(0) for gg in range(ng) for cc in range(nc)]
        xs=np.ones_like(xm)
    result=oracle.decompose(cross)
    result.update(valid=valid,xmean=np.array(xm),xscale=np.array(xs),ymean=np.array(ym),yscale=np.array(ys))
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--bin',required=True)
    args=parser.parse_args();exe=Path(args.bin).resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix='pls-evaluation-') as tmp:
        root=Path(tmp);rng=np.random.default_rng(20261204);nsub=24;nc=3;n=nsub*nc
        sub=np.repeat(np.arange(nsub),nc);g=np.repeat(np.arange(nsub)//12,nc);c=np.tile(np.arange(nc),nsub)
        fold=sub%3;half=sub%2
        x=rng.normal(size=(n,24)).astype(np.float32);x[:,3]=np.where(fold==0,x[:,3],7)
        y=rng.normal(size=(n,2)).astype(np.float32)
        mask=root/'mask.nii';xf=root/'x.nii';tf=root/'table.txt'
        write_matrix(mask,np.array([[1]*4+[0]*20],np.int16))
        def inputs(xx=x,yy=y,ff=fold,hh=half):
            write_matrix(xf,xx)
            with tf.open('w') as stream:
                w=csv.writer(stream,delimiter=' ',lineterminator='\n')
                w.writerow(['Subj','Group','Condition','Fold','Half','y0','y1','InputFile'])
                for i in range(n):w.writerow([f's{sub[i]}',f'g{g[i]}',f'c{c[i]}',f'f{ff[i]}',f'h{hh[i]}',*yy[i],f'{xf}[{i}]'])
        serial=0
        def invoke(mode,norm,option='-cv_fold',column='Fold',good=True,extra=()):
            nonlocal serial
            serial+=1;stem=root/f'fit{serial}'
            opts=['-method','pls','-mode',mode,'-dataTableFile',tf,'-mask',mask,'-prefix',str(stem)+'.nii.gz',option,column]
            opts+=['-behav','y0,y1','-normalization',norm] if mode=='behavior' else ['-contrast','c0_c1','SYM: +c0 -c1']
            if mode=='task':opts[-1]='SYM: +g0/c0 -g0/c1 +g1/c0 -g1/c1'
            run(exe,opts+list(extra),good)
            if not good:assert not list(root.glob(stem.name+'.*'));return None,None
            return stem,json.loads(Path(str(stem)+'.json').read_text())['evaluation']
        for mode,norm in [('behavior','correlation'),('behavior','covariance'),('task','covariance')]:
            inputs();stem,meta=invoke(mode,norm)
            scores=np.loadtxt(str(stem)+'.eval_scores.1D',ndmin=2)
            metrics=np.loadtxt(str(stem)+'.eval_metrics.1D',ndmin=2)
            members=np.loadtxt(str(stem)+'.eval_folds.1D',ndmin=2)
            for f,m in enumerate(meta['models']):
                train=fold!=f;test=~train;fit=fitted(x[:,:4],y,g,c,train,mode,norm);k=fit['rank'];thin=len(fit['s'])
                assert m['rank']==k and m['training_rows']==train.sum()
                np.testing.assert_array_equal(m['feature_voxel_indices'],np.flatnonzero(fit['valid']))
                np.testing.assert_allclose(m['s'],fit['s'],rtol=1e-10,atol=1e-12)
                u=np.array(m['U']).reshape(-1,thin);v=np.array(m['V']).reshape(-1,thin)
                np.testing.assert_allclose(v@np.diag(m['s'])@u.T,fit['r'].T,rtol=1e-10,atol=1e-12)
                np.testing.assert_allclose(m['xmean'],fit['xmean'].ravel(),rtol=1e-10,atol=1e-12)
                np.testing.assert_allclose(m['xscale'],fit['xscale'].ravel(),rtol=1e-10,atol=1e-12)
                if mode=='behavior':
                    np.testing.assert_allclose(m['ymean'],fit['ymean'].ravel(),rtol=1e-10,atol=1e-12)
                    np.testing.assert_allclose(m['yscale'],fit['yscale'].ravel(),rtol=1e-10,atol=1e-12)
                # Use exported orientations, verified by reconstruction above.
                for row in np.flatnonzero(test):
                    cell=g[row]*nc+c[row];actual=scores[(scores[:,0]==f+1)&(scores[:,1]==row+1)]
                    expected=((x[row,:4][fit['valid']]-fit['xmean'][cell])/fit['xscale'][cell])@v[:,:k]
                    np.testing.assert_allclose(actual[:,3],expected,rtol=1e-10,atol=1e-12)
                    if mode=='behavior':
                        ey=((y[row]-fit['ymean'][cell])/fit['yscale'][cell])@u[cell*2:(cell+1)*2,:k]
                        np.testing.assert_allclose(actual[:,4],ey,rtol=1e-10,atol=1e-12)
                subset=members[members[:,0]==f+1]
                np.testing.assert_array_equal(subset[:,3],test.astype(int))
                for record in metrics[metrics[:,0]==f+1]:
                    lv=int(record[2] if mode=='behavior' else record[3])-1
                    if mode=='behavior':
                        cell=int(record[1])-1;rows=np.flatnonzero(test & (g*nc+c==cell))+1
                        pairs=scores[(scores[:,0]==f+1)&np.isin(scores[:,1],rows)&(scores[:,2]==lv+1),3:5]
                        expected=np.corrcoef(pairs.T)[0,1]
                    else:
                        gg=int(record[1])-1;means=[]
                        for cc in (0,1):
                            rows=np.flatnonzero(test & (g==gg)&(c==cc))+1
                            means.append(scores[(scores[:,0]==f+1)&np.isin(scores[:,1],rows)&(scores[:,2]==lv+1),3].mean())
                        expected=.5*(means[0]-means[1])
                    np.testing.assert_allclose(record[4],expected,rtol=1e-10,atol=1e-12)
            # Held-out perturbations cannot affect that fold's complete fitted state.
            altered=y.copy();altered[fold==0]=100*rng.normal(size=altered[fold==0].shape)
            inputs(yy=altered);changed,other=invoke(mode,norm)
            assert other['models'][0]==meta['models'][0]
            altered_x=x.copy();altered_x[fold==0]=100*rng.normal(size=altered_x[fold==0].shape)
            inputs(xx=altered_x);_,other=invoke(mode,norm)
            assert other['models'][0]==meta['models'][0]
            inputs();split,sm=invoke(mode,norm,'-split_half','Half')
            a=fitted(x[:,:4],y,g,c,half==0,mode,norm);b=fitted(x[:,:4],y,g,c,half==1,mode,norm)
            for model,fit in zip(sm['models'],(a,b)):
                thin=len(fit['s']);fit['u']=np.array(model['U']).reshape(-1,thin)
                expanded=np.zeros((4,thin));expanded[fit['valid']]=np.array(model['V']).reshape(-1,thin);fit['v']=expanded
            av,flags,space=align(a,b);au,_,_=align(a,b,'u')
            measured=np.loadtxt(str(split)+'.eval_metrics.1D',ndmin=2)
            np.testing.assert_array_equal(measured[:,3],flags)
            good=flags==0
            np.testing.assert_allclose(measured[good,4],np.sum(a['u'][:,:a['rank']]*au,axis=0)[good],rtol=1e-10,atol=1e-12)
            np.testing.assert_allclose(measured[good,5],np.sum(a['v'][:,:a['rank']]*av,axis=0)[good],rtol=1e-10,atol=1e-12)
            if space is not None:np.testing.assert_allclose(measured[:,6:8],np.tile(space,(len(measured),1)),rtol=1e-10,atol=1e-12)
            bad=fold.copy();bad[1]=1;inputs(ff=bad);invoke(mode,norm,good=False)
            inputs();invoke(mode,norm,'-split_half','Fold',good=False)
            invoke(mode,norm,extra=['-split_half','Half'],good=False)
            print('PASS',mode,norm,'training-only transforms, projection, metrics, leakage, membership and split stability')


        # Tied task modes: per-mode metrics undefined, stable whole subspace.
        tied=np.zeros_like(x)
        tied[:,:2]=np.array([[1,0],[-.5,np.sqrt(.75)],[-.5,-np.sqrt(.75)]],np.float32)[c]
        inputs(xx=tied)
        tied_stem,tm=invoke('task','covariance')
        metric=np.loadtxt(str(tied_stem)+'.eval_metrics.1D',ndmin=2)
        assert np.all(metric[:,5]==0) and np.all(np.isnan(metric[:,4])) and np.all(metric[:,6]==1)
        _,sm=invoke('task','covariance','-split_half','Half')
        assert all(all(flag==1 for flag in model['mode_flags']) for model in sm['models'])
        # Other half loses all rank: explicit invalid comparison, no redraw.
        tied[half==1]=0;inputs(xx=tied)
        lost,lm=invoke('task','covariance','-split_half','Half')
        comparison=np.loadtxt(str(lost)+'.eval_metrics.1D',ndmin=2)
        assert lm['models'][1]['rank']==0 and np.all(comparison[:,3]==8) and not comparison[:,2].any()
        # A rank-zero CV fold is retained in membership, with no invented LVs.
        tied[fold!=0]=0;inputs(xx=tied)
        zero,zm=invoke('task','covariance')
        assert zm['models'][0]['rank']==0
        scores=np.loadtxt(str(zero)+'.eval_scores.1D',ndmin=2)
        assert not np.any(scores[:,0]==1)
        inputs()
        invoke('behavior','correlation',column='Missing',good=False)
        too_small=np.where(sub<12,0,1);inputs(ff=too_small)
        invoke('behavior','correlation',good=False)
        inputs()
        # All output families coexist at the maximum text-output count.
        together,_=invoke('task','covariance',extra=['-bootstrap','4','-permute','2',
            '-permute_save',root/'maps.txt','-permute_test'])
        assert Path(str(together)+'.boot_y.1D').exists()
        nested,_=invoke('task','covariance',extra=['-bootstrap','4',
            '-bootstrap_interval','nested','-bootstrap_inner','5','-permute','2',
            '-permute_save',root/'nested_maps.txt','-permute_test'])
        assert Path(str(nested)+'.bootstrap_inner.1D').exists()
        assert Path(str(nested)+'.eval_metrics.1D').exists()
        # Equivalent export path cannot overwrite a prospective evaluation file.
        collision=root/f'fit{serial+1}.eval_metrics.1D'
        invoke('behavior','correlation',good=False,extra=['-bootstrap','2','-bootstrap_save',collision])
        print('PASS evaluation degeneracies, rank-zero folds, invalid partitions and combined outputs')


if __name__=='__main__':main()
