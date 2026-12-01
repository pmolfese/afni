#!/usr/bin/env python3
"""Bootstrap CLI, canonical replay, metadata and float-map oracle checks."""
import argparse
import json
from pathlib import Path
import tempfile
import numpy as np
import oracle
from investigate_intervals import cone_intervals
from test_cli import run, table, write_matrix, read_map
from test_bootstrap import align


def indices(path, nrow, nboot):
    """Extract explicit original-row assignments, not RNG-derived expectations."""
    lines=path.read_text().splitlines()
    maps=np.array([[int(x)-1 for x in line.split()[2:]] for line in lines if line.startswith('map ')])
    assert maps.shape==(nboot,nrow)
    return maps


def verify(stem,x,y,subjects,groups,conditions,mode,norm,maps):
    """Independent refits/matching and stored two-pass bootstrap moments."""
    meta=json.loads(Path(str(stem)+'.json').read_text());info=meta['bootstrap']
    mask=np.array([0,1,2,3]); brain=x[:,mask]
    ref=(oracle.task(brain,subjects,groups,conditions) if mode=='task' else
         oracle.behavior(brain,y,subjects,groups,conditions,norm))
    p=ref['v'].shape[0];k=ref['rank'];nb=len(maps)
    assert info['draws']==nb and not info['identity_inserted'] and not info['statistic_codes']
    assert info['policy']=='all_draws_valid_per_mode_no_redraw'
    flags=np.zeros(k,dtype=int);samples=[[] for _ in range(k)];usamples=[[] for _ in range(k)];statuses=[];spaces=[]
    for rows in maps:
        bx=brain[rows];by=y[rows];status=0
        for subject in dict.fromkeys(subjects):
            dest=[i for i,s in enumerate(subjects) if s==subject]
            assert len({subjects[rows[i]] for i in dest})==1
        assert [groups[i] for i in rows]==groups
        assert [conditions[i] for i in rows]==conditions
        if mode=='behavior':
            for _,_,cell in ref['cells']:
                if np.any(np.ptp(bx[cell][:,ref['valid']],axis=0)==0):status=1;break
                if np.any(np.ptp(by[cell],axis=0)==0):status=2;break
        if not status:
            fit=(oracle.task(bx,subjects,groups,conditions) if mode=='task' else
                 oracle.behavior(bx,by,subjects,groups,conditions,norm))
            if fit['rank']<k:status=3
        statuses.append(status)
        if status: flags|=8;continue
        v,f,space=align(ref,fit);flags|=f
        u,_,_=align(ref,fit,"u")
        if space is not None:spaces.append(space)
        for j in range(k):
            if not f[j]:
                samples[j].append(v[:,j]);usamples[j].append(u[:,j])
    np.testing.assert_array_equal(info['mode_flags'],flags)
    np.testing.assert_array_equal(info['mode_counts'],[len(a) for a in samples])
    np.testing.assert_array_equal(info['refit_counts'],np.bincount(statuses,minlength=4))
    assert info['subspace_valid_draws']==len(spaces)
    expected_space=np.mean(spaces,axis=0) if spaces else [np.nan,np.nan]
    actual_space=[np.nan if z is None else z for z in info['subspace_U_V']]
    np.testing.assert_allclose(actual_space,expected_space,rtol=1e-10,atol=1e-12)
    expected_sd=np.zeros((p,k));expected_bsr=np.zeros((p,k));valid=np.zeros((p,k))
    for j in range(k):
        if not flags[j] and len(samples[j])==nb:
            a=np.array(samples[j]);sd=a.std(axis=0,ddof=1);sd[np.ptp(a,axis=0)==0]=0
            expected_sd[:,j]=sd;good=sd>0;valid[good,j]=1
            expected_bsr[good,j]=ref['v'][good,j]/sd[good]
    vox=np.array(meta['feature_voxel_indices'])
    for suffix,expected in (('.bsr',expected_bsr),('.boot_se',expected_sd),('.bsr_valid',valid)):
        values,header=read_map(str(stem)+suffix+'.nii.gz')
        np.testing.assert_allclose(values[vox],expected,rtol=2e-6,atol=1e-7)
        assert not np.any(values[np.setdiff1d(np.arange(24),vox)])
        # NIfTI intent_code is zero: these maps are not statistical z maps.
        import struct
        assert struct.unpack_from('<h',header,68)[0]==0
    summary=np.loadtxt(str(stem)+'.bootstrap.1D',ndmin=2)
    np.testing.assert_array_equal(summary[:,3],flags)
    np.testing.assert_array_equal(summary[:,4],valid.sum(axis=0))
    np.testing.assert_array_equal(summary[:,5],np.sum(expected_sd==0,axis=0)*(flags==0))
    draws=np.loadtxt(str(stem)+'.bootstrap_draws.1D',ndmin=2)
    np.testing.assert_array_equal(draws[:,1],statuses)
    intervals=np.loadtxt(str(stem)+'.boot_y.1D',ndmin=2)
    observed=np.loadtxt(str(stem)+'.ysal.1D',ndmin=2)
    np.testing.assert_array_equal(intervals[:,:4],observed)
    expected=np.full((2,ref['u'].shape[0],k),np.nan)
    uvalid=np.zeros(expected.shape[1:],dtype=int)
    cone=info['y_intervals']['method']=='cone_projection_linear_type7'
    cutoffs=np.full(k,np.nan)
    for j in range(k):
        if not flags[j] and len(usamples[j])==nb:
            if cone:
                cutoff,bounds=cone_intervals(ref['u'][:,j:j+1],np.array(usamples[j])[:,:,None])
                cutoffs[j]=cutoff[0];expected[:,:,j]=bounds[:,:,0]
            else:expected[:,:,j]=np.quantile(usamples[j],[.025,.975],axis=0,method='linear')
            uvalid[:,j]=1
    np.testing.assert_allclose(intervals[:,4],expected[0].ravel(),rtol=1e-9,atol=1e-12)
    np.testing.assert_allclose(intervals[:,5],expected[1].ravel(),rtol=1e-9,atol=1e-12)
    np.testing.assert_array_equal(intervals[:,6],uvalid.ravel())
    np.testing.assert_array_equal(intervals[:,7],np.tile([len(a) for a in usamples],ref['u'].shape[0]))
    np.testing.assert_array_equal(intervals[:,8],nb)
    np.testing.assert_array_equal(intervals[:,9],np.tile(flags,ref['u'].shape[0]))
    if cone:
        actual=np.array([np.nan if v is None else v for v in info['y_intervals']['cosine_threshold']])
        np.testing.assert_allclose(actual,cutoffs,rtol=1e-10,atol=1e-12)
        assert info['y_intervals']['scope']=='coordinates_within_one_U_mode'
    else:assert info['y_intervals']['method']=='percentile_linear_type7'
    assert info['y_intervals']['level']==.95 and info['y_intervals']['salience']=='unit_U'
    return meta


def audit(binary,root,compare_binary=None,interval_method='percentile'):
    rng=np.random.default_rng(20261202);mask=root/'mask.nii';xf=root/'x.nii';tf=root/'table.txt'
    write_matrix(mask,np.array([[1]*4+[0]*20],dtype=np.int16))
    serial=0
    def invoke(mode,extra,norm='correlation',good=True,contains=None,exe=None):
        nonlocal serial
        serial+=1;stem=root/f'fit{serial}'
        opts=['-method','pls','-mode',mode,'-dataTableFile',tf,'-mask',mask,'-prefix',str(stem)+'.nii.gz']
        if mode=='behavior':opts+=['-behav','y0,y1','-normalization',norm]
        if interval_method=='cone' and '-bootstrap_interval' not in extra:opts+=['-bootstrap_interval','cone']
        run(exe or binary,opts+extra,good,contains)
        if not good:assert not list(root.glob(stem.name+'.*'))
        return stem
    for mode,norm,nc in [('behavior','correlation',1),('behavior','covariance',3),('task','covariance',3)]:
        ids=[(f'subject {i}',f'group {i//12}',f'condition {c}') for i in range(24) for c in range(nc)]
        ids=[ids[i] for i in rng.permutation(len(ids))]
        subjects,groups,conditions=map(list,zip(*ids))
        x=rng.normal(size=(len(ids),24)).astype(np.float32);x[:,3]=7
        y=rng.normal(size=(len(ids),2)).astype(np.float32)
        write_matrix(xf,x);table(tf,xf,y,subjects,groups,conditions)
        pf=root/f'{mode}{norm}.boot'
        stem=invoke(mode,['-bootstrap','12','-bootstrap_seed','42','-bootstrap_save',pf],norm)
        maps=indices(pf,len(ids),12);assert not np.array_equal(maps[0],np.arange(len(ids)));verify(stem,x,y,subjects,groups,conditions,mode,norm,maps)
        replay=invoke(mode,['-bootstrap_load',pf,'-bootstrap_save',root/f'copy{serial}.boot'],norm)
        for suffix in ('.bsr.nii.gz','.boot_se.nii.gz','.bsr_valid.nii.gz'):
            np.testing.assert_array_equal(read_map(str(stem)+suffix)[0],read_map(str(replay)+suffix)[0])
        for suffix in ('.bootstrap.1D','.bootstrap_draws.1D','.boot_y.1D'):
            assert Path(str(stem)+suffix).read_bytes()==Path(str(replay)+suffix).read_bytes()
        assert pf.read_bytes()==(root/f'copy{serial-1}.boot').read_bytes()
        if interval_method=='cone':
            legacy=invoke(mode,['-bootstrap_load',pf,'-bootstrap_interval','percentile'],norm)
            verify(legacy,x,y,subjects,groups,conditions,mode,norm,maps)
            for suffix in ('.bsr.nii.gz','.boot_se.nii.gz','.bsr_valid.nii.gz'):
                np.testing.assert_array_equal(read_map(str(stem)+suffix)[0],read_map(str(legacy)+suffix)[0])
            for suffix in ('.bootstrap.1D','.bootstrap_draws.1D'):
                assert Path(str(stem)+suffix).read_bytes()==Path(str(legacy)+suffix).read_bytes()
        if compare_binary:
            other=invoke(mode,['-bootstrap_load',pf],norm,exe=compare_binary)
            verify(other,x,y,subjects,groups,conditions,mode,norm,maps)
        # Reuse design with new measurements: indices must not certify values.
        x+=np.arange(len(x),dtype=np.float32)[:,None]*.01;write_matrix(xf,x)
        changed=invoke(mode,['-bootstrap_load',pf],norm)
        verify(changed,x,y,subjects,groups,conditions,mode,norm,maps)
        original=pf.read_text();corrupt=root/'bad.boot'
        for text in (original.replace('BOOTSTRAPS 1','BOOTSTRAPS 2'), original[:-5],original+'extra\n',
                     original.replace('map 1 ','map 1 0 ',1),original.replace('subject%20','changed%20',1),
                     original.replace('12 42\n','12 43\n',1),original.replace('\n','\r\n')):
            corrupt.write_text(text);invoke(mode,['-bootstrap_load',corrupt],norm,False)
        for extra in (['-bootstrap','1'],['-bootstrap_seed','4'],['-bootstrap_save',root/'unused'],
                      ['-bootstrap_load',pf,'-bootstrap','12'],['-bootstrap_load',pf,'-bootstrap_seed','2'],
                      ['-bootstrap','12','-bootstrap_gap_tol','nan'],['-bootstrap','12','-bootstrap_match_tol','1'],
                      ['-bootstrap_interval','cone'],['-bootstrap','12','-bootstrap_interval','invalid'],
                      ['-bootstrap','2147483647'],['-bootstrap','12','-bootstrap_save',pf]):
            invoke(mode,extra,norm,False)
        original_table=tf.read_text();lines=original_table.splitlines()
        tf.write_text('\n'.join([lines[0],lines[2],lines[1],*lines[3:]])+'\n')
        invoke(mode,['-bootstrap_load',pf],norm,False)
        tf.write_text(original_table)
        if nc>1:
            invoke('task' if mode=='behavior' else 'behavior',['-bootstrap_load',pf],norm,False,'mode differs')
        shared=root/'same-index-file'
        invoke(mode,['-bootstrap','2','-bootstrap_save',shared,'-permute','2','-permute_save',shared],norm,False,'collide')
        # A prospective map alias must be rejected before any files are written.
        collision=root/f'fit{serial+1}.bsr.nii.gz'
        invoke(mode,['-bootstrap','12','-bootstrap_save',str(root)+'/./'+collision.name],norm,False,'collides')
        collision=root/f'fit{serial+1}.boot_y.1D'
        invoke(mode,['-bootstrap','12','-bootstrap_save',collision],norm,False,'collides')
        print('PASS',mode,norm,'oracle, replay, changed data, malformed indices/options and output collision',flush=True)
    # Small repeated sample deliberately produces degeneracies, never redrawn.
    subjects=['s0','s0','s1','s1'];groups=['All']*4;conditions=['a','b']*2
    x=np.zeros((4,24),dtype=np.float32);x[:,:4]=np.array([0,1,0,-1])[:,None]
    y=np.array([[0,1],[0,1],[1,2],[1,2]],dtype=np.float32)
    write_matrix(xf,x);table(tf,xf,y,subjects,groups,conditions)
    pf=root/'small.boot'
    # Behavior has nonzero observed rank and resample-constant X/Y in draws.
    x[:,:4]=np.array([0,1,2,4])[:,None];write_matrix(xf,x)
    stem=invoke('behavior',['-bootstrap','20','-bootstrap_save',pf])
    meta=verify(stem,x,y,subjects,groups,conditions,'behavior','correlation',indices(pf,4,20))
    assert meta['bootstrap']['refit_counts'][1]>0 and all(f&8 for f in meta['bootstrap']['mode_flags'])
    # Bootstrap and global inference can coexist without changing either set.
    both=invoke('behavior',['-bootstrap_load',pf,'-permute_exact','-permute_save',root/'p.perm','-permute_test'])
    assert json.loads(Path(str(both)+'.json').read_text())['inference'] is not None
    verify(both,x,y,subjects,groups,conditions,'behavior','correlation',indices(pf,4,20))
    # Identical task profiles give tied modes: refits succeed, BSRs remain
    # undefined, while the full retained subspace is perfectly stable.
    subjects=[f's{i}' for i in range(3) for _ in range(4)]
    groups=['All']*12;conditions=['a','b','c','d']*3
    x=np.zeros((12,24),dtype=np.float32)
    x[:,:2]=np.tile([[1,0],[0,1],[-1,0],[0,-1]],(3,1));y=np.zeros((12,2),dtype=np.float32)
    write_matrix(xf,x);table(tf,xf,y,subjects,groups,conditions)
    tied_file=root/'tied.boot';stem=invoke('task',['-bootstrap','8','-bootstrap_save',tied_file])
    meta=verify(stem,x,y,subjects,groups,conditions,'task','covariance',indices(tied_file,12,8))
    assert all(f&1 and f&2 for f in meta['bootstrap']['mode_flags'])
    assert meta['bootstrap']['refit_counts']==[8,0,0,0]
    assert meta['bootstrap']['subspace_valid_draws']==8
    native=root/'native_bootstrap'
    run(binary,['-method','pls','-mode','task','-dataTableFile',tf,'-mask',mask,
                '-bootstrap_load',tied_file,'-contrast','a_minus_c','SYM: +a -c',
                '-permute','2','-permute_save',root/'native.perm','-permute_test','-prefix',native])
    for suffix in ('bsr','boot_se','bsr_valid'):
        headers=list(root.glob(f'native_bootstrap.{suffix}+*.HEAD'));assert len(headers)==1
        text=headers[0].read_text();assert f'LV1_{suffix}' in text and 'BRICK_STATAUX' not in text
    assert Path(str(native)+'.bootstrap.1D').read_bytes()==Path(str(stem)+'.bootstrap.1D').read_bytes()
    print('PASS tied-mode flags, subspace diagnostics, native metadata and contrasts/inference coexistence')
    # Identical rank-one profiles have identified modes but zero bootstrap SD.
    x[:,1]=0;write_matrix(xf,x)
    zero=invoke('task',['-bootstrap_load',tied_file,'-bootstrap_gap_tol','0','-bootstrap_match_tol','0'])
    meta=verify(zero,x,y,subjects,groups,conditions,'task','covariance',indices(tied_file,12,8))
    assert meta['bootstrap']['mode_flags']==[0] and meta['bootstrap']['mode_counts']==[8]
    assert meta['bootstrap']['gap_tolerance']==0 and meta['bootstrap']['match_tolerance']==0
    assert not np.any(read_map(str(zero)+'.bsr_valid.nii.gz')[0])
    interval=np.loadtxt(str(zero)+'.boot_y.1D',ndmin=2)
    assert np.all(interval[:,6]==1) and np.array_equal(interval[:,4],interval[:,5])
    print('PASS zero-SD undefined ratios, valid zero-width U intervals and custom tolerance provenance')
    x[:]=7;write_matrix(xf,x)
    invoke('task',['-bootstrap','2'],good=False,contains='nonzero observed rank')
    help_text=run(binary,['-help']).stdout
    assert 'EVERY draw' in help_text and '.bsr_valid' in help_text and 'never silently discarded' in help_text
    assert 'zero-width interval' in help_text and 'NaN bounds and valid=0' in help_text
    print('PASS strict degeneracy, joint permutation/bootstrap, rank-zero refusal and help')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--bin',required=True);parser.add_argument('--compare-bin')
    parser.add_argument('--interval',choices=['percentile','cone'],default='percentile')
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='pls-bootstrap-cli-') as folder:
        audit(Path(args.bin).resolve(strict=True),Path(folder),Path(args.compare_bin).resolve(strict=True) if args.compare_bin else None,args.interval)
