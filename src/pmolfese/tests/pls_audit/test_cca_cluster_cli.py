#!/usr/bin/env python3
"""M8d command: exact references, output identities, scope boundaries and replay."""
import argparse
import copy
import csv
import json
import os
from pathlib import Path
import shlex
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from test_cli import run, write_matrix, read_map
from test_cca_restricted import fixtures, expected_case, theil_clusters, RTOL, ATOL


def inputs(root, f, order=None, condition=False):
    """Use real volume/table inputs; preserve double cluster covariates in text."""
    x,y=f['X'].astype(np.float32),f['Y'].astype(np.float32)
    n,p=x.shape;m=f['members'];g=n//m;q=y.shape[1]
    full=np.zeros((n,24),np.float32);full[:,:p]=x
    write_matrix(root/'input.nii',full)
    write_matrix(root/'mask.nii',np.array([[1]*p+[0]*(24-p)],np.int16))
    nc=f['C'].shape[1] if f['partial'] else 0
    role='Condition' if condition else 'Visit'
    header=['Subj','Observation','Family',role]+[f'C{j}' for j in range(1,nc)]+[f'y{j}' for j in range(q)]+['InputFile']
    table=[]
    for i in range(n):
        table.append([f's{i//m}',f'row % é {i}',f'F{i//m}',f'R{i%m}']+
                     [str(float(f['C'][i//m,j])) for j in range(1,nc)]+
                     [str(v) for v in y[i]]+[f'{root}/input.nii[{i}]'])
    if order is not None:table=[table[i] for i in order]
    write_table(root,header,table)
    args=['-behav',','.join(f'y{j}' for j in range(q)),'-mask',root/'mask.nii','-dataTableFile',root/'table.txt',
          '-cluster','Family','-cluster_order',','.join(f'F{i}' for i in range(g)),
          '-member_role',role,'-role_order',','.join(f'R{i}' for i in range(m)),'-row_id','Observation']
    if nc==1:args+=['-cluster_intercepts']
    elif nc>1:args+=['-cluster_nuisance',','.join(f'C{j}' for j in range(1,nc))]
    if nc and f['dropped'] is not None:args+=['-cluster_drop',','.join(f'F{i}' for i in f['dropped'])]
    if f['px']:args+=['-cca_pca_x',str(f['px'])]
    if f['py']:args+=['-cca_pca_y',str(f['py'])]
    return args,header,table


def write_table(root,header,table):
    with (root/'table.txt').open('w') as fp:csv.writer(fp,delimiter=' ',lineterminator='\n').writerows([header,*table])


def audit(binary,root):
    """Match all 14 exact fixtures, then reject malformed or out-of-scope commands."""
    records=[]
    for i,f in enumerate(fixtures()):
        base,_,_=inputs(root,f);stem=root/f'case{i}';idx=root/f'case{i}.idx'
        run(binary,base+['-permute_test','-permute_exact','-permute_save',idx,'-prefix',str(stem)+'.nii'])
        meta=json.loads(Path(str(stem)+'.cca.json').read_text());inf=meta['inference'];cl=meta['clusters']
        ref=expected_case(f);k=meta['components'];n=len(f['X']);m=f['members'];g=n//m
        assert_allclose(meta['rho'],ref['rho'],rtol=RTOL,atol=ATOL)
        for key,rkey in [('p_uncorrected','p'),('p_fwer','pfwer'),('exceedance_counts','count'),('test_flags','flags')]:
            assert_array_equal(inf[key],ref[rkey])
        maps=np.array([[int(v)-1 for v in line.split()[2:]] for line in idx.read_text().splitlines() if line.startswith('map ')])
        reference={tuple(row):stat for row,stat in zip(ref['Pset'].T-1,ref['statistics'])}
        assert_allclose(np.loadtxt(str(stem)+'.cca_permutation.1D')[:,1:],
                        [reference[tuple(row)] for row in maps],rtol=RTOL,atol=ATOL)
        assert cl['members']==m and cl['count']==g and cl['effective_clusters']==4
        assert cl['replay_format']=='3dCCA_CLUSTERS 1'
        assert cl['canonical_to_input_rows']==list(range(1,n+1))
        assert 'whole' in meta['permutation']['exchangeability'] and 'unrestricted' not in meta['permutation']['exchangeability']
        assert meta['program_version']=='C2'
        scores=np.loadtxt(str(stem)+'.cca_scores.1D')[:,1:]
        basis=np.array(cl['basis_row_major']).reshape(cl['basis_shape']) if f['partial'] else None
        if basis is not None:
            assert_allclose(basis,ref['Q'],rtol=RTOL,atol=ATOL)
            assert_array_equal(np.array(cl['C']).reshape(cl['C_shape']),f['C'])
            assert cl['nuisance_rank']==f['C'].shape[1]*m
            assert cl['dropped_clusters']==(theil_clusters(f['C'],m,f['dropped'])['dropped']+1).tolist()
            assert 'nuisance' not in meta # must not claim Huh-Jhun for Theil
        for block,raw,score in [('x',f['X'],scores[:,:k]),('y',f['Y'],scores[:,k:])]:
            weights=np.array(meta[block+'_weights']).reshape(-1,k)
            centered=raw-raw.mean(0)
            residual=basis@(basis.T@centered) if basis is not None else centered
            assert_allclose(score,residual@weights,rtol=RTOL,atol=ATOL)
        rowlines=Path(str(stem)+'.cca_rows.1D').read_text().splitlines()[1:]
        assert len(rowlines)==n
        for j,line in enumerate(rowlines):
            tok=shlex.split(line)
            assert tok[:6]==[str(j+1),str(j+1),f'row % é {j}',f's{j//m}',f'F{j//m}',f'R{j%m}']
            assert int(tok[-1])==j
        for kind in ['weight','loading','loading_valid','mask']:
            values,_=read_map(Path(str(stem)+f'.cca_{kind}.nii'))
            assert np.isfinite(values).all()
            if kind=='mask':expected=np.ones((meta['p'],1),np.float32)
            elif kind=='loading_valid':expected=np.isfinite(np.array(meta['x_loadings'],float)).reshape(meta['p'],k).astype(np.float32)
            else:expected=np.nan_to_num(np.array(meta['x_weights' if kind=='weight' else 'x_loadings'],float)).reshape(meta['p'],k).astype(np.float32)
            assert_array_equal(values[:meta['p']],expected)
            assert np.all(values[meta['p']:]==0)
        # Every fixture replays the saved generated set; inference tables match byte-for-byte.
        replay=root/f'replay{i}'
        run(binary,base+['-permute_test','-permute_load',idx,'-prefix',str(replay)+'.nii'])
        for suffix in ['.cca.1D','.cca_scores.1D','.cca_y.1D','.cca_rows.1D','.cca_inference.1D','.cca_permutation.1D']:
            assert Path(str(stem)+suffix).read_bytes()==Path(str(replay)+suffix).read_bytes()
        records.append(dict(name=f['name'],arrangements=len(maps),passed=True))
    f=next(f for f in fixtures() if f['name']=='partial-x-wide')
    base,header,table=inputs(root,f);idx=root/'case5.idx'
    # Descriptive, mapping-only, random generation, and replay+save are distinct modes.
    run(binary,base+['-prefix',root/'descriptive'])
    desc=json.loads((root/'descriptive.cca.json').read_text());assert desc['inference'] is None and 'permutation' not in desc
    assert not (root/'descriptive.cca_inference.1D').exists()
    run(binary,base+['-permute','9','-permute_seed','29','-permute_save',root/'mc.idx','-prefix',root/'mapping'])
    mapped=json.loads((root/'mapping.cca.json').read_text());assert mapped['inference'] is None
    assert mapped['permutation']['n_arrangements']==10 and not mapped['permutation']['is_exact']
    run(binary,base+['-permute_test','-permute_load',root/'mc.idx','-permute_save',root/'mc-copy.idx','-prefix',root/'mc-test'])
    assert (root/'mc.idx').read_bytes()==(root/'mc-copy.idx').read_bytes()
    # Inline table stops at the NEW options, not just the old permutation options.
    ti=base.index('-dataTableFile');inline=base[:ti]+['-dataTable',*shlex.split((root/'table.txt').read_text())]+base[ti+2:]
    run(binary,inline+['-prefix',root/'inline'])
    assert (root/'inline.cca_scores.1D').read_bytes()==(root/'descriptive.cca_scores.1D').read_bytes()
    order=np.arange(len(table))[::-1];shuffled,_,_=inputs(root,f,order=order)
    run(binary,shuffled+['-permute_test','-permute_exact','-permute_save',root/'shuffled.idx','-prefix',root/'shuffled'])
    assert_array_equal(np.loadtxt(root/'shuffled.cca_scores.1D')[:,1:],np.loadtxt(root/'case5.cca_scores.1D')[order,1:])
    assert json.loads((root/'shuffled.cca.json').read_text())['clusters']['canonical_to_input_rows']==(order+1).tolist()
    base,header,table=inputs(root,f)
    # Condition can explicitly name roles; multiple unrelated condition strata cannot.
    conditional,_,_=inputs(root,f,condition=True)
    run(binary,conditional+['-prefix',root/'condition-role'])
    base,header,table=inputs(root,f)
    errors=[]
    def reject(args,name,contains=None,rows=None,columns=None):
        write_table(root,columns or header,table if rows is None else rows)
        stem=root/f'bad-{len(errors)}'
        run(binary,args+['-prefix',stem],good=False,contains=contains)
        assert not list(root.glob(stem.name+'.cca*')),name
        errors.append(name)
    for flag in ['-cluster','-cluster_order','-member_role','-role_order','-row_id']:
        args=base.copy();at=args.index(flag);del args[at:at+2]
        reject(args,'missing-'+flag,'cluster mode requires')
    reject(base+['-nuisance','C1'],'mixed-nuisance','independent rows')
    reject(base+['-cluster_intercepts'],'redundant-nuisance-options','already includes')
    reject(base+['-cluster_intercepts','-cluster_intercepts'],'duplicate-switch','duplicate')
    reject(base+['-row_id','Observation'],'duplicate-argument','duplicate')
    reject(base+['-permute_test'],'test-without-maps','requires generated')
    reject(base+['-permute','9'],'generation-without-save','choose -permute')
    for flag,value in [('-cluster_order','F0,F0,F2,F3,F4,F5'),('-role_order','R0,R0'),
                       ('-cluster_drop','F0,F0'),('-cluster_drop','F0,F99'),('-cluster_drop','F0'),
                       ('-row_id','missing'),('-cluster_nuisance','missing'),('-rank_tol','nan')]:
        args=base.copy()
        if flag in args:args[args.index(flag)+1]=value
        else:args += [flag,value]
        reject(args,'invalid-'+flag)
    for name,col,value in [('duplicate-cell',3,'R0'),('unknown-role',3,'R99'),('unknown-cluster',2,'F99'),
                           ('duplicate-ID',1,table[0][1]),('varying-C',4,'200'),('nonfinite-C',4,'nan')]:
        changed=copy.deepcopy(table);changed[1][col]=value;reject(base,name,rows=changed)
    reject(base,'missing-member',rows=table[:-1])
    changed=copy.deepcopy(table);changed[2][0]=changed[0][0]
    reject(base,'subject-split-across-clusters',rows=changed)
    for column in ['Group','Condition']:
        changed=[row[:-1]+[str(i%2)]+row[-1:] for i,row in enumerate(table)]
        reject(base,'multiple-'+column,rows=changed,columns=header[:-1]+[column]+header[-1:])
    # Distinguish valid-but-different inputs from malformed source tables.
    changed=copy.deepcopy(table);changed[0][1]='another observation'
    reject(base+['-permute_load',idx],'changed-row-ID','replay differs',rows=changed)
    reject(base+['-permute_load',idx],'changed-input-order','replay differs',rows=table[::-1])
    for flag,value in [('-cluster_drop','F0,F4'),('-role_order','R1,R0'),('-cca_pca_x','1'),('-rank_tol','2e-10')]:
        args=base.copy()
        if flag in args:args[args.index(flag)+1]=value
        else:args += [flag,value]
        reject(args+['-permute_load',idx],'replay-'+flag,'replay differs')
    for marker in ['basis_row ','map 2 ','dropped ']:
        lines=idx.read_text().splitlines(keepends=True);at=next(i for i,l in enumerate(lines) if l.startswith(marker));lines[at]=lines[at].rstrip()+' 999\n'
        path=root/'tampered.idx';path.write_text(''.join(lines))
        reject(base+['-permute_load',path],'tampered-'+marker,'replay differs')
    for text,name in [(idx.read_text()+'extra\n','trailing'),(idx.read_text()[:-20],'truncated'),
                      (idx.read_text().replace('3dCCA_CLUSTERS','3dPLS_CCA_RESIDUAL',1),'wrong-format')]:
        path=root/'tampered.idx';path.write_text(text);reject(base+['-permute_load',path],name)
    # Every extra output participates in collision checks; no index or result leaks.
    for suffix in ['.cca_rows.1D','.cca.json','.cca_weight.nii']:
        stem=root/f'collision{len(errors)}'
        run(binary,base+['-permute_exact','-permute_save',str(stem)+suffix,'-prefix',str(stem)+'.nii'],good=False,contains='collid')
        assert not list(root.glob(stem.name+'.*'))
        errors.append('output-collision-'+suffix)
    # Real legacy streams cannot cross the exchangeability boundary either way.
    legacy=base[:base.index('-cluster')]
    unique=copy.deepcopy(table)
    for i,row in enumerate(unique):row[0]=f'independent{i}'
    write_table(root,header,unique)
    for nuisance,label in [([], 'ordinary'),(['-nuisance','C1'],'partial')]:
        legacy_idx=root/f'legacy-{label}.idx'
        run(binary,legacy+nuisance+['-permute','9','-permute_save',legacy_idx,'-prefix',root/f'legacy-{label}'])
        reject(base+['-permute_load',legacy_idx],'legacy-to-cluster-'+label,'header',rows=unique)
        reject(legacy+nuisance+['-permute_load',idx],'cluster-to-legacy-'+label,'header',rows=unique)
    write_table(root,header,table)
    # Existing index output and load/save alias must never overwrite evidence.
    saved=idx.read_bytes()
    reject(base+['-permute_exact','-permute_save',idx],'existing-index','already exists')
    reject(base+['-permute_load',idx,'-permute_save',idx],'same-load-save','already exists')
    assert idx.read_bytes()==saved
    helptext=run(binary,['-help']).stdout
    for phrase in ['-cluster_order','-member_role','-cluster_nuisance','WHOLE RESIDUAL CLUSTERS',
                   '3dCCA_CLUSTERS 1','Subj Observation Visit Age Memory RT InputFile','4.4%-6.4%']:
        assert phrase in helptext,phrase
    # Execute the published example with synthetic stand-in images, including
    # its optional nuisance/selector and replay variants. No claims about power.
    example=helptext.split('4. Matched two-visit clusters,')[1]
    start=example.index('Subj Observation Visit Age Memory RT InputFile')
    table_text=example[start:example.index('\n\n',start)]
    example_root=root/'example';example_root.mkdir()
    (example_root/'visits.txt').write_text(table_text+'\n')
    rng=np.random.default_rng(2026120613)
    for line in table_text.splitlines()[1:]:
        write_matrix(example_root/shlex.split(line)[-1],rng.normal(size=(1,24)).astype(np.float32))
    write_matrix(example_root/'group_mask.nii.gz',np.array([[1]*3+[0]*21],np.int16))
    start=example.index('3dCCA -behav')
    command=shlex.split(example[start:example.index('\n\n',start)].replace('\\\n',''))[1:]
    prior=Path.cwd()
    try:
        os.chdir(example_root)
        run(binary,command)
        assert json.loads(Path('visits.cca.json').read_text())['inference']['n_arrangements']==720
        adjusted=command.copy();adjusted[adjusted.index('-prefix')+1]='adjusted.nii.gz'
        adjusted[adjusted.index('-permute_save')+1]='adjusted.idx'
        adjusted+=['-cluster_nuisance','Age','-cluster_drop','s01,s06']
        run(binary,adjusted)
        assert json.loads(Path('adjusted.cca.json').read_text())['inference']['n_arrangements']==24
        replay=adjusted.copy();replay.remove('-permute_exact');replay[replay.index('-permute_save')]='-permute_load'
        replay[replay.index('-prefix')+1]='replayed.nii.gz';run(binary,replay)
        assert Path('replayed.cca_inference.1D').read_bytes()==Path('adjusted.cca_inference.1D').read_bytes()
    finally:os.chdir(prior)
    result=dict(fixtures=records,negative_checks=errors,worked_example_variants=3,passed=True)
    print(json.dumps(result,indent=2),flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin',type=Path,required=True);parser.add_argument('--report',type=Path)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='cca-cluster-cli-') as folder:
        report=audit(args.bin.resolve(strict=True),Path(folder))
    if args.report:args.report.write_text(json.dumps(report,indent=2)+'\n')
