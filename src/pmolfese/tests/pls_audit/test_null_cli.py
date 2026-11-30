#!/usr/bin/env python3
"""M4b numerical/exact-reference audit; this is not type-I error calibration."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
import oracle
from test_cli import run, table, write_matrix
from test_permutation_cli import read_indices, enumerate_maps


def verify(stem, maps, x, y, subjects, groups, conditions, mode, norm, exact):
    """Independent full-spectrum null statistics and identity-inclusive counts."""
    meta=json.loads(Path(str(stem)+".json").read_text())
    info=meta["inference"]
    assert info["calibration"]=="M4d_pending" and info["confirmatory_family"]=="omnibus_only"
    assert not info["contrast_tests"] and not info["voxelwise_tests"] and not info["rank_cutoff_applied"]
    assert info["is_exact"]==exact and info["n_arrangements"]==len(maps)
    assert info["failed_fits"]==0 and info["identity_counted_once"]
    assert info["endpoints"][0]["role"]=="primary_confirmatory"
    assert info["endpoints"][1]["role"]=="secondary_exploratory"
    assert meta["permutation_mappings"]["scope"]=="global_permutation_test"
    values=[]
    for rows in maps:
        fit=(oracle.task(x[rows],subjects,groups,conditions) if mode=="task" else
             oracle.behavior(x,y[rows],subjects,groups,conditions,norm))
        values.append([fit["s"]@fit["s"],fit["s"][0]])
    values=np.array(values)
    actual=np.loadtxt(str(stem)+".perm_null.1D",ndmin=2)
    summary=np.loadtxt(str(stem)+".perm_test.1D",ndmin=2)
    assert_array_equal(actual[:,0],np.arange(1,len(maps)+1))
    assert_allclose(actual[:,1:],values,rtol=1e-10,atol=1e-12*max(1,np.max(values)))
    eps=64*np.finfo(float).eps
    assert info["tie_relative_tolerance"]==eps
    counts=np.sum((values>=values[0]) | (values[0]-values<=eps*np.maximum(values,values[0])),axis=0)
    for j,endpoint in enumerate(info["endpoints"]):
        assert endpoint["exceedances_including_identity"]==counts[j]
        assert endpoint["p_value"]==counts[j]/len(maps)
        assert endpoint["p_value"]>0
        assert_allclose(endpoint["observed"],values[0,j],rtol=1e-10,atol=1e-12)
        assert_allclose(summary[j,:5],[j+1,values[0,j],counts[j],len(maps),counts[j]/len(maps)],rtol=1e-10,atol=1e-12)
        if exact:
            assert endpoint["mc_tail_estimate"] is None and endpoint["mc_tail_interval"] is None
            assert np.isnan(summary[j,5:]).all() and info["random_draws"]==0
        else:
            b=len(maps)-1; k=counts[j]-1; q=k/b; z=1.959963984540054
            # Wilson score interval in the equivalent successes/count form.
            center=(k+z*z/2)/(b+z*z)
            half=z*np.sqrt(k*(b-k)/b+z*z/4)/(b+z*z)
            ci=[max(0,center-half),min(1,center+half)]
            assert endpoint["mc_tail_estimate"]==q and info["random_draws"]==b
            assert_allclose(endpoint["mc_tail_interval"],ci,atol=2e-15)
            assert_allclose(summary[j,5:],[q,*ci],atol=2e-15)
    return values,counts,meta


def audit(args,root):
    exe=Path(args.bin).resolve(strict=True);rng=np.random.default_rng(20261130)
    xf=root/"x.nii";mask=root/"mask.nii";tf=root/"table.txt"
    write_matrix(mask,np.ones((1,24),dtype=np.int16))
    serial=0;checks=[]
    def passed(name): checks.append(name);print("PASS",name,flush=True)
    def invoke(mode,norm,extra,good=True,contains=None):
        nonlocal serial
        serial+=1;stem=root/f"fit{serial}"
        cmd=["-method","pls","-mode",mode,"-dataTableFile",tf,"-mask",mask,"-prefix",str(stem)+".nii.gz"]
        if mode=="behavior": cmd += ["-behav","y0,y1","-normalization",norm]
        run(exe,cmd+extra,good=good,contains=contains)
        return stem
    for repeated in (False,True):
        base=[(f"s{i}","A" if i<2 else "B",c) for i in range(5) for c in (range(2) if repeated else range(1))]
        subjects,groups,conditions=map(list,zip(*[base[i] for i in rng.permutation(len(base))]))
        conditions=list(map(str,conditions))
        x=rng.normal(size=(len(base),24)).astype(np.float32);x[:,-1]=7
        y=rng.normal(size=(len(base),2)).astype(np.float32)
        write_matrix(xf,x);table(tf,xf,y,subjects,groups,conditions)
        for norm in ("correlation","covariance"):
            pf=root/f"b{repeated}{norm}.perm"
            stem=invoke("behavior",norm,["-permute_exact","-permute_save",pf,"-permute_test"])
            maps=read_indices(pf,subjects,groups,conditions)
            assert set(map(tuple,maps))==set(enumerate_maps("behavior",subjects,groups,conditions))
            values,counts,meta=verify(stem,maps,x,y,subjects,groups,conditions,"behavior",norm,True)
            assert meta["n_features"]==23
            replay=invoke("behavior",norm,["-permute_load",pf,"-permute_test","-rank_tol","0.99"])
            v2,c2,m2=verify(replay,maps,x,y,subjects,groups,conditions,"behavior",norm,True)
            assert_allclose(np.loadtxt(str(stem)+".perm_null.1D"),np.loadtxt(str(replay)+".perm_null.1D"),rtol=0,atol=0)
            assert m2["rank"]<=meta["rank"]
            passed(f"behavior {norm}, repeated={repeated}: exact oracle, fixed features, replay/rank invariance")
    # Two conditions with unequal groups and interleaved repeated rows.
    x=rng.normal(size=(len(subjects),24)).astype(np.float32)
    write_matrix(xf,x)
    pf=root/"task.perm";stem=invoke("task",None,["-permute_exact","-permute_save",pf,"-permute_test"])
    maps=read_indices(pf,subjects,groups,conditions)
    verify(stem,maps,x,y,subjects,groups,conditions,"task",None,True)
    passed("task: exact oracle with unequal groups and interleaved rows")
    # Monte Carlo interval/counts and deterministic replay in both modes.
    for mode in ("behavior","task"):
        pf=root/f"mc_{mode}.perm"
        stem=invoke(mode,"correlation",["-permute","7","-permute_seed","42","-permute_save",pf,"-permute_test"])
        maps=read_indices(pf,subjects,groups,conditions)
        verify(stem,maps,x,y,subjects,groups,conditions,mode,"correlation",False)
        replay=invoke(mode,"correlation",["-permute_load",pf,"-permute_test"])
        assert Path(str(stem)+".perm_null.1D").read_bytes()==Path(str(replay)+".perm_null.1D").read_bytes()
        assert Path(str(stem)+".perm_test.1D").read_bytes()==Path(str(replay)+".perm_test.1D").read_bytes()
        passed(f"{mode}: MC add-one counts, Wilson uncertainty and identical replay statistics")
    # All-zero task means/null: both endpoints p=1, exact uncertainty absent.
    x[:]=7;write_matrix(xf,x)
    stem=invoke("task",None,["-permute_load",root/"task.perm","-permute_test"])
    _,count,meta=verify(stem,read_indices(root/"task.perm",subjects,groups,conditions),x,y,subjects,groups,conditions,"task",None,True)
    assert meta["rank"]==0 and all(e["p_value"]==1 for e in meta["inference"]["endpoints"])
    passed("zero observed and null task matrices: inclusive ties give p=1")
    # Known two-subject sign-symmetric task: norms {2,0,0,2}, p=1/2.
    subjects=["s0","s0","s1","s1"];groups=["All"]*4;conditions=["a","b"]*2
    x=np.tile([1,-1,1,-1],(24,1)).T.astype(np.float32);y=np.arange(8,dtype=np.float32).reshape(4,2)
    write_matrix(xf,x);table(tf,xf,y,subjects,groups,conditions)
    pf=root/"known.perm";stem=invoke("task",None,["-permute_exact","-permute_save",pf,"-permute_test"])
    _,_,meta=verify(stem,read_indices(pf,subjects,groups,conditions),x,y,subjects,groups,conditions,"task",None,True)
    assert [v["p_value"] for v in meta["inference"]["endpoints"]]==[0.5,0.5]
    passed("analytic tiny task: exact denominator, positive/negative pattern ties")
    contrast=root/"contrast.txt";contrast.write_text("Group Condition difference\nAll a 1\nAll b -1\n")
    stem=invoke("task",None,["-permute_load",pf,"-permute_test","-contrasts",contrast])
    _,_,meta=verify(stem,read_indices(pf,subjects,groups,conditions),x,y,subjects,groups,conditions,"task",None,True)
    assert Path(str(stem)+".contrasts.1D").exists() and not meta["inference"]["contrast_tests"]
    passed("descriptive contrasts coexist with global tests without contrast p-values")
    subjects=["s0","s1","s1","s0","s0","s1"];groups=["All"]*6
    conditions=["b","a","c","a","c","b"]
    x=rng.normal(size=(6,24)).astype(np.float32);y=rng.normal(size=(6,2)).astype(np.float32)
    write_matrix(xf,x);table(tf,xf,y,subjects,groups,conditions)
    pf=root/"three.perm";stem=invoke("task",None,["-permute_exact","-permute_save",pf,"-permute_test"])
    maps=read_indices(pf,subjects,groups,conditions)
    assert len(maps)==36
    verify(stem,maps,x,y,subjects,groups,conditions,"task",None,True)
    passed("three-condition task: full factorial null spectrum")

    # Tied leading singular values and zero behavioral cross-covariance.
    subjects=[f"u{i}" for i in range(4)];groups=["All"]*4;conditions=["All"]*4
    x=np.zeros((4,24),dtype=np.float32);x[:,0]=[-1,1,-1,1];x[:,1]=[-1,-1,1,1];y=x[:,:2].copy()
    write_matrix(xf,x);table(tf,xf,y,subjects)
    pf=root/"tied.perm";stem=invoke("behavior","correlation",["-permute_exact","-permute_save",pf,"-permute_test"])
    verify(stem,read_indices(pf,subjects,groups,conditions),x,y,subjects,groups,conditions,"behavior","correlation",True)
    x[:]=np.array([-1,1,-1,1])[:,None];y=np.array([[-1,-2],[-1,-2],[1,2],[1,2]],dtype=np.float32)
    write_matrix(xf,x);table(tf,xf,y,subjects)
    stem=invoke("behavior","covariance",["-permute_load",pf,"-permute_test"])
    _,_,meta=verify(stem,read_indices(pf,subjects,groups,conditions),x,y,subjects,groups,conditions,"behavior","covariance",True)
    assert meta["rank"]==0 and all(e["p_value"]==1 for e in meta["inference"]["endpoints"])
    passed("tied singular values and zero behavioral cross-covariance")
    # Option boundary, existing-output refusal, and unchanged mapping-only path.
    invoke("behavior","correlation",["-permute_test"],good=False,contains="requires")
    invoke("behavior","correlation",["-permute_load",pf,"-permute_test","-permute_test"],good=False,contains="duplicate")
    stem=invoke("behavior","correlation",["-permute_load",pf])
    assert json.loads(Path(str(stem)+".json").read_text())["inference"] is None
    assert not Path(str(stem)+".perm_null.1D").exists()
    collision=root/f"fit{serial+1}.perm_test.1D";collision.write_text("preserve\n")
    invoke("behavior","correlation",["-permute_load",pf,"-permute_test"],good=False,contains="already exists")
    assert collision.read_text()=="preserve\n"
    passed("explicit opt-in, mapping-only compatibility and inference-output protection")
    help_text=run(exe,["-help"]).stdout
    assert "Subj Memory RT InputFile" in help_text and "Subj Condition InputFile" in help_text
    assert "Example 1" in help_text and "Example 2" in help_text and "M4d calibration is pending" in help_text
    passed("help includes behavioral/task data tables and replay instructions")
    return dict(binary=str(exe),checks=checks,calibration="not performed")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--bin",required=True);parser.add_argument("--report")
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="afni-pls-m4b-") as folder: report=audit(args,Path(folder))
    if args.report: Path(args.report).write_text(json.dumps(report,indent=2)+"\n")
    print(f"Passed {len(report['checks'])} M4b null-statistic audit groups")
