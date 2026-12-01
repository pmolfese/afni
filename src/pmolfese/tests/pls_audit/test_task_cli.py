#!/usr/bin/env python3
"""M3 task/contrast audit against formulas and optional pinned pyls.

Use --bin to select the newly built executable explicitly. Reuses the M2
synthetic NIfTI/table helpers; all datasets are temporary. No inference or
external test data. --pyls-root is optional and requires requirements-pyls.txt.
"""
import argparse
import csv
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
import oracle
from test_cli import read_map, run, table, write_matrix


def contrast_options(layout, coefficients, names, order=None):
    """Build named symbolic expressions in arbitrary cell-term order."""
    if order is None:
        order = np.arange(len(layout))[::-1]
    args=[]
    for j,name in enumerate(names):
        terms=[f"{coefficients[i,j]:+.17g}*'{layout[i][0]}/{layout[i][1]}'" for i in order]
        args += ["-contrast", name, "SYM: " + " ".join(terms)]
    return args


def verify(stem, x, subjects, groups, conditions, mask, coefficient=None, names=None, tol=1e-10):
    """Validate task means, rank, joint factor subspaces, scores and raw contrasts."""
    fit = oracle.task(x[:, mask], subjects, groups, conditions)
    rank = int(np.count_nonzero(fit["s"] > tol*fit["s"][0]))
    meta = json.loads(Path(str(stem)+".json").read_text())
    assert meta["mode"] == "task" and meta["normalization"] == "none"
    assert meta["task_centering"] == "within_group_equal_condition_mean"
    assert meta["n_features"] == mask.sum() and meta["n_behavior"] == 0
    assert meta["rank"] == rank and meta["behavior_columns"] == []
    assert meta["feature_voxel_indices"] == np.flatnonzero(mask).tolist()
    assert_allclose(meta["singular_values"], fit["s"], rtol=1e-10, atol=1e-10)
    assert_allclose([c["cell_mean"] for c in meta["cells"]], fit["means"], rtol=1e-12, atol=1e-12)
    assert_allclose([c["centered_mean"] for c in meta["cells"]], fit["r"], rtol=1e-12, atol=1e-12)
    # Learn centers independently from the original observations/layout.
    centered = x[:, mask].astype(float).copy()
    for g in dict.fromkeys(groups):
        cells = [i for i,(gg,_,_) in enumerate(fit["cells"]) if gg == g]
        mean = fit["means"][cells].mean(axis=0)
        for i in cells:
            assert_allclose(meta["cells"][i]["x_mean"], mean, atol=1e-12)
            assert_array_equal(meta["cells"][i]["x_scale"], np.ones(mask.sum()))
            assert meta["cells"][i]["y_mean"] == [] and meta["cells"][i]["y_scale"] == []
            centered[fit["cells"][i][2]] -= mean
    with open(str(stem)+".rows.tsv") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [r["Subj"] for r in rows] == subjects
    assert [r["Group"] for r in rows] == groups
    assert [r["Condition"] for r in rows] == conditions
    expected_cells = np.zeros(len(x), dtype=int)
    for i,(_,_,idx) in enumerate(fit["cells"]): expected_cells[idx] = i+1
    assert_array_equal([int(r["cell"]) for r in rows], expected_cells)
    valid,header = read_map(str(stem)+".valid.nii.gz")
    assert_array_equal(valid[:,0], mask)
    assert struct.unpack_from("<h",header,68)[0] == 0
    lv = np.loadtxt(str(stem)+".lv.1D", ndmin=2)
    assert_allclose(lv[:,1], fit["s"], rtol=1e-10, atol=1e-10)
    assert_allclose(lv[:,2], fit["fraction"], rtol=1e-10, atol=1e-10)
    assert_array_equal(lv[:,3], np.arange(len(lv)) < rank)
    scores = np.loadtxt(str(stem)+".scores.1D", ndmin=2)
    assert scores.shape == (len(x),rank+1)  # no manufactured Y scores
    assert_array_equal(scores[:,0], np.arange(len(x))+1)
    v = None
    if rank:
        maps,header = read_map(str(stem)+".salience.nii.gz")
        assert maps.shape[1] == rank and not np.any(maps[~mask])
        assert b"LV1_salience" in header
        v = maps[mask].astype(float)
        ysal = np.loadtxt(str(stem)+".ysal.1D", ndmin=2)
        assert_array_equal(ysal[:,0], np.repeat(np.arange(len(fit["cells"]))+1,rank))
        assert_array_equal(ysal[:,1], np.zeros(len(ysal)))
        assert_array_equal(ysal[:,2], np.tile(np.arange(rank)+1,len(fit["cells"])))
        u = ysal[:,3].reshape(-1,rank)
        assert_allclose(u.T@u, np.eye(rank), atol=1e-10)
        assert_allclose(v.T@v, np.eye(rank), atol=1e-7)
        assert_allclose(v@v.T, fit["v"][:,:rank]@fit["v"][:,:rank].T, atol=1e-7)
        expected = (fit["u"][:,:rank]*fit["s"][:rank])@fit["v"][:,:rank].T
        assert_allclose((u*lv[:rank,1])@v.T, expected, rtol=2e-7, atol=2e-7)
        assert_allclose(scores[:,1:], centered@v, rtol=2e-7, atol=2e-6)
    else:
        assert meta["status"] == "zero_centered_means"
        assert meta["squared_norm_fraction"] == [None]*len(lv)
        assert not Path(str(stem)+".salience.nii.gz").exists()
        assert all(line.startswith("#") for line in Path(str(stem)+".ysal.1D").read_text().splitlines())
    if coefficient is not None:
        ref = oracle.contrasts(fit, coefficient)
        assert meta["contrasts"]["names"] == names
        assert meta["contrasts"]["input"] == "inline"
        assert len(meta["contrasts"]["expressions"]) == len(names)
        assert_allclose(meta["contrasts"]["coefficients_cell_by_contrast"], ref["coefficients"], atol=1e-14)
        assert_allclose(meta["contrasts"]["pattern_norm"], ref["norm"], atol=1e-10)
        patterns,header = read_map(str(stem)+".contrast.nii.gz")
        assert not np.any(patterns[~mask]) and patterns.shape[1] == len(names)
        assert b"C1_pattern" in header and struct.unpack_from("<h",header,68)[0] == 0
        assert_allclose(patterns[mask], ref["pattern"], rtol=2e-7, atol=2e-7)
        norms = np.loadtxt(str(stem)+".contrasts.1D", ndmin=2)
        assert_array_equal(norms[:,0], np.arange(len(names))+1)
        assert_allclose(norms[:,1], ref["norm"], rtol=1e-10, atol=1e-10)
        coeffs = np.loadtxt(str(stem)+".contrast_coefficients.1D", ndmin=2)
        assert_array_equal(coeffs[:,0], np.repeat(np.arange(len(fit["cells"]))+1,len(names)))
        assert_array_equal(coeffs[:,1], np.tile(np.arange(len(names))+1,len(fit["cells"])))
        assert_allclose(coeffs[:,2].reshape(coefficient.shape), ref["coefficients"], atol=1e-14)
        cscores = np.loadtxt(str(stem)+".contrast_scores.1D", ndmin=2)
        assert_array_equal(cscores[:,0], np.arange(len(x))+1)
        assert_allclose(cscores[:,1:], centered@ref["pattern"], rtol=1e-10, atol=1e-10)
    else:
        assert "contrasts" not in meta
        assert not list(stem.parent.glob(stem.name+".contrast*"))
    return fit,meta,v


def audit(args, root):
    exe = Path(args.bin).resolve(strict=True)
    report = dict(binary=str(exe),version=run(exe,["-ver"]).stdout.strip(),numpy=np.__version__,checks=[])
    def passed(name):
        report["checks"].append(name); print("PASS",name,flush=True)
    rng = np.random.default_rng(20261130)
    mask = np.ones(24,dtype=bool); mask[-2:]=False
    maskfile,xf,tf = [root/name for name in ("mask.nii","input.nii","rows.txt")]
    write_matrix(maskfile, mask[None,:].astype(np.int16))
    def invoke(name, contrast=False, extra=(), good=True, contains=None):
        stem=root/name
        opts=["-method","pls","-mode","task","-mask",maskfile,"-prefix",str(stem)+".nii.gz","-dataTable","@"+str(tf)]
        if contrast: opts += contrast_args
        run(exe,opts+list(extra),good,contains)
        if not good: assert not list(root.glob(name+".*"))
        return stem
    external=[]
    for sizes in ([3,3],[3,5]):
        case="balanced" if sizes[0]==sizes[1] else "unequal"
        ids=[(f"person {g}_{s}",f"group {g}",f"condition {c}") for g,ns in enumerate(sizes)
             for c in range(3) for s in range(ns)]
        ids=[ids[i] for i in rng.permutation(len(ids))]
        subjects,groups,conditions=map(list,zip(*ids))
        layout=oracle.cells(subjects,groups,conditions)
        x=rng.integers(-4,5,(len(ids),24)).astype(np.float32)
        for i,(_,_,idx) in enumerate(layout):
            x[idx] += 32*(i//3)+4*(i%3)
            x[idx,0]=i%3  # zero within-cell variance, real task signal
            x[idx,1]=17   # globally constant, retained
            x[idx,2]=100*(i//3)  # only a group main effect, centered to zero
        x[:,-1]=np.nan
        write_matrix(xf,x); table(tf,xf,np.empty((len(x),0)),subjects,groups,conditions)
        c=np.zeros((6,3)); c[:3,:2]=[[1,1],[0,-1],[-1,0]]; c[3:,2]=[-1,1,0]
        names=["first minus last","first_minus_second","second_group"]
        contrast_args=contrast_options(layout,c,names)
        stem=invoke(case,True); fit,meta,v=verify(stem,x,subjects,groups,conditions,mask,c,names)
        assert not np.any(np.array([cell["centered_mean"] for cell in meta["cells"]])[:,1:3])
        external.append((x[:,mask].astype(float),fit,sizes,v))
        plain=invoke(case+"_plain"); verify(plain,x,subjects,groups,conditions,mask)
        assert Path(str(plain)+".scores.1D").read_bytes()==Path(str(stem)+".scores.1D").read_bytes()
        passed(case+": means, equal cells, constant features, task scores, named overlapping contrasts")
        # Positive rescaling changes nothing; sign reversal must reverse pattern
        # and scores without reorientation, while retaining its norm.
        changed=c*np.array([-13.,1e100,0.01])
        contrast_args=contrast_options(layout,changed,names,order=rng.permutation(6))
        flipped=invoke(case+"_flipped",True); verify(flipped,x,subjects,groups,conditions,mask,changed,names)
        before,_=read_map(str(stem)+".contrast.nii.gz"); after,_=read_map(str(flipped)+".contrast.nii.gz")
        assert_allclose(after,before*[-1,1,1],atol=1e-7)
        # Even a heavily truncated task SVD must not truncate fixed patterns.
        single=c[:,:1]; contrast_args=contrast_options(layout,single,names[:1])
        cut=invoke(case+"_cut",True,["-rank_tol","0.9"])
        _,cutmeta,_=verify(cut,x,subjects,groups,conditions,mask,single,names[:1],tol=0.9)
        assert cutmeta["rank"] < meta["rank"]
        after,_=read_map(str(cut)+".contrast.nii.gz"); assert_allclose(after,before[:,:1],atol=1e-7)
        passed(case+": sign/order/scale invariance and contrasts independent of LV truncation")

    # Invalid symbolic expressions must stop before scientific output.
    invalid=[(["-contrasts","unused.txt"],"unsupported"),
             (["-contrast","bad","+A -B"],"SYM:"),
             (["-contrast","bad","SYM:"],"empty"),
             (["-contrast","bad","SYM: +unknown -other"],"unknown"),
             (["-contrast","bad","SYM: condition"],"needs + or -"),
             (["-contrast","bad","SYM: +nan*cell"],"finite"),
             (["-contrast","bad","SYM: +'unterminated"],"unmatched")]
    cell=f"'{layout[0][0]}/{layout[0][1]}'"
    invalid.append((["-contrast","bad",f"SYM: +{cell} -{cell}"],"repeated"))
    valid=contrast_options(layout,c[:,:1],["same"])
    invalid.append((valid+valid,"duplicate contrast name"))
    for i,(bad_args,message) in enumerate(invalid):
        invoke(f"bad_inline{i}",extra=bad_args,good=False,contains=message)
    for name,bad,message in [("zero",np.zeros_like(c),"zero"),
         ("dependent",np.column_stack((c[:,0],c[:,0],c[:,2])),"dependent"),
         ("group_main",np.column_stack((np.array([1,1,1,-1,-1,-1]),c[:,1:])),"sum to zero"),
         ("nonfinite",np.full_like(c,np.nan),"finite")]:
        contrast_args=contrast_options(layout,bad,names); invoke("bad_"+name,True,good=False,contains=message)
    contrast_args=contrast_options(layout,c,names)
    for i,extra in enumerate((["-normalization","covariance"],["-behav","y0"],["-centering","grand"])):
        invoke(f"bad_mode{i}",extra=extra,good=False)
    original_rows=tf.read_text(); tf.write_text("\n".join(original_rows.splitlines()[:-1])+"\n")
    invoke("missing_subject_condition",good=False,contains="missing")
    tf.write_text(original_rows)
    passed("missing/duplicate/unknown cells, names, invalid coefficients and unsupported options")

    # Identical condition means (but subject variation) give rank zero; all
    # contrast outputs still exist, with zero values and named coefficients.
    subjects=[f"s{s}" for s in range(2) for _ in range(3)]
    groups=["All"]*6; conditions=["A","B","C"]*2
    x=np.repeat(np.array([np.arange(24),np.arange(24)+2],dtype=np.float32),3,axis=0)
    layout=oracle.cells(subjects,groups,conditions)
    cc=np.array([[1,1],[0,-1],[-1,0]],dtype=float); nn=["A_C","A_B"]
    write_matrix(xf,x); table(tf,xf,np.empty((6,0)),subjects,None,conditions); contrast_args=contrast_options(layout,cc,nn)
    zero=invoke("zero",True); verify(zero,x,subjects,groups,conditions,mask,cc,nn)
    assert not np.any(read_map(str(zero)+".contrast.nii.gz")[0])
    # Two orthogonal centered cell patterns yield a tied singular subspace.
    # Four conditions and a Hadamard pair of integer-valued effects give
    # exactly equal singular values without requiring irrational inputs.
    subjects=[f"s{s}" for s in range(2) for _ in range(4)]; groups=["All"]*8; conditions=list("ABCD")*2
    x=np.zeros((8,24),dtype=np.float32); x[:,0]=[-1,1,-1,1]*2; x[:,1]=[-1,-1,1,1]*2
    layout=oracle.cells(subjects,groups,conditions); cc=np.array([[1,1],[-1,1],[1,-1],[-1,-1]],dtype=float)
    write_matrix(xf,x); table(tf,xf,np.empty((8,0)),subjects,None,conditions); contrast_args=contrast_options(layout,cc,nn)
    tied=invoke("tied",True); verify(tied,x,subjects,groups,conditions,mask,cc,nn)
    # A valid contrast orthogonal to the task signal has zero response despite
    # nonzero task rank; keep it rather than dropping the requested column.
    cc=np.array([[1],[-1],[-1],[1]],dtype=float); contrast_args=contrast_options(layout,cc,["no_response"])
    no_response=invoke("no_response",True); verify(no_response,x,subjects,groups,conditions,mask,cc,["no_response"])
    passed("rank-zero task, tied subspaces and valid zero-response contrasts")
    native=root/"native_task"
    run(exe,["-method","pls","-mode","task","-mask",maskfile,"-dataTableFile",tf,
             "-prefix",native]+contrast_args)
    for kind,label in (("salience","LV1_salience"),("contrast","C1_pattern")):
        heads=list(root.glob("native_task."+kind+"+*.HEAD")); assert len(heads)==1
        header=heads[0].read_text()
        assert label in header and "BRICK_STATAUX" not in header
    assert Path(str(native)+".scores.1D").read_bytes()==Path(str(no_response)+".scores.1D").read_bytes()
    assert Path(str(native)+".contrast_scores.1D").read_bytes()==Path(str(no_response)+".contrast_scores.1D").read_bytes()
    passed("native AFNI task/contrast labels, score parity and no statistic tags")
    table(tf,xf,np.empty((8,0)))
    invoke("one_condition",good=False,contains="two conditions")
    passed("single-condition task rejected")

    if args.pyls_root:
        sys.path.insert(0,str(Path(args.pyls_root).resolve(strict=True)))
        import pyls
        commit=subprocess.check_output(["git","-C",args.pyls_root,"rev-parse","HEAD"],text=True).strip()
        assert commit=="e0ff056fe59bbc8d0334d63bbba316708eede75c"
        for xx,fit,sizes,v in external:
            order=np.concatenate([idx for _,_,idx in fit["cells"]])
            # Use the group's first-seen order, not the fixture's creation order.
            sizes=[len(fit["cells"][i][2]) for i in range(0,len(fit["cells"]),3)]
            ref=pyls.meancentered_pls(xx[order],groups=sizes,n_cond=3,mean_centering=0,
                                     n_perm=0,n_boot=0,n_split=0,seed=0,verbose=False)
            assert_allclose(ref.singvals,fit["s"],rtol=1e-10,atol=1e-10)
            assert_allclose((ref.y_weights*ref.singvals)@ref.x_weights.T,fit["r"],rtol=1e-10,atol=1e-10)
            rank=fit["rank"]
            assert_allclose(v@v.T,ref.x_weights[:,:rank]@ref.x_weights[:,:rank].T,atol=1e-7)
        report["pyls"]={"commit":commit,"mean_centering":0,"comparison":"task matrices/spectrum/retained subspaces; no inference"}
        passed("pinned pyls mean_centering=0 for balanced and unequal groups")
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin",required=True)
    parser.add_argument("--pyls-root")
    parser.add_argument("--report")
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="afni-pls-m3-") as folder:
        report=audit(args,Path(folder))
    if args.report: Path(args.report).write_text(json.dumps(report,indent=2)+"\n")
    print(f"Passed {len(report['checks'])} task audit groups: {report['binary']}")
