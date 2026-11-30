#!/usr/bin/env python3
"""Synthetic M2 audit of an explicitly selected 3dPLS executable.

No installed AFNI is used implicitly. NumPy and a small existing NIfTI writer
are the only required Python dependencies. Optional --pyls-root compares a
pinned upstream checkout with no permutations/bootstrap/CV. Temporary files
are removed on success or failure; --report records versions and test names.
"""
import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

import numpy as np
from numpy.testing import assert_allclose
import oracle

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "rsa_audit"))
from niftiio import write_nifti


def read_map(path):
    """Read scalar NIfTI-1 output, retaining headers for geometry/metadata tests."""
    path = Path(path)
    raw = gzip.open(path, "rb").read() if path.suffix == ".gz" else path.read_bytes()
    assert struct.unpack_from("<i", raw)[0] == 348
    dim = struct.unpack_from("<8h", raw, 40)
    dtype = {2: "u1", 4: "<i2", 16: "<f4"}[struct.unpack_from("<h", raw, 70)[0]]
    offset = int(struct.unpack_from("<f", raw, 108)[0])
    nvox = int(np.prod(dim[1:4]))
    data = np.frombuffer(raw, dtype=dtype, offset=offset).reshape(-1, nvox).T.copy()
    slope, intercept = struct.unpack_from("<2f", raw, 112)
    if slope:
        data = data * slope + intercept
    return data, raw[:offset]


def write_matrix(path, x, shape=(4, 3, 2), slope=1., intercept=0.):
    """Rows are bricks; columns follow AFNI's zero-based x-fast voxel indices."""
    arr = np.asarray(x).T.reshape((*shape, len(x)), order="F")
    write_nifti(path, arr)
    if slope != 1 or intercept != 0:
        raw = bytearray(path.read_bytes())
        struct.pack_into("<2f", raw, 112, slope, intercept)
        path.write_bytes(raw)


def table(path, xfile, y, subjects=None, groups=None, conditions=None):
    subjects = subjects or [f"s{i}" for i in range(len(y))]
    header = ["Subj"] + (["Group"] if groups else []) + (["Condition"] if conditions else [])
    header += [f"y{j}" for j in range(y.shape[1])] + ["InputFile"]
    rows = [header]
    for i in range(len(y)):
        row = [subjects[i]] + ([groups[i]] if groups else []) + ([conditions[i]] if conditions else [])
        rows.append(row + [str(v) for v in y[i]] + [f"{xfile}[{i}]"])
    with path.open("w") as f:
        csv.writer(f, delimiter=" ", lineterminator="\n").writerows(rows)
    return rows


def run(exe, args, good=True, contains=None):
    env = {**os.environ, "AFNI_DECONFLICT": "NO", "OMP_NUM_THREADS": "1"}
    proc = subprocess.run([str(exe), *map(str, args)], capture_output=True, text=True, env=env)
    assert "ERROR: AddressSanitizer" not in proc.stderr and "runtime error:" not in proc.stderr, proc.stderr
    assert (proc.returncode == 0) == good, proc.stdout + proc.stderr
    if contains:
        assert contains.lower() in (proc.stdout + proc.stderr).lower(), proc.stderr
    return proc


def check_fit(stem, fit, subjects, groups, conditions, xmask, tolerance=1e-10):
    """Check weights via reconstruction and sign/subspace invariants, then scores."""
    meta = json.loads(stem.with_suffix(".json").read_text())
    rank = int(np.count_nonzero(fit["s"] > tolerance * fit["s"][0]))
    assert meta["rank"] == rank
    assert meta["cell_weighting"] == "equal" and meta["inference"] is None
    assert_allclose(meta["singular_values"], fit["s"], rtol=1e-10, atol=1e-10)
    lv = np.loadtxt(str(stem)+".lv.1D", ndmin=2)
    assert_allclose(lv[:, 1], fit["s"], rtol=1e-10, atol=1e-10)
    assert_allclose(lv[:, 2], fit["fraction"], rtol=1e-10, atol=1e-10)
    assert np.array_equal(lv[:, 3], np.arange(len(lv)) < rank)
    indices = np.flatnonzero(xmask)[fit["valid"]]
    assert meta["feature_voxel_indices"] == indices.tolist()
    mask, mh = read_map(str(stem)+".mask.nii.gz")
    valid, vh = read_map(str(stem)+".valid.nii.gz")
    assert np.array_equal(mask[:, 0], xmask)
    assert np.array_equal(np.flatnonzero(valid[:, 0]), indices)
    assert struct.unpack_from("<h", vh, 68)[0] == 0  # no NIfTI statistic intent
    assert_allclose(struct.unpack_from("<12f", vh, 280), [2,0,0,0, 0,2,0,0, 0,0,2,0])
    assert_allclose(meta["ijk_to_dicom"], [-2,0,0,0, 0,-2,0,0, 0,0,2,0, 0,0,0,1])
    with open(str(stem)+".rows.tsv") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [r["Subj"] for r in rows] == subjects
    assert [r["Group"] for r in rows] == groups
    assert [r["Condition"] for r in rows] == conditions
    assert [int(r["brick_index"]) for r in rows] == list(range(len(rows)))
    assert [r["subject"] for r in meta["inputs"]] == subjects
    for actual, expected in zip(meta["cells"], fit["transforms"]):
        for key in ("xmean", "xscale", "ymean", "yscale"):
            assert_allclose(actual[key[0]+"_"+key[1:]], expected[key], rtol=1e-12, atol=1e-12)
    scores = np.loadtxt(str(stem)+".scores.1D", ndmin=2)
    assert np.array_equal(scores[:, 0], np.arange(len(subjects))+1)
    assert scores.shape[1] == 1+2*rank
    if not rank:
        assert not Path(str(stem)+".salience.nii.gz").exists()
        assert meta["squared_norm_fraction"] == [None]*len(lv)
        return meta, None, None
    maps, header = read_map(str(stem)+".salience.nii.gz")
    assert maps.shape[1] == rank
    assert not np.any(maps[~valid[:, 0].astype(bool)])
    v = maps[indices].astype(float)
    u = np.loadtxt(str(stem)+".ysal.1D", ndmin=2)[:, 3].reshape(-1, rank)
    assert b"LV1_salience" in header
    # Float map serialization sets the 1e-7 tolerance; text factors stay double.
    assert_allclose(v.T @ v, np.eye(rank), atol=1e-7)
    assert_allclose(u.T @ u, np.eye(rank), atol=1e-10)
    expected_r = (fit["u"][:, :rank] * fit["s"][:rank]) @ fit["v"][:, :rank].T
    # Each serialized V entry has at most half a float32 ULP of rounding
    # error. Propagate that bound through U*S: cancellation can make a fixed
    # elementwise relative tolerance inappropriate for reconstructed R.
    half_ulp = 0.5*np.spacing(np.abs(v).astype(np.float32)).astype(float)
    map_roundoff = (np.abs(u)*lv[:rank, 1]) @ half_ulp.T
    residual = np.abs((u*lv[:rank, 1]) @ v.T-expected_r)
    numerical_roundoff = 1e-10*max(1.,np.linalg.norm(expected_r))
    assert np.all(residual <= map_roundoff+numerical_roundoff), (residual,map_roundoff)
    # A tied basis can rotate; use its full retained projector.
    assert_allclose(v @ v.T, fit["v"][:, :rank] @ fit["v"][:, :rank].T, atol=1e-7)
    rotation = fit["v"][:, :rank].T @ v
    assert_allclose(scores[:, 1:rank+1], fit["x_scores"][:, :rank] @ rotation, atol=2e-6, rtol=2e-7)
    assert_allclose(scores[:, rank+1:], fit["y_scores"][:, :rank] @ rotation, atol=2e-6, rtol=2e-7)
    return meta, v, u


def audit(args, root):
    exe = Path(args.bin).resolve(strict=True)
    report = dict(binary=str(exe), version=run(exe, ["-ver"]).stdout.strip(), numpy=np.__version__, checks=[])
    def passed(name):
        report["checks"].append(name)
        print("PASS", name, flush=True)
    rng = np.random.default_rng(20261130)
    mask = np.ones(24, dtype=bool); mask[-2:] = False
    maskfile = root/"mask.nii"; write_matrix(maskfile, mask[None, :].astype(np.int16))
    xf, tf = root/"inputs.nii", root/"table.txt"
    def invoke(stem, normalization="correlation", extra=(), tab=tf, maskargs=None, good=True, contains=None):
        opts = ["-method","pls","-mode","behavior","-behav","y0,y1",
                "-dataTable", "@"+str(tab), "-normalization",normalization,"-prefix",str(stem)+".nii.gz"]
        opts += maskargs if maskargs is not None else ["-mask",str(maskfile)]
        return run(exe, opts+list(extra), good, contains)
    external = []
    for repeated in (False, True):
        ids = [(f"s{g}_{s}", f"G{g}", f"C{c}") for g, ns in enumerate([4,5] if repeated else [9])
               for c in range(2 if repeated else 1) for s in range(ns)]
        ids = [ids[i] for i in rng.permutation(len(ids))]
        subjects, groups, conditions = map(list, zip(*ids))
        n = len(ids); x = rng.normal(size=(n,24)).astype(np.float32)
        y = (rng.normal(size=(n,2))+x[:, :2]).astype(np.float32)
        x[:, 0] = 4  # constant feature excluded from every cell
        if repeated:
            x[np.array(groups)==groups[0], 1] = 3  # constant in only some cells
        x[:, -1] = np.nan  # irrelevant out-of-mask data must not affect the fit
        write_matrix(xf, x); table(tf, xf, y, subjects, groups, conditions)
        for norm in ("correlation","covariance"):
            stem=root/f"case_{int(repeated)}_{norm}"
            invoke(stem, norm)
            fit=oracle.behavior(x[:,mask],y,subjects,groups,conditions,norm)
            meta,v,u=check_fit(stem,fit,subjects,groups,conditions,mask)
            external.append((x[:,mask].copy(),y.copy(),fit,norm,v,u))
            passed(f"{'repeated unequal groups' if repeated else 'independent subjects'} {norm}: reconstruction, scores, geometry, identities")
        # A user cutoff must affect output maps and scores, but not the spectrum.
        stem=root/f"cutoff_{int(repeated)}"; invoke(stem, extra=["-rank_tol","0.9"])
        fit=oracle.behavior(x[:,mask],y,subjects,groups,conditions)
        check_fit(stem,fit,subjects,groups,conditions,mask,0.9)
        passed("retained-only maps/scores with full spectrum")
    # Invalid command/design/data errors must not produce partial analyses.
    original=tf.read_text()
    failures = [([], [], "exactly one"), (["-mask",str(maskfile),"-automask"],[],"exactly one"),
                (None,["-rank_tol","nan"],"rank_tol"), (None,["-nperm","5"],"unsupported")]
    for k,(ma,extra,message) in enumerate(failures):
        stem=root/f"bad_options{k}"; invoke(stem,extra=extra,maskargs=ma,good=False,contains=message)
        assert not list(root.glob(stem.name+".*"))
    for k,(change,message) in enumerate([
        (lambda s: "\n".join(s.splitlines()[:-1])+"\n", "missing"),
        (lambda s: s+s.splitlines()[1]+"\n", "duplicate"),
        (lambda s: s.replace("y0 y1", "y0 other"), "y1"),
        (lambda s: s.replace(str(y[0,0]), "nan", 1), "finite"),
        (lambda s: s.replace(f"{xf}[0]", str(xf)), "one")]):
        tf.write_text(change(original)); stem=root/f"bad_data{k}"
        invoke(stem,good=False,contains=message); assert not list(root.glob(stem.name+".*"))
    tf.write_text(original)
    x[0,3]=np.inf; write_matrix(xf,x)
    # Follow the existing AFNI NIfTI reader's repair convention, rather than
    # requiring original nonfinite file values to survive loading.
    stem=root/"afni_reader"; invoke(stem)
    loaded=x.copy(); loaded[0,3]=0
    fit=oracle.behavior(loaded[:,mask],y,subjects,groups,conditions)
    meta,_,_=check_fit(stem,fit,subjects,groups,conditions,mask)
    assert meta["invalid_input_policy"]=="AFNI loader conventions"
    x[0,3]=0; write_matrix(xf,x)
    raw=bytearray(maskfile.read_bytes()); struct.pack_into("<f",raw,292,1.); maskfile.write_bytes(raw)
    invoke(root/"bad_grid",good=False,contains="mismatch")
    write_matrix(maskfile,np.zeros((1,24),dtype=np.int16))
    invoke(root/"empty",good=False,contains="empty analysis mask")
    write_matrix(maskfile,mask[None,:].astype(np.int16))
    truncated=root/"truncated.nii"; truncated.write_bytes(maskfile.read_bytes()[:360])
    invoke(root/"truncated_mask",maskargs=["-mask",str(truncated)],good=False,contains="cannot load")
    multimask=root/"multimask.nii"
    write_matrix(multimask,np.vstack((np.zeros(24),mask)).astype(np.int16))
    invoke(root/"selected_mask",maskargs=["-mask",str(multimask)+"[1]"])
    chosen,_=read_map(str(root/"selected_mask")+".mask.nii.gz")
    assert np.array_equal(chosen[:,0],mask)
    passed("mask/options/design/behavior/grid errors and standard AFNI input conventions")
    stem=root/"case_1_covariance"; before=Path(str(stem)+".json").read_bytes()
    invoke(stem,good=False,contains="already exists")
    assert Path(str(stem)+".json").read_bytes()==before
    passed("overwrite prevention")

    # Scaled integer input and omitted optional roles; quoted subject identity.
    x=rng.integers(-50,50,(8,24),dtype=np.int16); y=rng.normal(size=(8,2)).astype(np.float32)
    subjects=[f"person {i}" for i in range(8)]; groups=["All"]*8; conditions=["All"]*8
    write_matrix(xf,x,slope=2.5,intercept=7.); rows=table(tf,xf,y,subjects)
    fit=oracle.behavior((x[:,mask]*2.5+7).astype(np.float32),y,subjects,groups,conditions,"covariance")
    stem=root/"scaled"; invoke(stem,"covariance")
    check_fit(stem,fit,subjects,groups,conditions,mask)
    passed("NIfTI scaling, absent Group/Condition, quoted identifiers")
    for slope in (2.5,-2.5):
        write_matrix(xf,x,slope=slope)
        fit_scaled=oracle.behavior((x[:,mask]*slope).astype(np.float32),y,subjects,groups,conditions,"covariance")
        stem=root/("positive_factor" if slope>0 else "negative_factor")
        invoke(stem,"covariance"); check_fit(stem,fit_scaled,subjects,groups,conditions,mask)
    # Standard AFNI readers handle compression, byte order and scaling.
    write_matrix(xf,x.astype(np.float32),slope=-2.5,intercept=7.)
    raw=bytearray(xf.read_bytes())
    # Swap every numeric NIfTI header field, leaving text and extension bytes.
    for start,end,size in [(0,4,4),(32,36,4),(36,38,2),(40,56,2),(56,68,4),
                           (68,76,2),(76,120,4),(120,122,2),(124,148,4),
                           (252,256,2),(256,328,4)]:
        for pos in range(start,end,size): raw[pos:pos+size]=raw[pos:pos+size][::-1]
    raw[352:]=np.frombuffer(raw[352:],dtype="<f4").astype(">f4").tobytes()
    zipped=root/"bigendian.nii.gz"
    with gzip.open(zipped,"wb") as f: f.write(raw)
    table(tf,zipped,y,subjects)
    # Existing AFNI float32 loading with a nonzero intercept applies slope
    # in the buffer and retains it as a brick factor. The standard extractor
    # applies that factor again. Record this loader limitation explicitly;
    # this is a compatibility check, not a claim of correct NIfTI scaling.
    loaded_float=((x[:,mask]*-2.5+7)*-2.5).astype(np.float32)
    fit_scaled=oracle.behavior(loaded_float,y,subjects,groups,conditions,"covariance")
    stem=root/"swapped"; invoke(stem,"covariance"); check_fit(stem,fit_scaled,subjects,groups,conditions,mask)
    write_matrix(xf,x.astype(np.float32),slope=2.5,intercept=7.)
    raw=bytearray(xf.read_bytes())
    struct.pack_into("<2h",raw,70,64,64)  # float64 source, converted by AFNI
    struct.pack_into("<f",raw,108,0.)
    raw[344:348]=b"ni1\0"
    paired=root/"paired.hdr"; paired.write_bytes(raw[:352])
    payload=np.frombuffer(raw[352:],dtype="<f4").astype("<f8")
    paired.with_suffix(".img").write_bytes(payload.tobytes())
    table(tf,paired,y,subjects); stem=root/"paired_double"
    invoke(stem,"covariance"); check_fit(stem,fit,subjects,groups,conditions,mask)
    write_matrix(xf,x,slope=2.5,intercept=7.); rows=table(tf,xf,y,subjects)
    passed("signed slopes, gzip and big-endian/paired/float64 NIfTI")
    # The AFNI output path must also produce a bucket with no statistical codes.
    stem=root/"native"
    run(exe,["-method","pls","-mode","behavior","-behav","y0,y1","-mask",maskfile,
             "-dataTableFile",tf,"-prefix",stem])
    heads=list(root.glob("native.salience+*.HEAD")); assert len(heads)==1
    header=heads[0].read_text(); assert "LV1_salience" in header and "BRICK_STATAUX" not in header
    brik=Path(str(heads[0])[:-4]+"BRIK")
    data=brik.read_bytes() if brik.exists() else gzip.open(str(brik)+".gz","rb").read()
    v=np.frombuffer(data,dtype="<f4").reshape(-1,24).T[mask]
    fit=oracle.behavior((x[:,mask]*2.5+7).astype(np.float32),y,subjects,groups,conditions)
    assert np.isfinite(v).all()
    assert_allclose(np.einsum("ik,jk->ij",v,v),fit["v"]@fit["v"].T,atol=1e-7)
    stem=root/"inline"
    run(exe,["-method","pls","-mode","behavior","-behav","y0,y1","-dataTable",
             *[v for row in rows for v in row],"-mask",maskfile,"-prefix",str(stem)+".nii.gz"])
    check_fit(stem,fit,subjects,groups,conditions,mask)
    passed("AFNI output, file/inline tables, no statistic tags")
    labelrows=[row.copy() for row in rows]
    for i,row in enumerate(labelrows[1:]): row[-1]=f"{heads[0]}[LV{i%2+1}_salience]"
    with tf.open("w") as f: csv.writer(f,delimiter=" ",lineterminator="\n").writerows(labelrows)
    stem=root/"labels"; invoke(stem)
    metadata=json.loads(Path(str(stem)+".json").read_text())
    assert [i["brick_index"] for i in metadata["inputs"]]==[i%2 for i in range(8)]
    assert [i["brick_label"] for i in metadata["inputs"]]==[f"LV{i%2+1}_salience" for i in range(8)]
    expected=oracle.behavior(v[:,np.arange(8)%2].T,y,subjects,groups,conditions)
    assert_allclose(metadata["singular_values"],expected["s"],atol=1e-10)
    passed("AFNI labeled sub-brick selection and resolved identities")
    # Exact rank-zero and tied spectra have defined output behavior.
    x=np.tile([-1,1,-1,1],(24,1)).T.astype(np.float32)
    y=np.array([[-1,-2],[-1,-2],[1,2],[1,2]],dtype=np.float32)
    write_matrix(xf,x); table(tf,xf,y); ids=[f"s{i}" for i in range(4)]
    fit=oracle.behavior(x[:,mask],y,ids,["All"]*4,["All"]*4,"covariance")
    stem=root/"zero"; invoke(stem,"covariance"); check_fit(stem,fit,ids,["All"]*4,["All"]*4,mask)
    x[:,:]=0; x[:,0]=[-1,1,-1,1]; x[:,1]=[-1,-1,1,1]; y=x[:,:2].copy()
    write_matrix(xf,x); table(tf,xf,y)
    fit=oracle.behavior(x[:,mask],y,ids,["All"]*4,["All"]*4)
    stem=root/"tied"; invoke(stem); check_fit(stem,fit,ids,["All"]*4,["All"]*4,mask)
    passed("zero cross-covariance and tied-subspace behavior")

    # Automask uses only selected rows and excludes all-zero features.
    shape=(20,20,20); coords=np.indices(shape); dist=((coords-9.5)**2).sum(axis=0)
    blob=np.where(dist<49,100.,0.).reshape(-1,order="F")
    x=np.array([blob*(1+0.02*i) for i in range(6)],dtype=np.float32)
    x[:,4210]=0; y=np.column_stack((np.arange(6),np.arange(6)**2)).astype(np.float32)
    write_matrix(xf,np.vstack((x,np.full(len(blob),10000.))),shape)
    table(tf,xf,y); stem=root/"auto"; invoke(stem,maskargs=["-automask"])
    meta=json.loads(Path(str(stem)+".json").read_text()); am,_=read_map(str(stem)+".mask.nii.gz")
    assert 0<meta["n_mask"]<len(blob) and meta["automask_nonfinite_excluded"]==0
    assert am[4210,0]==0 and not am[blob==0].any()
    if args.automask_bin:
        mean=np.abs(x).mean(axis=0)
        meanfile=root/"mean.nii"; write_matrix(meanfile,mean[None,:],shape)
        ref=root/"refmask.nii"
        run(Path(args.automask_bin).resolve(strict=True),["-prefix",ref,meanfile])
        expected,_=read_map(ref); expected[4210,0]=0; expected[blob==0]=0
        assert np.array_equal(am,expected)
    passed("selected-row mean-absolute automask and all-zero exclusion")

    if args.pyls_root:
        sys.path.insert(0,str(Path(args.pyls_root).resolve(strict=True)))
        import pyls
        import scipy
        import sklearn
        commit=subprocess.check_output(["git","-C",args.pyls_root,"rev-parse","HEAD"],text=True).strip()
        assert commit=="e0ff056fe59bbc8d0334d63bbba316708eede75c", commit
        for x,y,fit,norm,v,u in external:
            order=np.concatenate([idx for _,_,idx in fit["cells"]])
            ng=len(set(g for g,_,_ in fit["cells"])); nc=len(fit["cells"])//ng
            sizes=[len(fit["cells"][i*nc][2]) for i in range(ng)]
            ref=pyls.behavioral_pls(x[order][:,fit["valid"]].astype(float),y[order].astype(float),
                groups=sizes,n_cond=nc,n_perm=0,n_boot=0,n_split=0,test_split=None,
                seed=0,verbose=False,covariance=norm=="covariance")
            assert_allclose(ref.singvals,fit["s"],rtol=1e-10,atol=1e-10)
            assert_allclose((ref.y_weights*ref.singvals)@ref.x_weights.T,fit["r"],rtol=1e-10,atol=1e-10)
            assert_allclose(v@v.T,ref.x_weights@ref.x_weights.T,atol=1e-7)
            # Upstream scores use raw inputs, whereas 3dPLS uses cell transforms.
            assert_allclose(ref.x_scores,x[order][:,fit["valid"]]@ref.x_weights,atol=1e-10)
        report["pyls"]=dict(commit=commit,version=pyls.__version__,scipy=scipy.__version__,
                            sklearn=sklearn.__version__,score_convention="raw upstream scores; transformed 3dPLS scores")
        passed("pyls correlation/covariance, independent/repeated unequal groups")
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin",required=True)
    parser.add_argument("--automask-bin")
    parser.add_argument("--pyls-root")
    parser.add_argument("--report")
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="afni-pls-m2-") as folder:
        report=audit(args,Path(folder))
    if args.report:
        Path(args.report).write_text(json.dumps(report,indent=2)+"\n")
    print(f"Passed {len(report['checks'])} CLI audit groups: {report['binary']}")
