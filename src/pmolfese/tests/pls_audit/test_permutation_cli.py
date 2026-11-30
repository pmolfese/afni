#!/usr/bin/env python3
"""M4a mapping/replay audit: independent enumeration, no inferential claims.

Select the new executable explicitly with --bin. --compare-bin additionally
checks byte-identical seeded and exact exports across two compiler builds.
"""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path
import tempfile
from urllib.parse import unquote

import numpy as np
from numpy.testing import assert_array_equal, assert_allclose
import oracle
from test_cli import run, table, write_matrix


def read_indices(path, subjects, groups, conditions):
    """Independently decode row identity and one-based destination/source maps."""
    lines=path.read_text().splitlines()
    header=lines[0].split()
    assert header[:2]==["3dPLS_PERMUTATIONS","1"]
    assert lines[3]=="direction destination_to_source"
    identities=[line.split() for line in lines if line.startswith("row ")]
    assert len(identities)==len(subjects)
    for i,row in enumerate(identities):
        assert row[:2]==["row",str(i+1)]
        assert [unquote(v) for v in row[2:]]==[subjects[i],groups[i],conditions[i]]
    mappings=[line.split() for line in lines if line.startswith("map ")]
    assert [int(row[1]) for row in mappings]==list(range(1,len(mappings)+1))
    maps=np.array([[int(v)-1 for v in row[2:]] for row in mappings])
    assert maps.shape==(len(mappings),len(subjects))
    assert_array_equal(maps[0],np.arange(len(subjects)))
    assert_array_equal(np.sort(maps,axis=1),np.tile(np.arange(len(subjects)),(len(maps),1)))
    assert lines[-1]=="end"
    return maps


def enumerate_maps(mode, subjects, groups, conditions):
    """Cartesian product of allowed permutations, independently of AFNI."""
    if mode=="behavior":
        membership=dict(zip(subjects,groups))
        strata=[[s for s,g in membership.items() if g==gg] for gg in dict.fromkeys(groups)]
        for pieces in itertools.product(*(itertools.permutations(v) for v in strata)):
            assignments={d:s for dst,src in zip(strata,pieces) for d,s in zip(dst,src)}
            yield tuple(oracle.subject_rows(subjects,groups,conditions,assignments))
    else:
        strata=[[i for i,s in enumerate(subjects) if s==ss] for ss in dict.fromkeys(subjects)]
        for pieces in itertools.product(*(itertools.permutations(v) for v in strata)):
            rows=list(range(len(subjects)))
            for dst,src in zip(strata,pieces):
                for d,s in zip(dst,src): rows[d]=s
            yield tuple(rows)


def audit(args, root):
    exe=Path(args.bin).resolve(strict=True)
    checks=[]
    def passed(name):
        checks.append(name); print("PASS",name,flush=True)
    rng=np.random.default_rng(20261130)
    # Unequal groups, deliberately interleaved condition/subject order, and
    # labels needing escaping. Group-level sizes are 2 and 3.
    original=[(f"person {i}%é", "group A" if i<2 else "group B", c)
              for i in range(5) for c in ("faces/1","houses 2")]
    order=rng.permutation(len(original))
    subjects,groups,conditions=map(list,zip(*(original[i] for i in order)))
    x=rng.normal(size=(len(subjects),24)).astype(np.float32)
    y=rng.normal(size=(len(subjects),2)).astype(np.float32)
    xf=root/"input.nii"; tf=root/"rows.txt"; mask=root/"mask.nii"
    write_matrix(xf,x); write_matrix(mask,np.ones((1,24),dtype=np.int16))
    table(tf,xf,y,subjects,groups,conditions)
    serial=0
    def invoke(mode, extra, good=True, contains=None, binary=exe):
        nonlocal serial
        serial+=1; stem=root/f"run{serial}"
        cmd=["-method","pls","-mode",mode,"-dataTableFile",tf,"-mask",mask,"-prefix",str(stem)+".nii.gz"]
        if mode=="behavior": cmd += ["-behav","y0,y1"]
        proc=run(binary,cmd+extra,good=good,contains=contains)
        meta=json.loads(Path(str(stem)+".json").read_text()) if good else None
        if not good: assert not Path(str(stem)+".json").exists()
        return stem,meta,proc
    for mode in ("behavior","task"):
        path=root/f"{mode}.perm"
        stem,meta,_=invoke(mode,["-permute_exact","-permute_save",path])
        maps=read_indices(path,subjects,groups,conditions)
        expected=set(enumerate_maps(mode,subjects,groups,conditions))
        assert set(map(tuple,maps))==expected and len(maps)==len(expected)
        assert len(maps)==(math.factorial(2)*math.factorial(3) if mode=="behavior" else 2**5)
        info=meta["permutation_mappings"]
        assert info["is_exact"] and info["total_arrangements"]==len(expected)
        assert meta["inference"] is None and info["scope"]=="mappings_only_no_inference"
        fit=oracle.behavior(x,y,subjects,groups,conditions) if mode=="behavior" else oracle.task(x,subjects,groups,conditions)
        assert_allclose(meta["singular_values"],fit["s"],rtol=1e-10,atol=1e-10)
        replay=root/f"{mode}.replay"
        _,again,_=invoke(mode,["-permute_load",path,"-permute_save",replay])
        assert path.read_bytes()==replay.read_bytes()
        assert again["singular_values"]==meta["singular_values"]
        if args.compare_bin:
            other=root/f"{mode}.other"
            invoke(mode,["-permute_load",path,"-permute_save",other],binary=Path(args.compare_bin).resolve(strict=True))
            assert other.read_bytes()==path.read_bytes()
        passed(f"{mode}: complete exact group, interleaved named rows, unchanged fit, verified replay")
    # Independent subjects still use the same subject-profile scheme.
    old=(subjects,groups,conditions,x,y)
    subjects=[f"s{i}" for i in range(4)]; groups=["All"]*4; conditions=["All"]*4
    x=x[:4]; y=y[:4]; write_matrix(xf,x); table(tf,xf,y,subjects)
    path=root/"independent.perm"; invoke("behavior",["-permute_exact","-permute_save",path])
    maps=read_indices(path,subjects,groups,conditions)
    assert set(map(tuple,maps))==set(itertools.permutations(range(4)))
    subjects,groups,conditions,x,y=old
    write_matrix(xf,x); table(tf,xf,y,subjects,groups,conditions)
    passed("independent subjects: all 24 permutations")
    # More than two conditions: full within-subject permutations, not just flips.
    old=(subjects,groups,conditions,x,y)
    subjects=["a","b","b","a","a","b"]; groups=["All"]*6
    conditions=["c2","c1","c3","c1","c3","c2"]
    x=x[:6];y=y[:6];write_matrix(xf,x);table(tf,xf,y,subjects,groups,conditions)
    path=root/"three_conditions.perm";invoke("task",["-permute_exact","-permute_save",path])
    maps=read_indices(path,subjects,groups,conditions)
    assert set(map(tuple,maps))==set(enumerate_maps("task",subjects,groups,conditions)) and len(maps)==36
    subjects,groups,conditions,x,y=old
    write_matrix(xf,x);table(tf,xf,y,subjects,groups,conditions)
    passed("three task conditions: full factorial group")
    # Monte Carlo draws are requested EXCLUDING the mandatory identity.
    path=root/"random.perm"
    _,meta,_=invoke("task",["-permute","19","-permute_seed","42","-permute_save",path])
    maps=read_indices(path,subjects,groups,conditions)
    info=meta["permutation_mappings"]
    assert len(maps)==20 and not info["is_exact"] and info["group_size"]==32
    assert set(map(tuple,maps))<=set(enumerate_maps("task",subjects,groups,conditions))
    for label,binary in [("same",exe)]+([( "cross",Path(args.compare_bin).resolve(strict=True))] if args.compare_bin else []):
        other=root/f"random_{label}.perm"
        invoke("task",["-permute","19","-permute_seed","42","-permute_save",other],binary=binary)
        assert other.read_bytes()==path.read_bytes()
    other=root/"random_different.perm"
    invoke("task",["-permute","19","-permute_seed","43","-permute_save",other])
    assert not np.array_equal(read_indices(other,subjects,groups,conditions),maps)
    replay=root/"random.replay";invoke("task",["-permute_load",path,"-permute_save",replay])
    assert replay.read_bytes()==path.read_bytes()
    passed("Monte Carlo identity/counts, seed reproducibility and replay")
    auto=root/"auto.perm"
    _,meta,_=invoke("behavior",["-permute","11","-permute_save",auto])
    assert meta["permutation_mappings"]["is_exact"] and meta["permutation_mappings"]["total_arrangements"]==12
    passed("small-group automatic exact enumeration")
    # Recomputed mappings must match even when edits leave a valid bijection.
    raw=path.read_text()
    lines=raw.splitlines(keepends=True); maplines=[i for i,v in enumerate(lines) if v.startswith("map ")]
    altered=lines.copy(); i,j=maplines[1:3]
    altered[i]="map 2 "+lines[maplines[0]].split(" ",2)[2]
    if altered[i]==lines[i]: altered[i]="map 2 "+lines[maplines[-1]].split(" ",2)[2]
    variants=[raw[:-5],raw+"trailing\n",raw.replace("afni-perm-v1","afni-perm-v999"),
              raw.replace(" 19 42\n"," 19 43\n",1),raw.replace("sampling monte_carlo","sampling exact"),
              "".join(altered),raw.replace("map 1 1","map 1 999999999999999999999",1),
              raw.replace("person%20","renamed%20",1),raw.replace(" 19 42\n"," 2147483648 42\n",1)]
    for i,content in enumerate(variants):
        bad=root/f"bad{i}.perm";bad.write_text(content)
        invoke("task",["-permute_load",bad],good=False)
    invoke("behavior",["-permute_load",path],good=False,contains="mode differs")
    # Valid subject identities in a different row order are a different design.
    table(tf,xf,y,subjects[::-1],groups[::-1],conditions[::-1])
    invoke("task",["-permute_load",path],good=False,contains="replay differs")
    table(tf,xf,y,subjects,groups,conditions)
    passed("altered mappings, metadata, seeds, versions, overflow and row order rejected")
    # Same design with changed image/behavior values is allowed: no content hash.
    write_matrix(xf,x*2);table(tf,xf,y*3,subjects,groups,conditions)
    invoke("task",["-permute_load",path])
    invoke("behavior",["-permute_load",root/"behavior.perm"])
    write_matrix(xf,x);table(tf,xf,y,subjects,groups,conditions)
    passed("no input-file checksums; same design can use different measurements")
    before=path.read_bytes()
    for opts in (["-permute","1"],["-permute_seed","1"],["-permute_save",root/"unused"],
                 ["-permute","0","-permute_save",root/"unused"],
                 ["-permute","1","-permute_seed","-1","-permute_save",root/"unused"],
                 ["-permute","1","-permute_exact","-permute_save",root/"unused"],
                 ["-permute_load",path,"-permute_seed","1"],
                 ["-permute_load",path,"-permute_save",path]):
        invoke("task",list(opts),good=False)
    assert path.read_bytes()==before
    collision=root/f"run{serial+1}.json"
    invoke("task",["-permute","1","-permute_save",collision],good=False,contains="collides")
    assert not collision.exists()
    # 12! exceeds the exact cap; huge random requests fail before allocation.
    ns=12;sub=[f"u{i}" for i in range(ns)];yy=rng.normal(size=(ns,2)).astype(np.float32)
    write_matrix(xf,rng.normal(size=(ns,24)).astype(np.float32));table(tf,xf,yy,sub)
    invoke("behavior",["-permute_exact","-permute_save",root/"huge"],good=False,contains="exceeds")
    invoke("behavior",["-permute","2147483646","-permute_save",root/"huge"],good=False,contains="256 MiB")
    assert not (root/"huge").exists()
    passed("option conflicts, overwrite protection, exact cap and allocation budget")
    return dict(binary=str(exe),compare_binary=args.compare_bin,checks=checks)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin",required=True);parser.add_argument("--compare-bin");parser.add_argument("--report")
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="afni-pls-m4a-") as folder:
        report=audit(args,Path(folder))
    if args.report: Path(args.report).write_text(json.dumps(report,indent=2)+"\n")
    print(f"Passed {len(report['checks'])} M4a mapping audit groups")
