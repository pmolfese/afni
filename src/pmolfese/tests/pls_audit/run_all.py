#!/usr/bin/env python3
"""Run M0 analytic fixtures and optional M1 C-versus-NumPy SVD checks.

Examples:
  python3 run_all.py
  python3 run_all.py --svd-bin /absolute/path/to/thd_linalg_unit --report /tmp/pls.json

No 3dPLS executable or downloaded data is required. Generated reports stay at
the caller-selected path. A failed assertion exits nonzero.
"""
import argparse
import json
from pathlib import Path
import platform
import subprocess
import sys
import unittest

import numpy as np
from numpy.testing import assert_allclose
import oracle
import test_oracle


def numerical_fixtures():
    """Deterministic shape/rank/scale fixtures independent of production code."""
    rng = np.random.default_rng(20261130)
    for n, p in [(1, 1), (1, 7), (7, 1), (2, 5), (5, 2), (8, 8), (7, 20), (20, 7)]:
        base = rng.normal(size=(n, p))
        for kind, x in [("full", base), ("zero", np.zeros((n, p))),
                        ("rank1", np.outer(rng.normal(size=n), rng.normal(size=p))),
                        ("small", base*1e-150), ("large", base*1e150)]:
            yield f"{n}x{p}-{kind}", x
    yield "tied", np.diag([3., 3., 1., 0.])
    yield "near-tied", np.diag([3., 3.-1e-12, 1., 0.])
    yield "ill-conditioned", np.diag([1., 1e-8, 1e-12, 0.])


def check_binary(binary):
    """Compare independently computed invariants, including truncated subspaces."""
    subprocess.run([str(binary)], check=True)
    records = []
    for name, x in numerical_fixtures():
        n, p = x.shape
        text = f"{n} {p} {oracle.RANK_TOL:.17g} 1\n"
        text += " ".join(format(z, ".17g") for z in x.ravel()) + "\n"
        completed = subprocess.run([str(binary), "--dump"], input=text, text=True,
                                   capture_output=True, check=True)
        data = np.fromstring(completed.stdout, sep=" ")
        r = min(n, p)
        assert len(data) == 5 + r + n*r + p*r, name
        assert tuple(data[:3]) == (n, p, r), name
        rank, cutoff = int(data[3]), data[4]
        s = data[5:5+r]
        u = data[5+r:5+r+n*r].reshape(n, r)
        v = data[5+r+n*r:].reshape(p, r)
        expected = oracle.decompose(x)
        scale = np.max(np.abs(x)) or 1.
        assert_allclose(s/scale, expected["s"]/scale, rtol=1e-10, atol=1e-10, err_msg=name)
        assert_allclose((u*(s/scale)) @ v.T, x/scale, rtol=1e-10, atol=1e-10, err_msg=name)
        assert_allclose(u.T @ u, np.eye(r), rtol=1e-10, atol=1e-10, err_msg=name)
        assert_allclose(v.T @ v, np.eye(r), rtol=1e-10, atol=1e-10, err_msg=name)
        assert rank == expected["rank"], name
        assert cutoff == oracle.RANK_TOL*s[0], name
        assert np.all(s[:-1] >= s[1:]), name
        assert np.all(v[np.argmax(np.abs(v), axis=0), np.arange(r)] >= 0), name
        if rank:
            assert_allclose(v[:, :rank] @ v[:, :rank].T,
                            expected["v"][:, :rank] @ expected["v"][:, :rank].T,
                            rtol=1e-9, atol=1e-9, err_msg=name)
        records.append(dict(name=name, n=n, p=p, rank=rank))
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--svd-bin", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    manifest = json.loads(Path(__file__).with_name("manifest.json").read_text())
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_oracle)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    if not result.wasSuccessful():
        return 1
    binary = args.svd_bin.resolve(strict=True) if args.svd_bin else None
    report = dict(schema_version=1, python=sys.version, python_executable=sys.executable,
                  numpy=np.__version__, numpy_path=np.__file__, platform=platform.platform(),
                  oracle_path=oracle.__file__, reference_numpy=manifest["reference_numpy"],
                  matches_pinned_numpy=np.__version__ == manifest["reference_numpy"],
                  analytic_tests=result.testsRun, svd_binary=str(binary) if binary else None,
                  svd_cases=check_binary(binary) if binary else [],
                  excluded_claims=["3dPLS CLI", "permutation calibration", "bootstrap inference"])
    if args.report:
        args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(f"PASS {result.testsRun} analytic tests; {len(report['svd_cases'])} C SVD comparisons")
    if not report["matches_pinned_numpy"]:
        print("NOTE: NumPy differs from the reference pin; report records the actual version")
    return 0


if __name__ == "__main__":
    sys.exit(main())
