"""Main-suite synthetic PLS contracts, sharing the existing numerical audits.

Pytest uses AFNI_PLS_BIN when set, otherwise 3dPLS on PATH. An explicit missing
binary is an error, never a fallback to an installed version. CTest/direct
execution supplies --bin and --case. NumPy and SciPy are test dependencies;
no downloaded input data, display, reference-output update or Monte Carlo
coverage run is needed by these cases.
The regression case also needs the matching 3dMVPA beside 3dPLS, unless
AFNI_MVPA_BIN explicitly selects another executable.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


AUDIT = Path(__file__).resolve().parents[2] / "src/pmolfese/tests/pls_audit"
CASES = {
    "behavior": ("test_cli.py", []),
    "task": ("test_task_cli.py", []),
    "permutation": ("test_permutation_cli.py", []),
    "null": ("test_null_cli.py", []),
    "bootstrap-percentile": ("test_bootstrap_cli.py", ["--interval", "percentile"]),
    "bootstrap-cone": ("test_bootstrap_cli.py", ["--interval", "cone"]),
    "nested": ("test_nested_cli.py", []),
    "evaluation": ("test_evaluation_cli.py", []),
    "release-schema": ("test_release_contract.py", []),
    "regression": ("test_plsr.py", []),
}


def selected_binary(explicit=None):
    """Resolve the requested build; report missing/non-executable paths as errors."""
    selected = explicit if explicit is not None else os.environ.get("AFNI_PLS_BIN")
    if selected is None:
        selected = shutil.which("3dPLS")
    if not selected:
        raise RuntimeError("Set AFNI_PLS_BIN to the rebuilt 3dPLS or put it on PATH")
    binary = Path(selected).resolve(strict=True)
    if not binary.is_file() or not os.access(str(binary), os.X_OK):
        raise RuntimeError("3dPLS is not executable: " + str(binary))
    return binary


def check_case(binary, case, logdir):
    """Run one unchanged audit in its own interpreter, preserving failures/logs.

    Subprocess isolation keeps audit helper names and mutable research-protocol
    settings out of pytest's shared import namespace. Each audit already uses
    temporary synthetic datasets and independent numerical/metadata assertions.
    """
    script, options = CASES[case]
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        AFNI_VERSION_CHECK="NO",
    )
    # Never allow an inherited optimized interpreter setting to remove the
    # assertion-based numerical checks in the standalone audit scripts.
    env.pop("PYTHONOPTIMIZE", None)
    version = subprocess.check_output(
        [str(binary), "-ver"], env=env, universal_newlines=True
    ).strip()
    command = [sys.executable, str(AUDIT / script), "--bin", str(binary)] + options
    if case == "regression":
        # Match the same build by default; an override is explicit and checked.
        mvpa = Path(os.environ.get("AFNI_MVPA_BIN", str(binary.with_name("3dMVPA"))))
        command += ["--mvpa", str(mvpa.resolve(strict=True))]
    result = subprocess.run(
        command,
        env=env,
        universal_newlines=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    log = Path(logdir) / (case + ".log")
    log.write_text(
        "binary: {}\nversion: {}\npython: {}\ncommand: {!r}\n{}".format(
            binary, version, sys.executable, command, result.stdout
        )
    )
    if result.returncode:
        raise AssertionError(
            "{} audit failed (exit {}); {}\n{}".format(
                case, result.returncode, log, result.stdout
            )
        )
    print("PASS {}: {} ({})\n{}".format(case, binary, version, result.stdout))


def test_pls_behavior(tmp_path):
    check_case(selected_binary(), "behavior", tmp_path)


def test_pls_task_contrasts(tmp_path):
    check_case(selected_binary(), "task", tmp_path)


def test_pls_permutation_replay(tmp_path):
    check_case(selected_binary(), "permutation", tmp_path)


def test_pls_null_statistics(tmp_path):
    check_case(selected_binary(), "null", tmp_path)


def test_pls_bootstrap_percentile(tmp_path):
    check_case(selected_binary(), "bootstrap-percentile", tmp_path)


def test_pls_bootstrap_cone(tmp_path):
    check_case(selected_binary(), "bootstrap-cone", tmp_path)


def test_pls_nested_bootstrap(tmp_path):
    check_case(selected_binary(), "nested", tmp_path)


def test_pls_grouped_evaluation(tmp_path):
    check_case(selected_binary(), "evaluation", tmp_path)


def test_pls_release_schema(tmp_path):
    check_case(selected_binary(), "release-schema", tmp_path)


def test_pls_regression(tmp_path):
    check_case(selected_binary(), "regression", tmp_path)





if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin", required=True, type=Path)
    parser.add_argument("--case", required=True, choices=CASES)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="pls-main-suite-") as directory:
        check_case(selected_binary(args.bin), args.case, directory)
