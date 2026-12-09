"""Synthetic 3dCCA contracts, using an explicit build and the frozen CCA audits."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

AUDIT = Path(__file__).resolve().parents[2] / 'src/pmolfese/tests/pls_audit'
CASES = {'fit':'test_cca.py','inference':'test_cca_inference_cli.py',
         'partial':'test_cca_partial_cli.py','command':'test_cca_command.py',
         'separate':'test_cca_separate_cli.py',
         'cluster':'test_cca_cluster_cli.py','evaluation':'test_cca_evaluation_cli.py'}


def selected_binary(explicit=None):
    """Resolve only the requested CCA executable; explicit invalid paths never fall back."""
    selected = explicit or os.environ.get('AFNI_CCA_BIN') or shutil.which('3dCCA')
    if not selected:
        raise RuntimeError('Set AFNI_CCA_BIN to the rebuilt 3dCCA')
    binary = Path(selected).resolve(strict=True)
    if not binary.is_file() or not os.access(binary,os.X_OK):
        raise RuntimeError('3dCCA is not executable: '+str(binary))
    return binary


def check_case(binary,case,logdir):
    """Run each unchanged numerical audit separately, preserving diagnostics on failure."""
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',
             VECLIB_MAXIMUM_THREADS='1',AFNI_VERSION_CHECK='NO')
    env.pop('PYTHONOPTIMIZE',None)
    version=subprocess.check_output([str(binary),'-ver'],env=env,text=True).strip()
    assert version.startswith('3dCCA '),version
    command=[sys.executable,str(AUDIT/CASES[case]),'--bin',str(binary)]
    proc=subprocess.run(command,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    log=Path(logdir)/(case+'.log');log.write_text(f'{binary}\n{version}\n{command!r}\n{proc.stdout}')
    assert proc.returncode==0,f'{case} failed; {log}\n{proc.stdout}'
    print(proc.stdout)


def test_cca_fit(tmp_path):check_case(selected_binary(),'fit',tmp_path)
def test_cca_inference(tmp_path):check_case(selected_binary(),'inference',tmp_path)
def test_cca_partial(tmp_path):check_case(selected_binary(),'partial',tmp_path)
def test_cca_separate(tmp_path):check_case(selected_binary(),'separate',tmp_path)
def test_cca_command(tmp_path):check_case(selected_binary(),'command',tmp_path)
def test_cca_cluster(tmp_path):check_case(selected_binary(),'cluster',tmp_path)
def test_cca_evaluation(tmp_path):check_case(selected_binary(),'evaluation',tmp_path)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin',type=Path,required=True);parser.add_argument('--case',choices=CASES,required=True)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='cca-main-suite-') as folder:
        check_case(selected_binary(args.bin),args.case,folder)
