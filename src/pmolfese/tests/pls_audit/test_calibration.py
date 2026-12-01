#!/usr/bin/env python3
"""Check exact binomial bounds and the production calibration adapter/oracle."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from calibrate import bound, synthetic


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin',required=True)
    args=parser.parse_args()
    # Closed forms at all-success/all-failure boundaries are independent of
    # the log-PMF/bisection implementation. Interior n=2,k=1 is also analytic.
    for n in (1,2,20,2000):
        assert bound(n,0,.025,True)==0
        assert bound(n,n,.025,False)==1
        np.testing.assert_allclose(bound(n,0,.025,False),1-.025**(1/n),atol=1e-12)
        np.testing.assert_allclose(bound(n,n,.025,True),.025**(1/n),atol=1e-12)
    np.testing.assert_allclose(bound(2,1,.025,True),1-np.sqrt(.975),atol=1e-12)
    np.testing.assert_allclose(bound(2,1,.025,False),np.sqrt(.975),atol=1e-12)
    protocol=json.loads(Path(__file__).with_name('manifest.json').read_text())['m4d_protocol']
    first=synthetic(protocol,protocol['scenarios'][0],0,0,False)
    again=synthetic(protocol,protocol['scenarios'][0],0,0,False)
    for a,b in zip(first,again): np.testing.assert_array_equal(a,b)
    with tempfile.TemporaryDirectory(prefix='pls-calibration-test-') as folder:
        subprocess.run([sys.executable,str(Path(__file__).with_name('calibrate.py')),
                        '--bin',args.bin,'--out',folder,'--smoke','--workers','2'],check=True)
        report=json.loads((Path(folder)/'report.json').read_text())
        assert report['failures']==0 and report['config']['smoke']
        assert len(report['summaries'])==14
    print('PASS exact binomial bounds, reproducible data, 12 null scenarios and two alternatives')


if __name__=='__main__':
    main()
