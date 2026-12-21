#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-or-later
"""SAPT(DFT)/PBE0 coupled-response dispersion for the benzene stacking scan."""
import argparse
import hashlib
import json
from pathlib import Path
import eds_sapt_scan as scan
import sapt_dft_scan as dft
import stacking_scan as stack


def run(chunk, output, threads=8, memory_gb=8):
    settings=dict(scan.DEFAULT_SETTINGS,basis='aug-cc-pvdz',systems=['benzene_pd'],
                  distances_angstrom=stack.DISTANCES[chunk::3])
    dft.scan.geometry=lambda system,r:stack.geometry(r)
    result=dft.run(settings, output, threads, memory_gb)
    for row in result['rows']:
        row['system']='benzene_pd'
    result['geometry_override']='stacking_scan.py'
    result['geometry_override_sha256']=hashlib.sha256(Path(stack.__file__).read_bytes()).hexdigest()
    result['wrapper_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result['dispersion']='coupled FDDS/CPKS DISP20; uncoupled DISP20,U retained for comparison'
    Path(output).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('chunk',type=int);p.add_argument('output');p.add_argument('--threads',type=int,default=8);p.add_argument('--memory-gb',type=float,default=8)
    a=p.parse_args();run(a.chunk,a.output,a.threads,a.memory_gb)
