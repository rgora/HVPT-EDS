#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-or-later
"""Parallel-displaced benzene scan from S22 complex 11 (Psi4 S22 database)."""
import argparse
import hashlib
import json
from pathlib import Path
import time
import numpy as np
import eds_sapt_scan as scan

BENZENE_GEOMETRY = '0 1\nC    -1.0478252   -1.4216736    0.0000000\nC    -1.4545034   -0.8554459    1.2062048\nC    -1.4545034   -0.8554459   -1.2062048\nC    -2.2667970    0.2771610    1.2069539\nC    -2.6714781    0.8450211    0.0000000\nC    -2.2667970    0.2771610   -1.2069539\nH    -1.1338534   -1.2920593   -2.1423150\nH    -2.5824943    0.7163066   -2.1437977\nH    -3.3030422    1.7232700    0.0000000\nH    -2.5824943    0.7163066    2.1437977\nH    -1.1338534   -1.2920593    2.1423150\nH    -0.4060253   -2.2919049    0.0000000\n--\n0 1\nC     1.0478252    1.4216736    0.0000000\nC     1.4545034    0.8554459   -1.2062048\nC     1.4545034    0.8554459    1.2062048\nC     2.2667970   -0.2771610   -1.2069539\nC     2.6714781   -0.8450211    0.0000000\nC     2.2667970   -0.2771610    1.2069539\nH     0.4060253    2.2919049    0.0000000\nH     1.1338534    1.2920593    2.1423150\nH     2.5824943   -0.7163066    2.1437977\nH     3.3030422   -1.7232700    0.0000000\nH     2.5824943   -0.7163066   -2.1437977\nH     1.1338534    1.2920593   -2.1423150\nunits angstrom'

def geometry(distance):
    groups=[]
    for fragment in BENZENE_GEOMETRY.split('--'):
        atoms=[l.split() for l in fragment.splitlines() if len(l.split())==4 and l.split()[0] in ('C','H')]
        groups.append(( [a[0] for a in atoms], np.array([[float(x) for x in a[1:]] for a in atoms]) ))
    a,b=groups[0][1][:6],groups[1][1][:6]
    _,_,vt=np.linalg.svd(a-a.mean(0));normal=vt[-1]
    normal*=np.sign((b.mean(0)-a.mean(0))@normal)
    reference_distance=float((b.mean(0)-a.mean(0))@normal)
    groups[1][1][:]+=(distance-reference_distance)*normal
    lines=[]
    for i,(symbols,xyz) in enumerate(groups):
        if i:lines.append('--')
        lines.append('0 1')
        lines.extend(f'{s} {x:.12f} {y:.12f} {z:.12f}' for s,(x,y,z) in zip(symbols,xyz))
    return '\n'.join(lines+['units angstrom','symmetry c1','no_com','no_reorient'])

REFERENCE_DISTANCE=3.360813117083959
DISTANCES=[2.8,3.0,3.2,REFERENCE_DISTANCE,3.6,3.8,4.2,4.8,6.0]


def run(index, output, threads=8, memory_gb=8):
    import psi4,edslib
    psi4.set_num_threads(threads);psi4.set_memory(int(memory_gb*1e9))
    settings=dict(scan.DEFAULT_SETTINGS,basis='aug-cc-pvdz',systems=['benzene_pd'],distances_angstrom=DISTANCES)
    # Reuse the validated RHF/EDS/SAPT evaluator, with this explicit geometry.
    scan.geometry=lambda system,r:geometry(r)
    logs=Path(output).parent/'stacking-logs';logs.mkdir(exist_ok=True)
    row=scan.point('water_dimer',DISTANCES[index],settings,logs)
    row['system']='benzene_pd'
    result={'settings':settings,'rows':[row],'benchmark':{'dataset':'S22B','complex':11,
      'reference_kcal_mol':-2.654,'R_angstrom':REFERENCE_DISTANCE,
      'source':'https://github.com/psi4/psi4/blob/master/psi4/share/psi4/databases/S22.py',
      'citation':'Marshall et al., J. Chem. Phys. 135, 194102 (2011)'},
      'provenance':{'psi4':psi4.__version__,'edslib':edslib.__version__,'threads':threads,'memory_gb':memory_gb},
      'engine_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    Path(output).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:row['eds'][k]*627.5094740631 for k in ('EDS MP2 TOTAL ENERGY','EDS SCS-MP2 TOTAL ENERGY')}),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('index',type=int);p.add_argument('output');p.add_argument('--threads',type=int,default=8);p.add_argument('--memory-gb',type=float,default=8)
    a=p.parse_args();run(a.index,a.output,a.threads,a.memory_gb)
