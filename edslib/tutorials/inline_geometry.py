# SPDX-License-Identifier: LGPL-3.0-or-later
"""Translate the inline reference fragments for a live notebook scan.

The notebook supplies INLINE_GEOMETRIES. Monomer shapes and lateral offset are fixed.
"""
import numpy as np


def geometry(system, distance):
    groups=[]
    for fragment in INLINE_GEOMETRIES[system].split('--'):
        lines=fragment.strip().splitlines()
        charge,multiplicity=map(int,lines[0].split())
        atoms=[l.split() for l in lines[1:] if len(l.split())==4]
        symbols=[a[0] for a in atoms]
        xyz=np.array([[float(x) for x in a[1:]] for a in atoms])
        groups.append((charge,multiplicity,symbols,xyz))
    a,b=groups[0][3],groups[1][3]
    if system=='benzene_pd':
        ca=a[[s=='C' for s in groups[0][2]]];cb=b[[s=='C' for s in groups[1][2]]]
        _,_,vt=np.linalg.svd(ca-ca.mean(0));direction=vt[-1]
        direction*=np.sign((cb.mean(0)-ca.mean(0))@direction)
        reference_distance=float((cb.mean(0)-ca.mean(0))@direction)
    else:
        direction=b[0]-a[0];reference_distance=float(np.linalg.norm(direction));direction/=reference_distance
    b+=(distance-reference_distance)*direction
    lines=[]
    for i,(charge,multiplicity,symbols,xyz) in enumerate(groups):
        if i:lines.append('--')
        lines.append(f'{charge} {multiplicity}')
        lines.extend(f'{s} {x:.12f} {y:.12f} {z:.12f}' for s,(x,y,z) in zip(symbols,xyz))
    return '\n'.join(lines+['units angstrom','symmetry c1','no_com','no_reorient'])
