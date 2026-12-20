# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""Building the dimer and the monomers in the dimer-centred basis set (DCBS)."""
from dataclasses import dataclass, field

import psi4


@dataclass
class Fragment:
    atoms: list            # [(symbol, x, y, z)], coordinates in Angstrom
    charge: int = 0
    multiplicity: int = 1


@dataclass
class Dimer:
    A: Fragment
    B: Fragment
    name: str = "dimer"
    extra: dict = field(default_factory=dict)

    def psi4_string(self):
        lines = []
        for frag in (self.A, self.B):
            if lines:
                lines.append("--")
            lines.append(f"{frag.charge} {frag.multiplicity}")
            lines += [f"{s} {x:.10f} {y:.10f} {z:.10f}" for s, x, y, z in frag.atoms]
        lines += ["units angstrom", "symmetry c1", "no_reorient", "no_com"]
        return "\n".join(lines)

    def molecules(self):
        """Return (dimer, A in DCBS, B in DCBS) psi4 molecules; ghost atoms carry basis functions only."""
        dimer = psi4.geometry(self.psi4_string(), name=self.name)
        dimer.update_geometry()
        monoA = dimer.extract_subsets(1, 2)
        monoB = dimer.extract_subsets(2, 1)
        return dimer, monoA, monoB


def read_xyz(path, charges=(0, 0), multiplicities=(1, 1)):
    """Read an xyz file whose comment line contains ``nA=<number of atoms of A>``.

    Optional ``chA= chB= mA= mB=`` on the comment line override charges and multiplicities.
    """
    lines = open(path).read().splitlines()
    natom = int(lines[0].split()[0])
    keys = dict(tok.split("=", 1) for tok in lines[1].split() if "=" in tok)
    nA = int(keys["nA"])
    atoms = []
    for line in lines[2:2 + natom]:
        s, x, y, z = line.split()[:4]
        atoms.append((s, float(x), float(y), float(z)))
    chA, chB = int(keys.get("chA", charges[0])), int(keys.get("chB", charges[1]))
    mA, mB = int(keys.get("mA", multiplicities[0])), int(keys.get("mB", multiplicities[1]))
    return Dimer(Fragment(atoms[:nA], chA, mA), Fragment(atoms[nA:], chB, mB), name=keys.get("name", "dimer"))
