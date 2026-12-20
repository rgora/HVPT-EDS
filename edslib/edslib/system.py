# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""The dimer: two fragments of a Psi4 molecule, and the monomers in the dimer-centred basis set (DCBS).

A dimer is given as in Psi4 SAPT: one molecule whose two fragments (monomers) are separated by ``--``, each
with its own charge and multiplicity line.
"""
from dataclasses import dataclass, field
import os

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

    @classmethod
    def from_psi4(cls, molecule):
        """Dimer from a Psi4 molecule with exactly two fragments (``--`` between the monomers)."""
        if isinstance(molecule, str):
            molecule = psi4.core.Molecule.from_string(molecule)
        molecule.update_geometry()
        nfrag = molecule.nfragments()
        if nfrag != 2:
            raise ValueError(f"EDS needs a molecule with two fragments separated by '--'; found {nfrag}")
        b2a = psi4.constants.bohr2angstroms
        geom = molecule.full_geometry().np * b2a
        charges = molecule.get_fragment_charges()
        mults = molecule.get_fragment_multiplicities()
        frags = []
        for i, (start, end) in enumerate(molecule.get_fragments()):
            atoms = []
            for k in range(start, end):
                if molecule.fZ(k) == 0:
                    raise ValueError("ghost atoms are not allowed in the EDS dimer; edslib adds them itself")
                atoms.append((molecule.fsymbol(k).capitalize(), *map(float, geom[k])))
            frags.append(Fragment(atoms, int(charges[i]), int(mults[i])))
        return cls(frags[0], frags[1], name=molecule.name())

    def psi4_string(self):
        lines = []
        for frag in (self.A, self.B):
            if lines:
                lines.append("--")
            lines.append(f"{frag.charge} {frag.multiplicity}")
            lines += [f"{s} {x:.12f} {y:.12f} {z:.12f}" for s, x, y, z in frag.atoms]
        lines += ["units angstrom", "symmetry c1", "no_reorient", "no_com"]
        return "\n".join(lines)

    def molecules(self):
        """Return (dimer, A in DCBS, B in DCBS) psi4 molecules; ghost atoms carry basis functions only."""
        dimer = psi4.geometry(self.psi4_string(), name=self.name)
        dimer.update_geometry()
        monoA = dimer.extract_subsets(1, 2)
        monoB = dimer.extract_subsets(2, 1)
        return dimer, monoA, monoB


def read_geometry(path, activate=True):
    """Read a Psi4 molecule block (monomers separated by ``--``) from a file; returns the psi4 Molecule.

    With activate=True (default) the molecule becomes the active one, as after psi4.geometry()."""
    text = open(path).read()
    name = os.path.splitext(os.path.basename(path))[0]
    if activate:
        return psi4.geometry(text, name=name)
    mol = psi4.core.Molecule.from_string(text, name=name)
    return mol
