# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""Command line: edslib dimer.psi4mol [--basis aug-cc-pvdz] [--scf-type pk|direct|df] [--mp2-type df|conv].

The geometry file is a Psi4 molecule block with the two monomers separated by ``--``, each with its charge
and multiplicity line (as for SAPT in Psi4).
"""
import argparse

import psi4

from .psi4_interface import run
from .system import read_geometry


def main(argv=None):
    p = argparse.ArgumentParser(prog="edslib", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("geometry", help="Psi4 molecule block, monomers separated by --")
    p.add_argument("--basis", default="aug-cc-pvdz")
    p.add_argument("--scf-type", default="df", help="SCF_TYPE: pk, direct or df (default df)")
    p.add_argument("--mp2-type", default="df", choices=["df", "conv"],
                   help="MP2_TYPE for E(DS,20) and the MP2-level terms: df (RI) or conv (exact integrals)")
    p.add_argument("--reference", choices=["rhf", "uhf"],
                   help="default: RHF for two singlets, otherwise UHF")
    p.add_argument("--memory", default="4 GB")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--level", default="mp2", choices=["hf", "mp2", "scs-mp2"])
    p.add_argument("--camm", action="store_true",
                   help="also CAMM multipole electrostatics and penetration energy (monomer basis)")
    p.add_argument("--lmax", type=int, help="CAMM: complete multipole series up to R^-(lmax+1) (default 4, R^-5)")
    p.add_argument("--kmax", type=int, help="CAMM: rank of the atomic moments; alone: all their interactions")
    p.add_argument("--json", help="write components to this JSON file")
    p.add_argument("--output", default="psi4.out", help="Psi4 output file")
    a = p.parse_args(argv)
    psi4.set_memory(a.memory)
    psi4.set_num_threads(a.threads)
    psi4.core.set_output_file(a.output, False)
    options = {"basis": a.basis, "scf_type": a.scf_type, "mp2_type": a.mp2_type}
    if a.reference:
        options["reference"] = a.reference
    psi4.set_options(options)
    r = run(read_geometry(a.geometry), level=a.level, camm=a.camm, lmax=a.lmax, kmax=a.kmax)
    print(r.table())
    if a.json:
        r.to_json(a.json)


if __name__ == "__main__":
    main()
