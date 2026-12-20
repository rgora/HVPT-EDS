# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""Command line: edslib dimer.xyz [--basis aug-cc-pvdz] [--reference auto|rhf|uhf] [--scf-type pk|direct|df]."""
import argparse

import psi4

from . import read_xyz, run_eds


def main(argv=None):
    p = argparse.ArgumentParser(prog="edslib", description=__doc__)
    p.add_argument("xyz", help="xyz file; comment line must contain nA=<atoms in A> (optional chA chB mA mB)")
    p.add_argument("--basis", default="aug-cc-pvdz")
    p.add_argument("--reference", default="auto", choices=["auto", "rhf", "uhf"])
    p.add_argument("--scf-type", default="pk")
    p.add_argument("--memory", default="4 GB")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--level", default="mp2", choices=["hf", "mp2"])
    p.add_argument("--camm", action="store_true",
                   help="also CAMM multipole electrostatics and penetration energy (monomer basis)")
    p.add_argument("--json", help="write components to this JSON file")
    p.add_argument("--output", default="psi4.out", help="Psi4 output file")
    a = p.parse_args(argv)
    psi4.set_memory(a.memory)
    psi4.set_num_threads(a.threads)
    psi4.core.set_output_file(a.output, False)
    r = run_eds(read_xyz(a.xyz), basis=a.basis, reference=a.reference, scf_type=a.scf_type,
                level=a.level, camm=a.camm)
    print(r.table())
    if a.json:
        r.to_json(a.json)


if __name__ == "__main__":
    main()
