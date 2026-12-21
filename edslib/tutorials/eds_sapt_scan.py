#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-or-later
"""Reproducible rigid distance scans with edslib 1.1 and Psi4 SAPT0.

Usage: python eds_sapt_scan.py settings.json results.json
The notebook embeds this complete worker so it also runs as a standalone file.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time

import numpy as np

DEFAULT_SETTINGS = {
    "basis": "jun-cc-pvdz",
    "scf_type": "df",
    "mp2_type": "df",
    "mp2_os_scale": 1.2,
    "mp2_ss_scale": 1 / 3,
    "df_basis_scf": "aug-cc-pvdz-jkfit",
    "df_basis_mp2": "aug-cc-pvdz-ri",
    "df_basis_sapt": "aug-cc-pvdz-ri",
    "df_basis_elst": "aug-cc-pvdz-jkfit",
    "freeze_core": False,
    "e_convergence": 1e-10,
    "d_convergence": 1e-10,
    "maxiter": 200,
    "geometry_model": "rigid-hydrogen-bond-v1",
    "systems": ["water_dimer", "ho2_water"],
    "distances_angstrom": [2.4, 2.6, 2.8, 3.0, 3.2, 3.5, 4.0, 4.8, 6.0],
}
LABELS = {"water_dimer": "Water dimer", "ho2_water": "Hydroperoxyl–water"}


def geometry(system, distance):
    """Two neutral fragments; R is donor-O to water-O distance, in angstrom.

    Water: the edslib water-dimer validation geometry, translated rigidly.
    HO2: a deliberately idealised, single-hydrogen-bonded approach. The OH
    donor axis points at water O; this is not the measured cyclic structure.
    """
    if system == "water_dimer":
        a = np.array([[.1316968225, -.0350975100, -.0001441987],
                      [1.0872348658, .1020705618, -.0000402920],
                      [-.2399098472, .8479059355, .0000086295]])
        b = np.array([[3.0160306958, .1235572426, .0001033225],
                      [3.3642874604, -.3485690120, .7598724371],
                      [3.3643840407, -.3482833035, -.7597998988]])
        direction = b[0] - a[0]
        direction /= np.linalg.norm(direction)
        b += a[0] + distance * direction - b[0]
        symbols, multiplicity = ["O", "H", "H"], 1
    elif system == "ho2_water":
        direction = np.array([np.cos(np.deg2rad(76.0)), np.sin(np.deg2rad(76.0)), 0.0])
        transverse = np.array([0.0, 0.0, 1.0])
        a = np.array([[0.0, 0.0, 0.0], [-1.330, 0.0, 0.0], .970 * direction])
        water_o = distance * direction
        half_angle = np.deg2rad(52.25)
        b = np.array([water_o,
                      water_o + .9572 * (np.cos(half_angle) * direction + np.sin(half_angle) * transverse),
                      water_o + .9572 * (np.cos(half_angle) * direction - np.sin(half_angle) * transverse)])
        symbols, multiplicity = ["O", "O", "H"], 2
    else:
        raise ValueError(f"Unknown system: {system}")
    lines = [f"0 {multiplicity}"]
    lines += [f"{s} {x:.12f} {y:.12f} {z:.12f}" for s, (x, y, z) in zip(symbols, a)]
    lines += ["--", "0 1"]
    lines += [f"{s} {x:.12f} {y:.12f} {z:.12f}" for s, (x, y, z) in zip(["O", "H", "H"], b)]
    return "\n".join(lines + ["units angstrom", "symmetry c1", "no_com", "no_reorient"])


def point(system, distance, settings, log_directory):
    import edslib  # registers the eds-* methods in Psi4
    import psi4

    started = time.monotonic()
    reference = "rhf" if system == "water_dimer" else "uhf"
    text = geometry(system, distance)
    options = {k: v for k, v in settings.items()
               if k not in {"systems", "distances_angstrom", "geometry_model"}}
    options["reference"] = reference

    def reset():
        psi4.core.clean()
        psi4.core.clean_options()
        psi4.core.clean_variables()
        psi4.set_options(options)

    log = log_directory / f"{system}-R{distance:.3f}.out"
    psi4.core.set_output_file(str(log), False)
    reset()
    energy, wfn = psi4.energy("eds-mp2", molecule=psi4.geometry(text), return_wfn=True)
    eds = {k: float(v) for k, v in psi4.core.variables().items() if k.startswith("EDS ")}
    # <S^2> of the HF determinant (not a correlated MP2 spin expectation).
    ca = wfn.Ca_subset("AO", "OCC").np
    cb = wfn.Cb_subset("AO", "OCC").np
    overlap = ca.T @ wfn.S().np @ cb
    ms = (wfn.nalpha() - wfn.nbeta()) / 2
    spin = {"nalpha": wfn.nalpha(), "nbeta": wfn.nbeta(),
            "s2": float(ms * (ms + 1) + wfn.nbeta() - np.vdot(overlap, overlap).real),
            "ideal_s2": 0.0 if reference == "rhf" else 0.75}
    del wfn, ca, cb, overlap
    reset()
    sapt_energy = psi4.energy("sapt0", molecule=psi4.geometry(text))
    sapt = {k: float(v) for k, v in psi4.core.variables().items() if k.startswith("SAPT ")}
    # Neither a grouped SAPT dispersion term nor exchange-dispersion is DISP20.
    checks = {
        "elst10_eds_minus_sapt": eds["EDS ELST10 ENERGY"] - sapt["SAPT ELST10,R ENERGY"],
        "disp20_eds_minus_sapt": eds["EDS DISP20 ENERGY"] - sapt["SAPT DISP20 ENERGY"],
        "eds_hf_closure": eds["EDS HF TOTAL ENERGY"] - sum(eds[k] for k in
            ("EDS ELST10 ENERGY", "EDS EXCH HL ENERGY", "EDS DEL HF ENERGY")),
        "eds_mp2_correlation_closure": eds["EDS MP2 CORRELATION ENERGY"] - sum(eds[k] for k in
            ("EDS ELST12 RESP ENERGY", "EDS DISP20 ENERGY", "EDS EXCH-DEL2 ENERGY")),
        "eds_mp2_total_closure": energy - eds["EDS HF TOTAL ENERGY"] - eds["EDS MP2 CORRELATION ENERGY"],
        "eds_scs_total_closure": eds["EDS SCS-MP2 TOTAL ENERGY"] - eds["EDS HF TOTAL ENERGY"]
            - settings["mp2_os_scale"] * eds["EDS MP2 CORRELATION OS ENERGY"]
            - settings["mp2_ss_scale"] * eds["EDS MP2 CORRELATION SS ENERGY"],
        "sapt_total_closure": sapt_energy - sum(sapt[k] for k in
            ("SAPT ELST ENERGY", "SAPT EXCH ENERGY", "SAPT IND ENERGY", "SAPT DISP ENERGY")),
    }
    if max(abs(x) for x in checks.values()) > 1e-8:
        raise AssertionError(f"Numerical comparison failed for {system} R={distance}: {checks}")
    result = {"system": system, "R_angstrom": float(distance), "reference": reference,
              "geometry": text, "eds": eds, "sapt": sapt, "spin_reference": spin,
              "checks_hartree": checks, "seconds": time.monotonic() - started}
    psi4.core.clean()
    return result


def run(settings, output, threads=4, memory_gb=4):
    import edslib
    import psi4

    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    logs = output.parent / (output.stem + "-logs")
    logs.mkdir(exist_ok=True)
    psi4.set_memory(int(memory_gb * 1_000_000_000))
    psi4.set_num_threads(threads)
    engine_hash = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result = {"schema": 1, "settings": settings, "engine_sha256": engine_hash,
              "provenance": {"psi4": psi4.__version__, "edslib": edslib.__version__,
                             "numpy": np.__version__, "created_utc": datetime.now(timezone.utc).isoformat(),
                             "threads": threads, "memory_bytes": int(memory_gb * 1_000_000_000)}, "rows": []}
    if output.exists():
        previous = json.loads(output.read_text())
        if previous["settings"] == settings and previous["engine_sha256"] == engine_hash:
            result = previous
    done = {(r["system"], r["R_angstrom"]) for r in result["rows"]}
    for system in settings["systems"]:
        for distance in settings["distances_angstrom"]:
            if (system, distance) in done:
                continue
            row = point(system, distance, settings, logs)
            result["rows"].append(row)
            temporary = output.with_suffix(".tmp")
            temporary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
            temporary.replace(output)
            print(f"{system:12s} R={distance:.2f} Å  "
                  f"EDS-MP2={row['eds']['EDS MP2 TOTAL ENERGY']:.10f} Eh  "
                  f"SAPT0={row['sapt']['SAPT TOTAL ENERGY']:.10f} Eh  {row['seconds']:.1f} s", flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("settings", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=4)
    args = parser.parse_args()
    run(json.loads(args.settings.read_text()), args.output, args.threads, args.memory_gb)

