#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-or-later
"""Water-only SAPT(DFT)/PBE0 scan, with monomer Delta-SCF GRAC shifts."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time

import numpy as np
import eds_sapt_scan as scan


def run(settings, output, threads=4, memory_gb=4):
    import psi4
    output = Path(output)
    logs = output.parent / (output.stem + '-logs')
    logs.mkdir(parents=True, exist_ok=True)
    psi4.set_memory(int(memory_gb * 1e9))
    psi4.set_num_threads(threads)
    options = {k: settings[k] for k in ('basis', 'scf_type', 'df_basis_scf',
               'df_basis_sapt', 'df_basis_elst', 'freeze_core', 'e_convergence',
               'd_convergence', 'maxiter')}
    options.update(dft_radial_points=99, dft_spherical_points=590)

    def reset(reference='rhf'):
        psi4.core.clean()
        psi4.core.clean_options()
        psi4.core.clean_variables()
        psi4.set_options(dict(options, reference=reference))

    psi4.core.set_output_file(str(logs / 'monomer-grac.out'), False)
    monomers = []
    for fragment in (1, 2):
        reset()
        mol = psi4.geometry(scan.geometry('water_dimer', 3.0)).extract_subsets(fragment)
        energy, wfn = psi4.energy('pbe0', molecule=mol, return_wfn=True)
        homo = float(wfn.epsilon_a().np[wfn.nalpha()-1])
        neutral_electrons = wfn.nalpha()+wfn.nbeta()
        del wfn
        reset('uhf')
        # Construct a new fragment explicitly: changing only the total charge
        # of an extracted fragment can be reset by Psi4's fragment metadata.
        fragment_text = scan.geometry('water_dimer', 3.0).split('--')[fragment-1]
        atom_lines = [line for line in fragment_text.splitlines()
                      if len(line.split()) == 4]
        mol = psi4.geometry('1 2\n'+'\n'.join(atom_lines)+
                            '\nunits angstrom\nsymmetry c1\nno_com\nno_reorient')
        cation, cation_wfn = psi4.energy('pbe0', molecule=mol, return_wfn=True)
        assert cation_wfn.nalpha()+cation_wfn.nbeta() == neutral_electrons-1
        del cation_wfn
        ip = float(cation-energy)
        shift = ip+homo
        assert np.isfinite(shift) and 0 < shift < 1 and 0 < ip < 2
        monomers.append({'fragment': fragment, 'neutral_energy': float(energy),
                         'cation_energy': float(cation), 'homo': homo,
                         'vertical_ip_delta_scf': ip, 'grac_shift': shift})
    result = {'schema': 1, 'base_settings': settings, 'functional': 'PBE0',
              'grid': {'radial_points': 99, 'spherical_points': 590},
              'grac_definition': 'PBE0 vertical Delta-SCF IP + neutral PBE0 HOMO; isolated MCBS monomers',
              'monomers': monomers, 'engine_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'geometry_engine_sha256': hashlib.sha256(Path(scan.__file__).read_bytes()).hexdigest(),
              'provenance': {'psi4': psi4.__version__, 'numpy': np.__version__,
                 'created_utc': datetime.now(timezone.utc).isoformat(), 'threads': threads,
                 'memory_bytes': int(memory_gb*1e9)}, 'rows': []}
    distances = settings['distances_angstrom']
    order = ([3.0] if 3.0 in distances else []) + [r for r in distances if r != 3.0]
    for distance in order:
        started = time.monotonic()
        reset()
        psi4.core.set_output_file(str(logs / f'water-R{distance:.3f}.out'), False)
        psi4.set_options({'sapt_dft_functional': 'pbe0', 'sapt_dft_do_dhf': True,
                          'sapt_dft_grac_shift_a': monomers[0]['grac_shift'],
                          'sapt_dft_grac_shift_b': monomers[1]['grac_shift']})
        text = scan.geometry('water_dimer', distance)
        energy = psi4.energy('sapt(dft)', molecule=psi4.geometry(text))
        variables = {}
        for key, value in psi4.core.variables().items():
            try:
                variables[key] = float(value)
            except (TypeError, ValueError):
                pass
        result['rows'].append({'system': 'water_dimer', 'R_angstrom': float(distance),
             'geometry': text, 'total_energy': float(energy), 'variables': variables,
             'seconds': time.monotonic()-started})
        temporary = output.with_suffix('.tmp')
        temporary.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
        temporary.replace(output)
        print(f'SAPT(DFT) R={distance:.2f} E={energy:.12f} Eh', flush=True)
    psi4.core.clean()
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('settings', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--memory-gb', type=float, default=4)
    args = parser.parse_args()
    run(json.loads(args.settings.read_text()), args.output, args.threads, args.memory_gb)
