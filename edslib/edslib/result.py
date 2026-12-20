# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""Result container and printing."""
from dataclasses import dataclass, field
import json

import psi4

HARTREE2KCAL = psi4.constants.hartree2kcalmol

ORDER = ["DE(HL)", "E(EL,10)", "E(EX,HL)", "DE(DEL,HF)", "DE(HF)",
         "E(MP,2)", "E(EL,R,12)", "E(DS,20)", "DE(EX-DEL,2)", "DE(MP2)"]
SPIN_PARTS = ("OS", "SS", "SCS")
MP2_KEYS = ("E(MP,2)", "E(EL,R,12)", "E(DS,20)", "DE(EX-DEL,2)", "DE(MP2)")


@dataclass
class EDSResult:
    components: dict                       # hartree
    reference: str
    basis: str
    scf_type: str
    details: dict = field(default_factory=dict)
    camm: dict = None                      # CAMM electrostatics and penetration (see edslib.camm), hartree

    def table(self):
        lines = [f"EDS components ({self.reference.upper()}, {self.basis}, SCF_TYPE {self.scf_type})",
                 f"{'':14s}{'hartree':>18s}{'kcal/mol':>12s}"]
        for k in ORDER:
            if k in self.components:
                v = self.components[k]
                lines.append(f"{k:14s}{v:18.12f}{v * HARTREE2KCAL:12.4f}")
        if "E(MP,2)OS" in self.components:
            lines.append("")
            lines.append(f"Spin components [kcal/mol]; SCS = {self.details['scs_scales'][0]:.4f} OS"
                         f" + {self.details['scs_scales'][1]:.4f} SS")
            lines.append(f"{'':14s}" + "".join(f"{p:>12s}" for p in SPIN_PARTS))
            for k in MP2_KEYS:
                if k + "OS" in self.components:
                    lines.append(f"{k:14s}" + "".join(f"{self.components[k + p] * HARTREE2KCAL:12.4f}"
                                                      for p in SPIN_PARTS))
            if "DE(MP2)SCS" in self.components:
                v = self.components["DE(MP2)SCS"]
                lines.append(f"{'DE(MP2)SCS':14s}{v * HARTREE2KCAL:36.4f}")
        if self.camm:
            lines += [""] + camm_table(self.camm, self.components)
        return "\n".join(lines)

    def to_json(self, path=None):
        data = {"reference": self.reference, "basis": self.basis, "scf_type": self.scf_type,
                "components_hartree": self.components, "details": self.details,
                "camm_hartree": self.camm}
        text = json.dumps(data, indent=2)
        if path:
            with open(path, "w") as f:
                f.write(text)
        return text


def camm_table(m, components=None):
    """Lines of the CAMM table (kcal/mol): cumulative E_el,MTP by R^-n, exact electrostatics, penetration."""
    k = HARTREE2KCAL
    levels = [lv for lv in ("hf", "mp2", "scs-mp2") if lv in m]
    nL = len(m[levels[0]]["E_cum"])
    b0 = m[levels[0]]
    trunc = (f"terms up to R^-{b0['lmax'] + 1}, atomic moments up to rank {b0['kmax']}" if "kmax" in b0 else "")
    out = [f"CAMM multipole electrostatics, monomer basis (MCBS) [kcal/mol]; {trunc}",
           f"{'':16s}" + "".join(f"{'R^-' + str(L + 1):>9s}" for L in range(nL)) + f"{'exact':>10s}{'penetr.':>10s}"]
    for lv in levels:
        b = m[lv]
        out.append(f"{'E_el,MTP (' + LEVEL_LABEL[lv] + ')':16s}" + "".join(f"{x * k:9.3f}" for x in b["E_cum"])
                   + f"{b['exact'] * k:10.3f}{b['penetration'] * k:10.3f}")
    if components and "E(EL,10)" in components:
        out.append(f"E(EL,10) in the dimer basis: {components['E(EL,10)'] * k:.3f} kcal/mol "
                   f"(exact HF electrostatics in MCBS: {m['hf']['exact'] * k:.3f})" if "hf" in m else "")
    return out


LEVEL_LABEL = {"hf": "HF", "mp2": "MP2", "scs-mp2": "SCS-MP2"}
