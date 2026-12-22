# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""@package edslib
Hybrid variational-perturbational interaction energy decomposition (EDS) on top of Psi4.

The dimer is a Psi4 molecule with two fragments separated by ``--``, as for SAPT, and the settings are Psi4
options.  Entry points: ``psi4.energy("eds-hf" | "eds-mp2" | "eds-scs-mp2")`` (registered on import, results in
Psi4 variables), edslib.run (one call, returns an EDSResult), edslib.calc.EDSCalculation (step by step, keeps
intermediates) and the command line program ``edslib``.  See the main page of the documentation.
"""
try:
    import psi4 as _psi4
except ImportError as exc:                                    # pragma: no cover
    raise ImportError("edslib needs Psi4; install it from conda-forge: conda install -c conda-forge psi4") from exc

## Oldest Psi4 version covered by the test suite.
PSI4_TESTED = (1, 11)


def _version_tuple(v):
    out = []
    for part in v.split(".")[:2]:
        digits = "".join(c for c in part if c.isdigit())
        out.append(int(digits or 0))
    return tuple(out)


if _version_tuple(_psi4.__version__) < PSI4_TESTED:           # pragma: no cover
    import warnings
    warnings.warn(f"edslib is tested with Psi4 >= {'.'.join(map(str, PSI4_TESTED))}; found {_psi4.__version__}",
                  stacklevel=2)

from .system import Dimer, Fragment, read_geometry           # noqa: E402
from .calc import EDSCalculation                              # noqa: E402
from .psi4_interface import register as _register, run        # noqa: E402
from .result import EDSResult                                 # noqa: E402
from .sites import DistributedMultipoles, Sites               # noqa: E402
from .camm import MultipoleElectrostatics                     # noqa: E402

__version__ = "1.1.1"

_register()
__all__ = ["Dimer", "Fragment", "read_geometry", "EDSCalculation", "run", "EDSResult", "DistributedMultipoles",
           "Sites", "MultipoleElectrostatics", "__version__"]
