# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""@package edslib
Hybrid variational-perturbational interaction energy decomposition (EDS) on top of Psi4.

Main entry points: edslib.calc.EDSCalculation (step by step, keeps intermediates), edslib.driver.run_eds
(one call) and the command line program ``edslib``.  See the main page of the documentation for the theory.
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

from .system import Dimer, Fragment, read_xyz                 # noqa: E402
from .calc import EDSCalculation                              # noqa: E402
from .driver import run_eds                                   # noqa: E402
from .result import EDSResult                                 # noqa: E402
from .sites import DistributedMultipoles, Sites               # noqa: E402
from .camm import MultipoleElectrostatics                     # noqa: E402

__version__ = "1.0.0"
__all__ = ["Dimer", "Fragment", "read_xyz", "EDSCalculation", "run_eds", "EDSResult", "DistributedMultipoles",
           "Sites", "MultipoleElectrostatics", "__version__"]
