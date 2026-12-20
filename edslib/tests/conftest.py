# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
import psi4
import pytest


@pytest.fixture(autouse=True)
def psi4_session(tmp_path):
    psi4.core.clean()
    psi4.core.clean_options()
    psi4.set_memory("2 GB")
    psi4.core.set_output_file(str(tmp_path / "psi4.out"), False)
    yield
    psi4.core.clean()
