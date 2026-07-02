"""Smoke tests: the package imports and exposes what it claims to.

These run anywhere the FEniCSx stack is available (the devcontainer, or the
dolfinx/dolfinx:stable container in CI). Real numerical tests go in the
files sketched in tests/README.md.
"""

import geoconsolidation


def test_version():
    assert geoconsolidation.__version__


def test_solvers_importable():
    from geoconsolidation.solvers import (
        Get_terzaghi1dMultilayer_FEA,
        Get_terzaghi2D_FEA,
    )

    assert callable(Get_terzaghi1dMultilayer_FEA)
    assert callable(Get_terzaghi2D_FEA)


def test_analytical_importable():
    from geoconsolidation.analytical import (
        Get_terzaghi1d_Analytical,
        Get_terzaghi1d_Analytical_u0,
    )

    assert callable(Get_terzaghi1d_Analytical)
    assert callable(Get_terzaghi1d_Analytical_u0)
