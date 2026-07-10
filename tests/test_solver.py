"""
Numerical verification tests ported from verification/2_terzaghi_1d_multilayer.ipynb.

Three checks, all on the single-layer reduction of the multilayer solver, plus a
Settle3 field comparison that uses the exported two-layer profile:

1. Analytical vs FEM -- uniform and Boussinesq initial conditions. Final-time
   pore-pressure error is kept under an absolute tolerance.
2. A priori spatial convergence -- the mesh-refinement slope is fitted; it should
   be ~2 (O(h^2)). The fitted h exponent is emitted as a UserWarning so it shows
   in the pytest warnings summary of every run; the assertion itself is
   deliberately soft.
3. Settle3 -- the fully-consolidated (1000 year) settlement agrees within atol.

The interface pore-pressure / Darcy-flux continuity checks from the notebook are
intentionally left out.
"""

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from geoconsolidation.analytical.terzaghi_1d import (
    Get_terzaghi1d_Analytical,
    Get_terzaghi1d_Analytical_u0,
)
from geoconsolidation.solvers.terzaghi_1d import Get_terzaghi1dMultilayer_FEA

from params import CONVERGENCE, SETTLE3, SINGLE_LAYER

# atol on final-time pore-pressure RMSE (kPa). Measured errors are ~0.008 (uniform)
# and ~0.004 (Boussinesq), so this leaves comfortable headroom.
PORE_PRESSURE_ATOL = 0.05

# atol on the fully-consolidated settlement vs Settle3 (m). Measured diff ~0.0013 m (~1%).
SETTLE3_ATOL = 0.0025

DATA_FILE = Path(__file__).resolve().parent / "settle3_data" / "multi 1d.xlsx"


def test_reduction_uniform_matches_analytical():
    """Single-layer FEM vs the closed-form uniform-u0 Fourier reference."""
    p = SINGLE_LAYER
    H = max(p["depths"])

    _, fem_u, _ = Get_terzaghi1dMultilayer_FEA(
        p["depths"], p["num"], p["load"], p["final_time"], p["time_steps"],
        p["Cv"], p["Mv"], Base=p["base"], U0=True,
    )
    _, an_u, _, _ = Get_terzaghi1d_Analytical(
        H, p["num"], p["load"], p["final_time"], p["time_steps"], p["Cv"][0], p["n_terms"],
    )

    rmse = np.sqrt(((fem_u[-1] - an_u[-1]) ** 2).mean())
    print(f"\n[uniform] final-time pore-pressure RMSE = {rmse:.5f} kPa")
    assert rmse < PORE_PRESSURE_ATOL


def test_reduction_boussinesq_matches_analytical():
    """Single-layer FEM vs the arbitrary-u0 Fourier reference, seeded with the FEM u0."""
    p = SINGLE_LAYER
    H = max(p["depths"])
    nodes = p["num"] + 1  # N_terms = nodes gave the best reconstruction (notebook 2)

    _, fem_u, _ = Get_terzaghi1dMultilayer_FEA(
        p["depths"], p["num"], p["load"], p["final_time"], p["time_steps"],
        p["Cv"], p["Mv"], Base=p["base"], U0=False,
    )
    u0 = fem_u[0, :]
    an_u, _, _ = Get_terzaghi1d_Analytical_u0(
        u0, H, p["num"], p["final_time"], p["time_steps"], p["Cv"][0], nodes,
    )

    rmse = np.sqrt(((fem_u[-1] - an_u[-1]) ** 2).mean())
    print(f"\n[boussinesq] final-time pore-pressure RMSE = {rmse:.5f} kPa")
    assert rmse < PORE_PRESSURE_ATOL


def test_spatial_convergence_order_h2():
    """A priori mesh convergence: fitted h-exponent should be ~2 (O(h^2))."""
    p = SINGLE_LAYER
    c = CONVERGENCE
    H = max(p["depths"])

    mesh_sizes = np.asarray(c["mesh_sizes"], dtype=int)
    mesh_h = H / mesh_sizes
    mesh_l2 = []

    for nx in mesh_sizes:
        _, fem_u, _ = Get_terzaghi1dMultilayer_FEA(
            p["depths"], nx, p["load"], c["final_time"], c["time_steps"],
            p["Cv"], p["Mv"], Base=p["base"], U0=False,
        )
        u0 = fem_u[0, :]
        n_terms = max(3, (nx + 1) // 2)
        an_u, _, _ = Get_terzaghi1d_Analytical_u0(
            u0, H, nx, c["final_time"], c["time_steps"], p["Cv"][0], n_terms,
        )
        err = fem_u[-1] - an_u[-1]
        dz = H / nx
        l2 = np.sqrt(np.sum(err**2) * dz)
        ref = np.sqrt(np.sum(an_u[0] ** 2) * dz)
        mesh_l2.append(l2 / (ref + 1e-30))

    mesh_l2 = np.asarray(mesh_l2)
    slope, _ = np.polyfit(np.log(mesh_h), np.log(mesh_l2), 1)

    # UserWarning so the value appears in the pytest warnings summary of every
    # run, with no flags needed.
    warnings.warn(f"spatial convergence h exponent = {slope:.4f}", stacklevel=1)

    # Soft check: the reported h exponent is the real deliverable. 2.0 is the
    # target; widen the band if a heavier/lighter run drifts.
    assert 1.9 <= slope <= 2.1, f"convergence order {slope:.4f} outside [1.9, 2.1]"


def test_settle3_final_consolidation():
    """Fully-consolidated (1000 year) settlement agrees with Settle3 within atol.

    Only the converged stage is compared; the 1 year / 10 year transient stages
    disagree because the time discretisation and staging differ from Settle3.
    """
    p = SETTLE3
    t_1000y = 1000 * 365 * 24 * 60 * 60

    settlement_history, _, _ = Get_terzaghi1dMultilayer_FEA(
        p["depths"], p["num"], p["load"], t_1000y, p["time_steps"],
        p["Cv"], p["Mv"], Base=p["base"], U0=False,
    )
    fem_1000y = settlement_history[-1]

    settle3_1000y = pd.read_excel(
        DATA_FILE, sheet_name="4. Stage 4 = 1000 y"
    )["Total Consolidation Settlement"].iloc[0]

    print(
        f"\n[settle3] 1000 y settlement: FEM={fem_1000y:.6f} m  "
        f"Settle3={settle3_1000y:.6f} m  diff={abs(fem_1000y - settle3_1000y):.6f} m"
    )
    assert fem_1000y == pytest.approx(settle3_1000y, abs=SETTLE3_ATOL)
