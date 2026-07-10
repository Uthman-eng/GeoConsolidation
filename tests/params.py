"""Shared parameters for the verification tests.

Ported from verification/2_terzaghi_1d_multilayer.ipynb and the Settle3 demo in
examples/2_terzaghi_1d_multilayer.ipynb.
"""

# Single-layer profile. Used for the analytical-vs-FEM reduction tests and the
# spatial (a priori) mesh-convergence test.
SINGLE_LAYER = {
    "load": 100.0,                    # applied load (kPa)
    "base": 2.0,                      # Boussinesq strip-load base width (m)
    "num": 100,                       # number of elements
    "time_steps": 1000,
    "final_time": 365 * 24 * 60 * 60,  # 1 year (s)
    "depths": [5.0],
    "Cv": [2e-7],                     # m^2/s
    "Mv": [5e-4],                     # m^2/kN
    "n_terms": 200,                   # Fourier terms for the uniform reference
}

# Spatial mesh-convergence (a priori O(h^2)) sweep. Error is measured at the
# final time to avoid Gibbs contamination near t = 0. Deliberately lighter
# than the dissertation sweep (which used meshes up to 80 and 5000 steps and
# measured slope 2.055): this gives slope ~2.02 in a few seconds.
CONVERGENCE = {
    "mesh_sizes": [5, 10, 20, 40],
    "final_time": 50 * 24 * 60 * 60,   # 50 days (s)
    "time_steps": 2000,
}

# Two-layer profile matching the Settle3 export in
# tests/settle3_data/multi 1d.xlsx.
SETTLE3 = {
    "load": 100.0,
    "base": 2.0,
    "num": 100,
    "time_steps": 1000,
    "depths": [2.5, 5.0],
    "Cv": [5e-7, 7e-7],
    "Mv": [5e-4, 5e-4],
}
