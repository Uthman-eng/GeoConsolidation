# Tests

Run from the repo root, inside the devcontainer:

```bash
pytest -v
```

## What the suite checks

All numerical tests are currently for the **1D multi-layer solver**:

| Test | Checks | Measured (dolfinx v0.11.0) | Tolerance |
|---|---|---|---|
| `test_reduction_uniform_matches_analytical` | single layer, uniform u0: FEM vs Fourier series, final-time RMSE | 0.0079 kPa | < 0.05 kPa |
| `test_reduction_boussinesq_matches_analytical` | single layer, Boussinesq u0: FEM vs Fourier series, final-time RMSE | 0.0040 kPa | < 0.05 kPa |
| `test_spatial_convergence_order_h2` | fitted spatial convergence order in L² (expected 2) | 2.016 | [1.9, 2.1] |
| `test_settle3_final_consolidation` | two-layer settlement at 1000 years vs Settle3 | 0.1339 vs 0.1352 m (1.0%) | 2.5 mm |

`test_package.py` holds import smoke tests. The fitted convergence order is reported as
a `UserWarning`, so it appears in the warnings summary of every run.

Not yet covered: temporal O(Δt) convergence, and anything numerical in 2D.

## Conventions

- shared parameters live in `params.py`;
- every tolerance has a comment recording the measured value it was set against;
- error is measured at the final time (early times are dominated by the
  discontinuous initial condition at the drained surface).

## Files

- `test_package.py` — import smoke tests
- `test_solver.py` — 1D numerical verification and Settle3 validation
- `params.py` — shared parameters
- `settle3_data/multi 1d.xlsx` — Settle3 export used by the validation test
