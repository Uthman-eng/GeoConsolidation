# Tests

Run from the repo root (inside the devcontainer):

```bash
pytest
```

## What exists now

- `test_package.py` — smoke tests: the package imports and the solver /
  analytical functions are exposed.
- `test_solver.py` — numerical verification, ported from the (now removed)
  1D multilayer verification notebook:
  - single-layer FEM vs Fourier analytical reference (uniform + Boussinesq
    initial conditions), final-time pore-pressure RMSE under an atol;
  - a priori spatial convergence — the fitted h exponent should be ~2 and is
    reported as a `UserWarning` in the pytest warnings summary of every run;
  - fully-consolidated (1000 year) settlement vs the Settle3 export in
    `settle3_data/multi 1d.xlsx`. Only the converged stage is compared — the
    transient (1 y / 10 y) stages differ from Settle3 by construction.
- `params.py` — shared solver parameters for the tests above.

## Still to write

- `test_terzaghi_2d.py` — 2D solver sanity checks (settlement monotone in time,
  final settlement matches `mv * u0` integral, symmetry about the strip centre).
- Temporal O(Δt) convergence, if wanted alongside the spatial check.

Rule of thumb from CLAUDE.md: any change that could move the verified numbers
needs a verification run against the analytical references, not just a passing
unit test.
