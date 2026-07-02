# Tests

Run from the repo root (inside the devcontainer):

```bash
pytest
```

## What exists now

- `test_package.py` — smoke tests only: the package imports and the solver /
  analytical functions are exposed. This is deliberately minimal; it proves the
  library structure works, not the numerics.

## Planned test files (not written yet — placeholders for future work)

These mirror the verification notebooks in `verification/`, turning the
dissertation's verification claims into automated regression tests:

- `test_terzaghi_1d.py` — 1D multi-layer FEM vs the Fourier analytical
  reference (`geoconsolidation.analytical`), for uniform and Boussinesq initial
  conditions. Include the single-layer reduction case (`depths=[H]`), which is
  how single-layer is covered now that the dedicated solver is gone.
- `test_terzaghi_2d.py` — 2D solver sanity checks (settlement monotone in time,
  final settlement matches `mv * u0` integral, symmetry about the strip centre).
- `test_convergence.py` — spatial O(h²) and temporal O(Δt) convergence rates
  against a priori FEM bounds. Slow; consider marking with `@pytest.mark.slow`.

Rule of thumb from CLAUDE.md: any change that could move the verified numbers
needs a verification run against the analytical references, not just a passing
unit test.
