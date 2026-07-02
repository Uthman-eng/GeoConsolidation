# GeoConsolidation

An open-source Python library for finite element modelling of soil consolidation, built
on FEniCSx.

GeoConsolidation is a reusable, scriptable library — not a fixed desktop application. You
describe consolidation problems directly in Python and compose them into larger studies,
rather than clicking through menus. It began as a verified dissertation implementation of
Terzaghi consolidation and is being grown into a general, extensible toolkit for numerical
geomechanics.

---

## Scope and aim

The aim is a transparent, verifiable, scriptable alternative to closed commercial
consolidation tools — something you can read, test against theory, automate, and extend.

The project starts from **primary (Terzaghi) consolidation**, which is deliberate, not a
limitation: it is a linear problem, fast to compute, mathematically clean, and versatile.
Because it is linear, staged and time-varying loading can be handled by superposition
without changing the solver. This gives a genuinely useful engineering tool now, while
leaving a clear path to richer physics later.

The guiding intent is **build outward from a verified core**: keep the numerics honest and
tested at every step, and add capability in layers on top rather than rewriting what
already works.

---

## Status

**The solvers exist and are verified.** This is a working codebase, not a greenfield
project. The current work is building a clean library *around* the existing solvers, not
replacing them.

What works today:

- 1D multi-layer Terzaghi consolidation (FEniCSx) — single-layer is the special case
  `depths=[H]`, verified to reduce correctly, so there is no separate single-layer solver
- 2D multi-layer (plane-strain) Terzaghi consolidation
- Fourier analytical reference solutions for verification
- Arbitrary material layering, per-layer `cv` and `mv`
- Uniform and Boussinesq initial pore-pressure conditions
- Settlement post-processing (trapezoidal integration of dissipated pore pressure)
- Convergence verified against a priori FEM theory: O(h²) spatial, O(Δt) temporal
- 1D settlement validated against Settle3 within ~1%
- Devcontainer for a reproducible FEniCSx environment

The solvers already take explicit inputs and return explicit outputs — they are pure
functions of their arguments. Everything the library adds is built on that property.

---

## Repository layout

```text
src/geoconsolidation/       the library (importable as `geoconsolidation`)
  solvers/                  verified FEM solvers — the numerical core
    terzaghi_1d.py          1D multi-layer solver
    terzaghi_2d.py          2D plane-strain solver
  analytical/               Fourier-series reference solutions (verification)
  plotting/                 matplotlib / plotly clients of the core
examples/                   demo notebooks + Settle3 comparison data
verification/               dissertation verification notebooks (FEM vs analytical)
tests/                      pytest suite (smoke tests now; see tests/README.md)
.github/workflows/ci.yml    CI — activates automatically once pushed to GitHub
.devcontainer/              reproducible FEniCSx environment (dolfinx image)
```

The dependency rule is strict: `solvers/` and `analytical/` never import plotting or UI
code. Plotting and any future interfaces are clients of the core.

---

## Getting started

FEniCSx (DOLFINx) is not pip-installable in the usual way, so the supported environment
is the devcontainer:

1. Open the repo in VS Code with the Dev Containers extension.
2. "Reopen in Container" — it uses the `dolfinx/dolfinx:stable` image and automatically
   installs `requirements.txt` plus the library itself in editable mode.
3. Run the notebooks in `examples/`, or `pytest` from the repo root.

---

## Using the solvers today

The verified solvers are called directly as functions. The 1D multi-layer solver:

```python
from geoconsolidation.solvers import Get_terzaghi1dMultilayer_FEA

settlement_hist, u_hist, settlement = Get_terzaghi1dMultilayer_FEA(
    depths,      # layer bottom depths, e.g. [2.5, 5.0]    (list[float])
    num,         # number of elements                      (int)
    Load,        # applied load / initial pore pressure     (float)
    T,           # simulation time in seconds               (float)
    time_steps,  # number of time steps                     (int)
    Cv,          # cv per layer, same length as depths      (list[float])
    Mv,          # mv per layer, same length as depths      (list[float])
    Base,        # footing width for Boussinesq u0          (float)
    U0,          # True = uniform, False = Boussinesq        (bool)
)
# settlement_hist  (time_steps,)       settlement at each time step
# u_hist           (time_steps, num+1) pore pressure field over time
# settlement       (num+1,)            per-node settlement contribution
```

For a single layer, pass `depths=[H]` with one-element `Cv` and `Mv` lists.

And the 2D solver:

```python
from geoconsolidation.solvers import Get_terzaghi2D_FEA

settlement_surface, total_settlement, u_hist, unique_X, node_X, node_Y = \
    Get_terzaghi2D_FEA(
        H, W, nx, load, final_time, time_steps, Cv, Mv, base, depths
    )
```

These functional signatures are the verified computational core. They are not going away.

---

## Testing and CI

- `pytest` runs the suite in `tests/` — currently smoke tests that the package imports;
  [tests/README.md](tests/README.md) sketches the planned numerical regression tests.
- [.github/workflows/ci.yml](.github/workflows/ci.yml) lints with ruff and runs the tests
  inside the dolfinx container. It requires no setup beyond pushing the repo to GitHub.

---

## Direction

The library grows in layers on top of the existing solvers, incrementally, and only once
each step is tested:

- an ergonomic wrapper layer (composable geometry / materials / loading / boundary inputs)
  that calls the same verified solvers underneath — convenience, not replacement
- a common result type for settlement-vs-time output, shared across analyses
- separation of plotting and any UI from the numerical core (interfaces are clients of the
  core; the core never depends on them)
- flexible boundary and initial conditions, arbitrary loading histories, staged construction
- uncertainty quantification, Monte Carlo, and probabilistic settlement prediction
- parameter calibration and optimisation workflows
- spatial batch studies (e.g. settlement along a road alignment) with geostatistical
  ground-model interpolation between boreholes
- alternative settlement-prediction methods (observational, machine learning), unified by a
  common result type rather than a shared solver interface
- coupled Biot poroelasticity, added later as its own physics module

These are genuine directions, added over time — not claims of current capability.

---

## Design principles

- **Verification before features.** New capability is added only once the core is tested
  against theory and analytical references.
- **Build around the verified core, don't rewrite it.** The working solvers are the
  foundation; new layers wrap them.
- **Pure, composable solves.** Analyses are functions of explicit inputs with no hidden
  state, which is what makes batch studies, Monte Carlo, and calibration into wrappers
  rather than rewrites.
- **Separation of solvers from interfaces.** Plotting, UIs, and I/O depend on the core;
  the core depends on none of them.

---

## Intended users

Civil and geotechnical engineers, researchers, postgraduate students, educators, and
anyone doing computational geomechanics who wants transparent, verifiable, scriptable
consolidation analysis.

---

## License

MIT — see [LICENSE](LICENSE).
