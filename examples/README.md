# JFVM examples

The examples are organised into three folders:

## `tutorial/`
Short, self-contained `.jl` scripts that introduce the core workflow
(build a mesh → set boundary conditions → assemble terms → solve).

- `diffusion_explicit_1d.jl` — transient 1D diffusion solved explicitly, compared
  against the analytical error-function solution.
- `convection_tvd_1d.jl` — 1D advection comparing first-order upwind with a TVD
  (flux-limited) scheme.

These two scripts use a plotting package (`Plots` / `GR`); add it to your
environment to see the figures.

## `cases/`
Worked engineering problems. Each script is dependency-free (only `JFVM` plus
the standard library), prints its key results, and verifies the numerical
solution against an analytical reference. Run any of them with, e.g.:

```
julia --project=. examples/cases/heat_conduction_1d.jl
```

- `heat_conduction_1d.jl` — steady conduction in a slab with uniform internal
  heat generation (parabolic temperature profile).
- `heat_conduction_2d.jl` — steady conduction in a rectangular plate
  (Laplace equation) compared with the separable series solution.
- `plug_flow_reactor.jl` — isothermal plug-flow reactor with a first-order
  reaction; reports outlet conversion against `1 - exp(-Da)`.

Each script ends with a commented `Plots` snippet if you want to visualise the
fields.

## `legacy/`
The original IJulia/Jupyter notebooks, kept for reference. They predate the
folder reorganisation and may use older API spellings.
