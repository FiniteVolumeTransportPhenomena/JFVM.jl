# JFVTool examples

Three folders, in rough order of how much you already need to know:

## `notebooks/`
Jupyter notebooks that introduce the package and work through progressively less
trivial problems. Read them in order:

1. `01_getting_started.ipynb` — what JFVTool discretizes, and the five-step workflow
   (mesh → boundary conditions → coefficients → term matrices → solve) on a steady
   1D problem and a 2D radial one.
2. `02_mesh_bc_and_variables.ipynb` — meshes and coordinate systems, boundary
   conditions, ghost cells, cell/face variables and averaging schemes; the same
   transient diffusion problem in 1D, 2D and 3D.
3. `03_diffusion_vs_analytical.ipynb` — transient diffusion on uniform and refined
   grids, compared with the error-function solution.
4. `04_source_terms.ipynb` — steady 2D diffusion with constant and linear source
   terms.
5. `05_nonlinear_diffusion.ipynb` — a concentration-dependent diffusion
   coefficient, solved by Newton linearization and by direct substitution.
6. `06_cahn_hilliard.ipynb` — spinodal decomposition; a fourth-order equation
   assembled from two diffusion operators (~20 s to run).

`jfvtool_plots.jl` holds the few plotting helpers (`plotcells`, `plotradial`,
`plotslice`) that the notebooks share — JFVTool itself has no plotting dependency.

The notebooks are stored without outputs, so you get the figures by running them.

## `tutorial/`
Short `.jl` scripts, if you would rather read a script than a notebook:

- `diffusion_explicit_1d.jl` — transient 1D diffusion solved explicitly with
  `solveExplicitPDE`, compared against the analytical error-function solution.
- `convection_tvd_1d.jl` — advection of a step: first-order upwind versus a
  SUPERBEE-limited TVD scheme.

Both use `Plots` for the figures.

## `cases/`
Worked engineering problems. Each script needs only `JFVTool` plus the standard
library, prints its key results, and checks the numerical solution against an
analytical reference — which also makes them useful regression tests (CI runs
them on every push):

- `heat_conduction_1d.jl` — steady conduction in a slab with uniform internal
  heat generation (parabolic temperature profile).
- `heat_conduction_2d.jl` — steady conduction in a rectangular plate
  (Laplace equation) compared with the separable series solution.
- `plug_flow_reactor.jl` — isothermal plug-flow reactor with a first-order
  reaction; reports outlet conversion against `1 - exp(-Da)`.

Each script ends with a commented `Plots` snippet if you want to visualise the
fields. Run one with:

```
julia --project=. examples/cases/heat_conduction_1d.jl
```

## Running the notebooks and tutorial scripts

`examples/Project.toml` declares what they need (`JFVTool`, `Plots`,
`SpecialFunctions`). From the repository root:

```julia
using Pkg
Pkg.activate("examples")
Pkg.develop(path = ".")     # only needed when working from a git checkout
Pkg.instantiate()
```

then either

```
julia --project=examples examples/tutorial/diffusion_explicit_1d.jl
```

or, for the notebooks,

```julia
Pkg.add("IJulia")
using IJulia; notebook(dir = "examples/notebooks")
```

The pre-1.0 notebooks (written for Julia 0.3–1.6, and depending on the separate
`JFVMvis` package for their figures) were replaced by the ones in `notebooks/`;
they are still in the git history.
