# Changelog

## v1.0.0 — First registered release

The first release of JFVTool in the Julia General registry. It carries the Part I
refactor of the development plan (internal modernization) plus the packaging and
example work needed to publish. The public API and high-level workflows are
preserved; code written against earlier git checkouts should continue to run
unchanged.

The version number restarts at 1.0.0 for registration; development snapshots
before it were tagged 1.2.0 in `Project.toml`.

### Renamed
- **The package is now `JFVTool`, not `JFVM`** — matching the rest of the FVTool
  family, and required because `JFVM` fails three of General's AutoMerge naming
  guidelines (fewer than 5 characters, no lowercase letter, and within
  Damerau-Levenshtein distance 2 of the registered `LLVM` and `FDM`). The UUID is
  unchanged. Update your code with:
  - `using JFVM` → `using JFVTool`,
  - `JFVM_test()` → `JFVTool_test()`.

  Everything else — every exported function, every mesh constructor, the
  matrix-assembly workflow — is untouched. The old name lives on in the METADATA
  registry (releases up to 0.6-era v1.0.1) and in the Zenodo citation, which keeps
  its published title.

### Added
- **Packaging for the General registry.** Compat bounds for every dependency
  (including the standard-library ones) and for Julia itself; `Manifest.toml` and
  the Julia 0.6-era `REQUIRE` are no longer tracked; TagBot and CompatHelper
  workflows; CI extended to run the tests on Julia 1.10 and the latest stable
  release (and the latest stable release on macOS and Windows), plus a job that
  runs the analytically-verified example cases.
- **Reworked examples.** `examples/notebooks/` replaces the pre-1.0 notebooks with
  six notebooks that run on current Julia and use `Plots` instead of the retired
  `JFVMvis`; `examples/Project.toml` pins the environment they need; the tutorial
  scripts and `examples/README.md` were updated to match.
- **Coordinate-system types.** `AbstractCoordinateSystem` with concrete
  `Cartesian1D`, `Cylindrical1D`, `Cartesian2D`, `Cylindrical2D`, `Radial2D`,
  `Cartesian3D`, `Cylindrical3D`. Each `MeshStructure` carries one as
  `m.coordinatesystem`, and discretization kernels dispatch on it instead of the
  floating-point `dimension` tag. Helpers: `is_1d`, `is_2d`, `is_3d`, and the
  bridges `coordinatesystem_from_dimension` / `dimension_from_coordinatesystem`.
- **Pluggable linear solvers.** `solveLinearPDE` / `solveLinearPDE!` /
  `solvePDE` accept a `solver` keyword:
  - `DirectSolver()` (default; sparse LU via `\`, identical to previous behavior),
  - `FactorizedSolver(M)` for reusing a factorization across repeated solves with
    a fixed system matrix (e.g. transient loops; ~10× faster in the perf-gate
    benchmark),
  - `MUMPSSolver()` for the optional MUMPS backend.
  `solveMUMPSLinearPDE` is retained as a thin shim over `MUMPSSolver`.
- **Regression/verification test suite** (`test/regression.jl`): analytical
  checks, per-geometry golden values, interior-conservation checks,
  coordinate-system equivalence, and integral/volume consistency across all seven
  coordinate families, plus solver-strategy agreement tests.

### Changed
- **Typed value containers.** `CellValue{T,N,A}`, `FaceValue{Ax,Ay,Az}`, and
  `CellVector{Ax,Ay,Az}` are now parameterized and concretely typed (previously
  held abstract `Union{Array{<:Real},DenseArray{Bool}}` fields). `MeshStructure`
  is parameterized as `MeshStructure{CS,T}` so its geometry fields are concrete.
  Constructors are unchanged (parameters are inferred from arguments).
- All averaging kernels (`linearMean!`, `arithmeticMean`, `geometricMean`,
  `harmonicMean`, `upwindMean`, `tvdMean`) and `cellBoundary!` now dispatch on the
  coordinate system; no core kernel branches on the numeric `dimension` tag.
- The "MUMPS solver (optional) is not available" message at load time is now
  logged at debug level instead of info: not having the optional backend is the
  normal case and no longer prints on every precompile.

### Fixed
- `cellVolume` for `Cylindrical1D` meshes raised `Irrational{:π} is not callable`
  (`pi()` was called as a function); now computes the annular cell volume
  correctly. This also unblocks `domainInt` on 1D cylindrical meshes.

### Compatibility / migration notes
- The numeric `m.dimension` field is retained and still returns the legacy code
  (`1.0`, `1.5`, `2.0`, `2.5`, `2.8`, `3.0`, `3.2`). New code should prefer
  `m.coordinatesystem` and the `is_1d/is_2d/is_3d` helpers, or dispatch directly
  on the coordinate-system types.
- Default solver behavior is unchanged: omitting the `solver` keyword reproduces
  the previous `M \ RHS` path exactly.
