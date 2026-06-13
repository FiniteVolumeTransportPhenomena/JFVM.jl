# Changelog

## v1.2.0 — Refactor: coordinate-system dispatch, typed containers, solver layer

This release completes Part I of the development plan (internal modernization).
The public API and high-level workflows are preserved; existing user code should
continue to run unchanged.

### Added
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
