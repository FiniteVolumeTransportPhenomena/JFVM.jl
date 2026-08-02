# Regression and verification tests for JFVTool.
#
# These lock in numerically-verified behavior across all coordinate families
# so that the type/solver refactors cannot silently change results. They cover:
#   * analytical solutions (exact for FVM where applicable),
#   * per-geometry golden solution norms and sparsity,
#   * interior conservation (divergence-free steady diffusion),
#   * coordinate-system equivalence,
#   * integral/volume consistency.

using JFVTool
using Test
using SparseArrays
using LinearAlgebra

# Canonical steady-state diffusion with Dirichlet(1) on the left face and
# Dirichlet(0) on the right face, unit diffusivity, no source. Returns the
# solution together with the diffusion matrix used to assemble it.
function _steady_diffusion(m; Dval = 1.0)
    BC = createBC(m)
    BC.left.a[:] .= 0.0; BC.left.b[:] .= 1.0; BC.left.c[:] .= 1.0
    BC.right.a[:] .= 0.0; BC.right.b[:] .= 1.0; BC.right.c[:] .= 0.0
    D = createFaceVariable(m, Dval)
    Mbc, RHSbc = boundaryConditionTerm(BC)
    Mdif = diffusionTerm(D)
    phi = solveLinearPDE(m, Mdif + Mbc, RHSbc)
    return phi, Mdif
end

# Shared nonuniform face locations (match the legacy smoke test geometry).
const _X = [0.01, 0.1, 0.3, 0.5, 0.55, 1.0]
const _Y = [0.0, 0.1, 1.0, 1.5, 2.9, 3.0, pi, 2 * pi]
const _Z = [0.0, 0.01, 0.1, 0.5, 0.7, 0.95, 1.0, 1.25, 1.39, 2.0]

_all_meshes() = [
    ("Cartesian1D",   createMesh1D(_X)),
    ("Cartesian2D",   createMesh2D(_X, _Y)),
    ("Cartesian3D",   createMesh3D(_X, _Y, _Z)),
    ("Cylindrical1D", createMeshCylindrical1D(_X)),
    ("Cylindrical2D", createMeshCylindrical2D(_X, _Y)),
    ("Cylindrical3D", createMeshCylindrical3D(_X, _Y, _Z)),
    ("Radial2D",      createMeshRadial2D(_X, _Y)),
]

# Golden references (solution norm over internal cells, matrix nnz) for the
# canonical steady-diffusion problem above. Direct sparse solves are
# deterministic, so these are stable to ~machine precision on a given platform.
const _GOLDEN = Dict(
    "Cartesian1D"   => (1.487723115832e+00,   19),
    "Cartesian2D"   => (3.936145384213e+00,  227),
    "Cartesian3D"   => (1.180843615264e+01, 2869),
    "Cylindrical1D" => (4.815261250312e-01,   19),
    "Cylindrical2D" => (1.273998376613e+00,  227),
    "Cylindrical3D" => (3.821995129840e+00, 2869),
    "Radial2D"      => (1.273998376613e+00,  227),
)

@testset "Analytical: 1D Cartesian diffusion is linear" begin
    # FVM reproduces a linear profile exactly: phi(x) = 1 - x/L.
    L = 2.0
    m = createMesh1D(20, L)
    phi, _ = _steady_diffusion(m)
    exact = 1.0 .- m.cellcenters.x ./ L
    @test maximum(abs.(internalCells(phi) .- exact)) < 1e-12
end

@testset "Per-geometry diffusion golden values" begin
    for (name, m) in _all_meshes()
        phi, Mdif = _steady_diffusion(m)
        BC = createBC(m)
        Mbc, _ = boundaryConditionTerm(BC)
        gold_norm, gold_nnz = _GOLDEN[name]
        @test norm(internalCells(phi)) ≈ gold_norm rtol = 1e-8
        @test nnz(Mdif + Mbc) == gold_nnz
    end
end

@testset "Interior conservation: divergence-free steady diffusion" begin
    # With no source term, the divergence of the diffusive flux must vanish in
    # every internal cell, i.e. (Mdif * phi) restricted to internal cells ≈ 0.
    for (name, m) in _all_meshes()
        phi, Mdif = _steady_diffusion(m)
        res = CellValue(m, reshape(Mdif * phi.value[:], size(phi.value)))
        @test norm(internalCells(res)[:]) < 1e-9
    end
end

@testset "Coordinate equivalence: 2D Cartesian reduces to 1D" begin
    # A 2D Cartesian problem with insulated (zero-Neumann) top/bottom and the
    # same left/right Dirichlet data must reproduce the 1D solution in every row.
    L = 2.0
    p1, _ = _steady_diffusion(createMesh1D(20, L))

    m2 = createMesh2D(20, 5, L, 1.0)
    BC = createBC(m2)
    BC.left.a[:] .= 0.0; BC.left.b[:] .= 1.0; BC.left.c[:] .= 1.0
    BC.right.a[:] .= 0.0; BC.right.b[:] .= 1.0; BC.right.c[:] .= 0.0
    Mbc, RHSbc = boundaryConditionTerm(BC)
    Mdif = diffusionTerm(createFaceVariable(m2, 1.0))
    p2 = solveLinearPDE(m2, Mdif + Mbc, RHSbc)

    ic1 = internalCells(p1)
    ic2 = internalCells(p2)
    for j in 1:size(ic2, 2)
        @test maximum(abs.(ic2[:, j] .- ic1)) < 1e-10
    end
end

@testset "Linear solver strategies agree" begin
    # DirectSolver (default) and a reused FactorizedSolver must produce the same
    # result as the historical `M \\ RHS` path.
    m = createMesh2D(8, 6, 1.0, 1.0)
    phi_direct, Mdif = _steady_diffusion(m)
    BC = createBC(m)
    BC.left.a[:] .= 0.0; BC.left.b[:] .= 1.0; BC.left.c[:] .= 1.0
    BC.right.a[:] .= 0.0; BC.right.b[:] .= 1.0; BC.right.c[:] .= 0.0
    Mbc, RHSbc = boundaryConditionTerm(BC)
    M = Mdif + Mbc

    reference = M \ RHSbc

    phi_def = solveLinearPDE(m, M, RHSbc)
    @test phi_def.value[:] ≈ reference

    # Reusable factorization: factor once, reuse for the same matrix.
    fs = FactorizedSolver(M)
    phi_fact = solveLinearPDE(m, M, RHSbc; solver = fs)
    @test phi_fact.value[:] ≈ reference

    # In-place variant with an explicit solver.
    phi_inplace = createCellVariable(m, 0.0)
    solveLinearPDE!(m, M, RHSbc, phi_inplace; solver = DirectSolver())
    @test phi_inplace.value[:] ≈ reference

    # The factorized solver ignores the matrix argument (RHS may change while
    # the system matrix is fixed, as in a transient loop).
    RHS2 = RHSbc .+ 1.0
    @test solveLinearPDE(m, M, RHS2; solver = fs).value[:] ≈ (M \ RHS2)
end

@testset "Integral/volume consistency" begin
    # domainInt of a constant field equals the constant times the total volume,
    # for every coordinate system (exercises the cellVolume kernels).
    for (_, m) in _all_meshes()
        cval = 3.5
        di = domainInt(createCellVariable(m, cval))
        vol = sum(internalCells(cellVolume(m)))
        @test di ≈ cval * vol rtol = 1e-10
    end
end
