# ============================================================================
# Steady 2D heat conduction in a rectangular plate (Laplace equation)
# ============================================================================
#
# Classic Dirichlet problem on a plate of size Lx × Ly:
#
#     div(k grad T) = 0
#     T = 0 on the left, right and bottom edges
#     T = T_top on the top edge (y = Ly)
#
# This is the textbook separable problem with the analytical series solution
#
#     T(x,y) = (4 T_top / π) Σ_{n odd}  sin(nπx/Lx) sinh(nπy/Lx)
#                                       ---------------------------
#                                       n sinh(nπ Ly/Lx)
#
# The finite-volume solution is second-order accurate, so it converges to the
# series solution as the mesh is refined.
#
# Run with:
#     julia --project=. examples/cases/heat_conduction_2d.jl
# ============================================================================

using JFVTool
using Printf

# ---- geometry and parameters -----------------------------------------------
Lx    = 1.0
Ly    = 1.0
T_top = 100.0
k     = 1.0

# ---- mesh and fields -------------------------------------------------------
Nx = 40
Ny = 40
m  = createMesh2D(Nx, Ny, Lx, Ly)

BC = createBC(m)
# Dirichlet T = 0 on left, right, bottom; T = T_top on top.
BC.left.a[:]   .= 0.0; BC.left.b[:]   .= 1.0; BC.left.c[:]   .= 0.0
BC.right.a[:]  .= 0.0; BC.right.b[:]  .= 1.0; BC.right.c[:]  .= 0.0
BC.bottom.a[:] .= 0.0; BC.bottom.b[:] .= 1.0; BC.bottom.c[:] .= 0.0
BC.top.a[:]    .= 0.0; BC.top.b[:]    .= 1.0; BC.top.c[:]    .= T_top

k_face = createFaceVariable(m, k)

# ---- assemble and solve ----------------------------------------------------
Mbc, RHSbc = boundaryConditionTerm(BC)
Mdiff      = diffusionTerm(k_face)

T = solveLinearPDE(m, -Mdiff + Mbc, RHSbc)

# ---- analytical series solution --------------------------------------------
# sinh(a*y)/sinh(a*Ly), evaluated so it never overflows for large a (y <= Ly).
function sinh_ratio(a, y, Ly)
    return exp(a * (y - Ly)) * (1 - exp(-2a * y)) / (1 - exp(-2a * Ly))
end

function T_series(x, y; Lx = Lx, Ly = Ly, T_top = T_top, nterms = 200)
    s = 0.0
    for n in 1:2:(2 * nterms - 1)
        a = n * pi / Lx
        s += sin(a * x) * sinh_ratio(a, y, Ly) / n
    end
    return 4 * T_top / pi * s
end

xc = m.cellcenters.x
yc = m.cellcenters.y
T_num = internalCells(T)

err = maximum(abs(T_num[i, j] - T_series(xc[i], yc[j])) for i in 1:Nx, j in 1:Ny)

# A convenient probe: temperature at the plate centre.
ic = argmin(abs.(xc .- Lx / 2))
jc = argmin(abs.(yc .- Ly / 2))

@printf("Steady 2D conduction on a plate (%d × %d cells)\n", Nx, Ny)
@printf("  centre temperature (numeric)   : %.4f K\n", T_num[ic, jc])
@printf("  centre temperature (analytical): %.4f K\n", T_series(xc[ic], yc[jc]))
@printf("  max |T_num - T_series|         : %.3e K\n", err)

# Optional heatmap (requires `Plots` in the active environment):
#   using Plots
#   heatmap(xc, yc, T_num'; xlabel = "x", ylabel = "y", title = "T [K]")
