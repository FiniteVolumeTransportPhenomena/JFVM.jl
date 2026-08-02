# ============================================================================
# Steady 1D heat conduction in a slab with uniform internal heat generation
# ============================================================================
#
# Governing equation (constant conductivity k, volumetric generation q):
#
#     d/dx( k dT/dx ) + q = 0,      0 < x < L
#     T(0) = T_left,   T(L) = T_right   (Dirichlet)
#
# In JFVTool's sign convention this is  -div(k grad T) = q, assembled as
#     (-M_diff + M_bc) T = RHS_bc + constantSourceTerm(q).
#
# Analytical solution:
#     T(x) = T_left + (T_right - T_left) x/L + q/(2k) x (L - x)
#
# Run with:
#     julia --project=. examples/cases/heat_conduction_1d.jl
# ============================================================================

using JFVTool
using Printf

# ---- physical parameters ---------------------------------------------------
L      = 0.1     # slab thickness [m]
k      = 15.0    # thermal conductivity [W/(m·K)]
q      = 5.0e5   # uniform heat generation [W/m³]
T_left = 300.0   # left surface temperature [K]
T_right = 350.0  # right surface temperature [K]

# ---- mesh and fields -------------------------------------------------------
Nx = 50
m  = createMesh1D(Nx, L)

BC = createBC(m)
BC.left.a[:]  .= 0.0; BC.left.b[:]  .= 1.0; BC.left.c[:]  .= T_left
BC.right.a[:] .= 0.0; BC.right.b[:] .= 1.0; BC.right.c[:] .= T_right

k_face = createFaceVariable(m, k)            # conductivity on faces
q_cell = createCellVariable(m, q)            # heat source in cells

# ---- assemble and solve ----------------------------------------------------
Mbc, RHSbc = boundaryConditionTerm(BC)
Mdiff      = diffusionTerm(k_face)
RHSsource  = constantSourceTerm(q_cell)

T = solveLinearPDE(m, -Mdiff + Mbc, RHSbc + RHSsource)

# ---- compare with the analytical solution ----------------------------------
x        = m.cellcenters.x
T_num    = internalCells(T)
T_exact  = T_left .+ (T_right - T_left) .* x ./ L .+ q ./ (2k) .* x .* (L .- x)
max_err  = maximum(abs.(T_num .- T_exact))

@printf("Steady 1D heat conduction with generation (Nx = %d)\n", Nx)
@printf("  peak temperature (numeric)   : %.4f K at x = %.4f m\n",
        maximum(T_num), x[argmax(T_num)])
@printf("  peak temperature (analytical): %.4f K\n", maximum(T_exact))
@printf("  max |T_num - T_exact|        : %.3e K\n", max_err)

# Optional plot (requires `Plots` in the active environment):
#   using Plots
#   plot(x, T_num; label = "JFVTool", xlabel = "x [m]", ylabel = "T [K]", marker = :circle)
#   plot!(x, T_exact; label = "analytical")
