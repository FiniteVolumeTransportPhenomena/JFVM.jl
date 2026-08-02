# ============================================================================
# Isothermal plug-flow reactor (PFR) with a first-order reaction
# ============================================================================
#
# A species A is carried by a fluid moving at constant velocity u through a
# tubular reactor of length L and consumed by a first-order reaction A -> P
# with rate constant k. At steady state, with no axial dispersion:
#
#     u dC/dx + k C = 0,      0 < x < L
#     C(0) = C_in            (Dirichlet inlet)
#     dC/dx|_{x=L} = 0       (outflow / zero-gradient, the default Neumann)
#
# In JFVTool form this is  div(u C) + k C = 0, assembled as
#     (M_conv + M_linear + M_bc) C = RHS_bc.
# Upwind convection is used because the problem is purely hyperbolic.
#
# Analytical solution and conversion:
#     C(x) = C_in exp(-k x / u),   X = 1 - exp(-k L / u) = 1 - exp(-Da)
# where Da = k L / u is the Damköhler number.
#
# Run with:
#     julia --project=. examples/cases/plug_flow_reactor.jl
# ============================================================================

using JFVTool
using Printf

# ---- physical parameters ---------------------------------------------------
L    = 1.0      # reactor length [m]
u    = 0.5      # superficial velocity [m/s]
krxn = 1.0      # first-order rate constant [1/s]
C_in = 1.0      # inlet concentration [mol/m³]
Da   = krxn * L / u

# ---- mesh and fields -------------------------------------------------------
Nx = 200
m  = createMesh1D(Nx, L)

BC = createBC(m)
# Inlet: Dirichlet C = C_in. Outlet keeps the default zero-gradient Neumann.
BC.left.a[:] .= 0.0; BC.left.b[:] .= 1.0; BC.left.c[:] .= C_in

u_face = createFaceVariable(m, u)            # advective velocity on faces
k_cell = createCellVariable(m, krxn)         # reaction-rate coefficient

# ---- assemble and solve ----------------------------------------------------
Mbc, RHSbc = boundaryConditionTerm(BC)
Mconv      = convectionUpwindTerm(u_face)    # upwind for stability
Mreac      = linearSourceTerm(k_cell)        # + k C term on the LHS

C = solveLinearPDE(m, Mconv + Mreac + Mbc, RHSbc)

# ---- compare with the analytical solution ----------------------------------
x       = m.cellcenters.x
C_num   = internalCells(C)
C_exact = C_in .* exp.(-krxn .* x ./ u)
max_err = maximum(abs.(C_num .- C_exact))

X_num   = 1.0 - C_num[end] / C_in
X_exact = 1.0 - exp(-Da)

@printf("Isothermal PFR, first-order reaction (Nx = %d, Da = %.2f)\n", Nx, Da)
@printf("  outlet conversion (numeric)   : %.4f\n", X_num)
@printf("  outlet conversion (analytical): %.4f\n", X_exact)
@printf("  max |C_num - C_exact|         : %.3e mol/m³\n", max_err)
@printf("  (upwind adds slight numerical dispersion; refine Nx to reduce it)\n")

# Optional plot (requires `Plots` in the active environment):
#   using Plots
#   plot(x, C_num; label = "JFVTool (upwind)", xlabel = "x [m]", ylabel = "C [mol/m³]")
#   plot!(x, C_exact; label = "analytical")
