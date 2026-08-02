# ============================================================================
# Transient 1D diffusion, solved explicitly, against the analytical solution
# ============================================================================
#
#     dc/dt = div(D grad c),   c(0, t) = 1,   c(x, 0) = 0
#
# on a domain long enough to behave as semi-infinite, so that
#
#     c(x, t) = 1 - erf( x / (2 sqrt(D t)) ).
#
# Adapted from the FiPy 1D diffusion example:
# https://www.ctcms.nist.gov/fipy/examples/diffusion/index.html
#
# Run with:
#     julia --project=examples examples/tutorial/diffusion_explicit_1d.jl
# ============================================================================

using JFVTool, Plots, SpecialFunctions

function diffusion_explicit()
    # ---- domain ------------------------------------------------------------
    L  = 5.0    # domain length
    Nx = 100    # number of cells
    m  = createMesh1D(Nx, L)

    BC = createBC(m)          # all-Neumann by default
    BC.left.a  .= 0.0         # left: Dirichlet c = 1
    BC.left.b  .= 1.0
    BC.left.c  .= 1.0
    BC.right.a .= 0.0         # right: Dirichlet c = 0
    BC.right.b .= 1.0
    BC.right.c .= 0.0

    x = m.cellcenters.x

    # ---- coefficients ------------------------------------------------------
    D_val = 1.0
    alfa  = createCellVariable(m, 1.0)          # coefficient of the time derivative
    Dave  = createFaceVariable(m, D_val)        # diffusivity on the faces

    # ---- explicit time stepping -------------------------------------------
    c_old   = createCellVariable(m, 0.0, BC)    # initial condition
    c       = c_old
    dt      = 0.001                             # stable for this D and mesh
    final_t = 1.5

    for t = dt:dt:final_t
        # explicit update: the divergence of the flux at the old time level
        RHS = divergenceTerm(Dave * gradientTerm(c_old))
        c = solveExplicitPDE(c_old, dt, RHS, BC, alfa)
        c_old = c
    end

    c_analytical = 1.0 .- erf.(x ./ (2.0 * sqrt(D_val * final_t)))
    err = maximum(abs.(internalCells(c) .- c_analytical))
    println("explicit 1D diffusion, t = $final_t, Nx = $Nx")
    println("  max |c_num - c_exact| = ", round(err, digits = 5))

    plot(x, internalCells(c), label = "numerical", lw = 2)
    plot!(x, c_analytical, label = "analytical", lw = 2, ls = :dash)
    plot!(xlabel = "x", ylabel = "c", title = "explicit diffusion at t = $final_t")
end

diffusion_explicit()
