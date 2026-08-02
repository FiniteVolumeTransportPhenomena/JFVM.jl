# ===============================
# Written by AAE
# TU Delft, Winter 2014
# simulkade.com
# ===============================

# =============================== SOLVERS ===================================
# Pluggable linear-solver strategy. The default reproduces the historical
# behavior (sparse LU via Julia's `\`). Additional strategies allow reusing a
# factorization across repeated solves (e.g. transient loops with a fixed
# matrix) or dispatching to the optional MUMPS backend.
abstract type AbstractLinearSolver end

"""
    DirectSolver()

Default backend: solve `M \\ RHS` directly (sparse LU). Behavior identical to
the historical solver.
"""
struct DirectSolver <: AbstractLinearSolver end

"""
    FactorizedSolver(M)
    FactorizedSolver(factorization)

Precompute and reuse a factorization of `M`. Pass the same `FactorizedSolver`
to repeated `solveLinearPDE`/`solveLinearPDE!` calls whose system matrix does
not change (only the right-hand side does) to avoid refactorizing each step.
When this solver is used, the matrix argument to `solveLinearPDE` is ignored.
"""
struct FactorizedSolver{F} <: AbstractLinearSolver
  factorization::F
end
FactorizedSolver(M::AbstractMatrix) = FactorizedSolver(lu(M))

"""
    MUMPSSolver()

Dispatch to the optional MUMPS backend. Requires `import MUMPS` before loading
JFVTool; otherwise an informative error is raised.
"""
struct MUMPSSolver <: AbstractLinearSolver end

# Core dispatch: return the raw solution vector for a given strategy.
_solve(::DirectSolver, M::AbstractMatrix, RHS::AbstractVector) = M \ RHS
_solve(s::FactorizedSolver, M::AbstractMatrix, RHS::AbstractVector) = s.factorization \ RHS
function _solve(::MUMPSSolver, M::AbstractMatrix, RHS::AbstractVector)
  isdefined(@__MODULE__, :mumps_solver) ||
    error("MUMPS needs to be installed and imported (import MUMPS) before loading JFVTool.")
  mumps_solver.solveMUMPS(M, RHS)
end

function solveLinearPDE(m::MeshStructure, M::AbstractMatrix, RHS::AbstractVector;
                        solver::AbstractLinearSolver = DirectSolver())
  N = m.dims
  x = _solve(solver, M, RHS)
  CellValue(m, reshape(x, tuple(N .+ 2...)))
end

function solveLinearPDE!(m::MeshStructure, M::AbstractMatrix, RHS::AbstractVector,
                         phi::CellValue; solver::AbstractLinearSolver = DirectSolver())
  N = m.dims
  x = _solve(solver, M, RHS)
  phi.value .= reshape(x, tuple(N .+ 2...))
  phi
end

function solvePDE(m::MeshStructure, M::AbstractMatrix, RHS::AbstractVector;
                  solver::AbstractLinearSolver = DirectSolver())
  solveLinearPDE(m, M, RHS; solver = solver)
end

function solveMUMPSLinearPDE(m::MeshStructure, M::AbstractMatrix, RHS::AbstractVector)
  solveLinearPDE(m, M, RHS; solver = MUMPSSolver())
end

function _internal_slice(phi_val, m::MeshStructure)
  N = m.dims
  cs = m.coordinatesystem
  if is_1d(cs)
    return @view phi_val[2:N[1]+1]
  elseif is_2d(cs)
    return @view phi_val[2:N[1]+1, 2:N[2]+1]
  else
    return @view phi_val[2:N[1]+1, 2:N[2]+1, 2:N[3]+1]
  end
end

function solveExplicitPDE(phi_old::CellValue, dt::Real, RHS::AbstractVector,
  BC::BoundaryCondition)
  N = phi_old.domain.dims
  phi_val=reshape(phi_old.value[:]+dt*RHS, tuple(N.+2...))
  phi_val = _internal_slice(phi_val, phi_old.domain)
  return createCellVariable(phi_old.domain, phi_val, BC)
end

function solveExplicitPDE(phi_old::CellValue, dt::Real, RHS::AbstractVector,
  BC::BoundaryCondition, alfa::CellValue)
  N = phi_old.domain.dims
  phi_val=reshape(phi_old.value[:]+dt*RHS./alfa.value[:], tuple(N.+2...))
  phi_val = _internal_slice(phi_val, phi_old.domain)
  return createCellVariable(phi_old.domain, phi_val, BC)
end

# =========================== Visualization =================================
# function visualizeCells(phi::CellValue; vmin::Real =0.0, vmax::Real = 0.0, cmap="viridis", shading = "gouraud")
# d=phi.domain.dimension
# if d==1 || d==1.5
#   x = [phi.domain.facecenters.x[1]; phi.domain.cellcenters.x; phi.domain.facecenters.x[end]]
#   phi = [0.5*(phi.value[1]+phi.value[2]); phi.value[2:end-1]; 0.5*(phi.value[end-1]+phi.value[end])]
#   plot(x, phi)
# elseif d==2 || d==2.5
#   x = [phi.domain.facecenters.x[1]; phi.domain.cellcenters.x; phi.domain.facecenters.x[end]]
#   y = [phi.domain.facecenters.y[1]; phi.domain.cellcenters.y; phi.domain.facecenters.y[end]]
#   phi0 = Base.copy(phi.value)
#   phi0[:,1] = 0.5*(phi0[:,1]+phi0[:,2])
#   phi0[1,:] = 0.5*(phi0[1,:]+phi0[2,:])
#   phi0[:,end] = 0.5*(phi0[:,end]+phi0[:,end-1])
#   phi0[end,:] = 0.5*(phi0[end,:]+phi0[end-1,:])
#   phi0[1,1] = phi0[1,2]
#   phi0[1,end] = phi0[1,end-1]
#   phi0[end,1] = phi0[end,2]
#   phi0[end,end] = phi0[end,end-1]
#   if vmin == 0.0 && vmax == 0.0
#       vmin = minimum(phi0)
#       vmax = maximum(phi0)
#   end
#   pcolormesh(x, y, phi0', vmin = vmin, vmax = vmax, cmap = cmap, shading = shading)
# elseif d==2.8
#   x = [phi.domain.facecenters.x[1]; phi.domain.cellcenters.x; phi.domain.facecenters.x[end]]
#   y = [phi.domain.facecenters.y[1]; phi.domain.cellcenters.y; phi.domain.facecenters.y[end]]
#   phi0 = Base.copy(phi.value)
#   phi0[:,1] = 0.5*(phi0[:,1]+phi0[:,2])
#   phi0[1,:] = 0.5*(phi0[1,:]+phi0[2,:])
#   phi0[:,end] = 0.5*(phi0[:,end]+phi0[:,end-1])
#   phi0[end,:] = 0.5*(phi0[end,:]+phi0[end-1,:])
#   phi0[1,1] = phi0[1,2]
#   phi0[1,end] = phi0[1,end-1]
#   phi0[end,1] = phi0[end,2]
#   phi0[end,end] = phi0[end,end-1]
#   subplot(111, polar="true")
#   pcolor(y, x, phi0)
# elseif d==3
#     Nx = phi.domain.dims[1]
#     Ny = phi.domain.dims[2]
#     Nz = phi.domain.dims[3]
#     x=[phi.domain.facecenters.x[1]; phi.domain.cellcenters.x; phi.domain.facecenters.x[end]]
#     y=zeros(1,Ny+2)
#     y[:]=[phi.domain.facecenters.y[1]; phi.domain.cellcenters.y; phi.domain.facecenters.y[end]]
#     z=zeros(1,1,Nz+2)
#     z[:]=[phi.domain.facecenters.z[1]; phi.domain.cellcenters.z; phi.domain.facecenters.z[end]]

#     phi0 = Base.copy(phi.value)
#     phi0[:,1,:]=0.5*(phi0[:,1,:]+phi0[:,2,:])
#     phi0[:,end,:]=0.5*(phi0[:,end-1,:]+phi0[:,end,:])
#     phi0[:,:,1]=0.5*(phi0[:,:,1]+phi0[:,:,1])
#     phi0[:,:,end]=0.5*(phi0[:,:,end-1]+phi0[:,:,end])
#     phi0[1,:,:]=0.5*(phi0[1,:,:]+phi0[2,:,:])
#     phi0[end,:,:]=0.5*(phi0[end-1,:,:]+phi0[end,:,:])

#     vmin = minimum(phi0)
#     vmax = maximum(phi0)
#     mynormalize = a -> (a .- vmin)./(vmax-vmin)

#     a=ones(Nx+2,Ny+2,Nz+2)
#     X = x.*a
#     Y = y.*a
#     Z = z.*a

#     fig = figure()
#     ax = fig[:add_subplot](111, projection = "3d")
#     # r = linspace(1.25, 1.25, 50)
#     # p = linspace(0, 2π, 50)
#     # R = repeat(r, 1, 50)
#     # P = repeat(p', 50, 1)
#     # Zc = rand(50, 50) # (P.^2-1).^2
#     # Z = repeat(linspace(0, 2, 50), 1, 50)
#     # X, Y = R.*cos.(P), R.*sin.(P)
#     ax[:plot_surface](X[1,:,:], Y[1,:,:], Z[1,:,:], facecolors=PyPlot.cm[:viridis](mynormalize(phi0[1,:,:])), alpha=0.8)
#     ax[:plot_surface](X[end,:,:], Y[end,:,:], Z[end,:,:], facecolors=PyPlot.cm[:viridis](mynormalize(phi0[end,:,:])), alpha=0.8)
#     ax[:plot_surface](X[:,1,:], Y[:,1,:], Z[:,1,:], facecolors=PyPlot.cm[:viridis](mynormalize(phi0[:,1,:])), alpha=0.8)
#     ax[:plot_surface](X[:,end,:], Y[:,end,:], Z[:,end,:], facecolors=PyPlot.cm[:viridis](mynormalize(phi0[:,end,:])), alpha=0.8)
#     ax[:plot_surface](X[:,:,1], Y[:,:,1], Z[:,:,1], facecolors=PyPlot.cm[:viridis](mynormalize(phi0[:,:,1])), alpha=0.8)
#     ax[:plot_surface](X[:,:,end], Y[:,:,end], Z[:,:,end], facecolors=PyPlot.cm[:viridis](mynormalize(phi0[:,:,end])), alpha=0.8)
#   # s=mayavis.pipeline[:scalar_field](X,Y,Z,phi0)
#   #
#   # mayavis.pipeline[:image_plane_widget](s, plane_orientation="x_axes", slice_index=0, vmin=vmin, vmax=vmax)
#   # mayavis.pipeline[:image_plane_widget](s, plane_orientation="y_axes", slice_index=0, vmin=vmin, vmax=vmax)
#   # mayavis.pipeline[:image_plane_widget](s, plane_orientation="z_axes", slice_index=0, vmin=vmin, vmax=vmax)
#   # mayavis.pipeline[:image_plane_widget](s, plane_orientation="z_axes", slice_index=floor(Integer,Nz/2.0), vmin=vmin, vmax=vmax)
#   # mayavis.outline()

# #   # 6 surfaces
# #   # surfaces 1,2 (x=x[1], x=x[end])
# #   Y=repeat(y,1,Nz)
# #   Z=repeat(z,1,Ny)
# #   mayavis.mesh(x[1]*ones(Ny,Nz),Y,Z',scalars=squeeze(phi.value[2,2:end-1,2:end-1],1), vmin=vmin, vmax=vmax, opacity=0.8)
# #   mayavis.mesh(x[end]*ones(Ny,Nz),Y,Z',scalars=squeeze(phi.value[end-1,2:end-1,2:end-1],1), vmin=vmin, vmax=vmax, opacity=0.8)
# #
# #   # surfaces 3,4 (y=y[1], y=y[end]
# #   X = repeat(x,1,Nz)
# #   Z = repeat(z,1,Nx)
# #   mayavis.mesh(X,y[1]*ones(Nx,Nz),Z',scalars=squeeze(phi.value[2:end-1,2,2:end-1],2), vmin=vmin, vmax=vmax, opacity=0.8)
# #   mayavis.mesh(X,y[end]*ones(Nx,Nz),Z',scalars=squeeze(phi.value[2:end-1,end-1,2:end-1],2), vmin=vmin, vmax=vmax, opacity=0.8)
# #   mayavis.axes()
# #
# #   # surfaces 5,6 (z=z[1], z=z[end]
# #   X = repeat(x,1,Ny)
# #   Y = repeat(y,1,Nx)
# #   mayavis.mesh(X,Y',z[1]*ones(Nx,Ny),scalars=phi.value[2:end-1,2:end-1,2], vmin=vmin, vmax=vmax, opacity=0.8)
# #   mayavis.mesh(X,Y',z[end]*ones(Nx,Ny),scalars=phi.value[2:end-1,2:end-1,end-1], vmin=vmin, vmax=vmax, opacity=0.8)

#   # mayavis.colorbar()
#   # mayavis.axes()
#   # mshot= mayavis.screenshot()
#   # mayavis.show()
#   # return mshot

# elseif d==3.2
#   Nx = phi.domain.dims[1]
#   Ny = phi.domain.dims[2]
#   Nz = phi.domain.dims[3]
#   r=[phi.domain.facecenters.x[1]; phi.domain.cellcenters.x; phi.domain.facecenters.x[end]]
#   theta = zeros(1,Ny+2)
#   theta[:]=[phi.domain.facecenters.y[1]; phi.domain.cellcenters.y; phi.domain.facecenters.y[end]]
#   z=zeros(1,1,Nz+2)
#   z[:]=[phi.domain.facecenters.z[1]; phi.domain.cellcenters.z; phi.domain.facecenters.z[end]]
#   a=ones(Nx+2,Ny+2,Nz+2)
#   R=r.*a
#   TH = theta.*a
#   Z = z.*a

#   X=R.*cos(TH)
#   Y=R.*sin(TH)

#   phi0 = Base.copy(phi.value)
#   phi0[:,1,:]=0.5*(phi0[:,1,:]+phi0[:,2,:])
#   phi0[:,end,:]=0.5*(phi0[:,end-1,:]+phi0[:,end,:])
#   phi0[:,:,1]=0.5*(phi0[:,:,1]+phi0[:,:,1])
#   phi0[:,:,end]=0.5*(phi0[:,:,end-1]+phi0[:,:,end])
#   phi0[1,:,:]=0.5*(phi0[1,:,:]+phi0[2,:,:])
#   phi0[end,:,:]=0.5*(phi0[end-1,:,:]+phi0[end,:,:])

#   vmin = minimum(phi0)
#   vmax = maximum(phi0)
#   # 6 surfaces
#   # surfaces 1,2 (x=x[1], x=x[end])
#   mayavis.mesh(squeeze(X[floor(Integer,Nx/2.0),:,:],1),squeeze(Y[floor(Integer,Nx/2.0),:,:],1),squeeze(Z[floor(Integer,Nx/2.0),:,:],1),
#     scalars=squeeze(phi0[floor(Integer,Nx/2.0)+1,:,:],1), vmin=vmin, vmax=vmax, opacity=0.8)
#   mayavis.mesh(squeeze(X[Nx,:,:],1),squeeze(Y[Nx,:,:],1),squeeze(Z[Nx,:,:],1),
#     scalars=squeeze(phi0[Nx+2,:,:],1), vmin=vmin, vmax=vmax, opacity=0.8)

#   # surfaces 3,4 (y=y[1], y=y[end]
#   mayavis.mesh(squeeze(X[:,floor(Integer,Ny/2.0),:],2),squeeze(Y[:,floor(Integer,Ny/2.0),:],2),squeeze(Z[:,floor(Integer,Ny/2.0),:],2),
#     scalars=squeeze(phi0[:,floor(Integer,Ny/2.0)+1,:],2), vmin=vmin, vmax=vmax, opacity=0.8)
#   mayavis.mesh(squeeze(X[:,Ny,:],2),squeeze(Y[:,Ny,:],2),squeeze(Z[:,Ny,:],2),
#     scalars=squeeze(phi0[:,Ny+2,:],2), vmin=vmin, vmax=vmax, opacity=0.8)

#   # surfaces 5,6 (z=z[1], z=z[end]
#   mayavis.mesh(X[:,:,floor(Integer,Nz/2.0)],Y[:,:,floor(Integer,Nz/2.0)],Z[:,:,floor(Integer,Nz/2.0)],
#     scalars=phi0[:,:,floor(Integer,Nz/2.0)+1], vmin=vmin, vmax=vmax, opacity=0.8)
#   mayavis.mesh(X[:,:,Nz],Y[:,:,Nz],Z[:,:,Nz],
#     scalars=phi0[:,:,Nz+1], vmin=vmin, vmax=vmax, opacity=0.8)
#   mayavis.colorbar()
#   mayavis.axes()
#   mshot=mayavis.screenshot()
#   mayavis.show()
#   return mshot
# end
# end

# ########################## Visualize Vectors #####################
# function visualizeCellVectors(phi::CellVector)
# d=phi.domain.dimension
# if d==1 || d==1.5
#   println("Vector visualization works only in 2D and 3D")
# elseif d==2 || d==2.5
#   x = phi.domain.cellcenters.x
#   y = phi.domain.cellcenters.y
#   quiver(repeat(x, 1, length(y)), repeat(y', length(x), 1), phi.xvalue, phi.yvalue)
# elseif d==2.8
#   x = phi.domain.cellcenters.x
#   y = phi.domain.cellcenters.y'
#   subplot(111, polar="true")
#   quiver(repeat(y, length(x), 1), repeat(x, 1, length(y)),
#   phi.xvalue.*cos(y)-phi.yvalue.*sin(y), phi.xvalue.*sin(y)+phi.yvalue.*cos(y))
# elseif d==3
#   Nx = phi.domain.dims[1]
#   Ny = phi.domain.dims[2]
#   Nz = phi.domain.dims[3]
#   x=phi.domain.cellcenters.x
#   y=zeros(1,Ny)
#   y[:]=phi.domain.cellcenters.y
#   z=zeros(1,1,Nz)
#   z[:]=phi.domain.cellcenters.z

#   #vmin = minimum(phi.xvalue)
#   #vmax = maximum(phi0)

#   a=ones(Nx,Ny,Nz)
#   X = x.*a
#   Y = y.*a
#   Z = z.*a

#   mayavis.quiver3d(X,Y,Z, phi.xvalue, phi.yvalue, phi.zvalue)
#   mayavis.outline()

# #   # 6 surfaces
# #   # surfaces 1,2 (x=x[1], x=x[end])
# #   Y=repeat(y,1,Nz)
# #   Z=repeat(z,1,Ny)
# #   mayavis.mesh(x[1]*ones(Ny,Nz),Y,Z',scalars=squeeze(phi.value[2,2:end-1,2:end-1],1), vmin=vmin, vmax=vmax, opacity=0.8)
# #   mayavis.mesh(x[end]*ones(Ny,Nz),Y,Z',scalars=squeeze(phi.value[end-1,2:end-1,2:end-1],1), vmin=vmin, vmax=vmax, opacity=0.8)
# #
# #   # surfaces 3,4 (y=y[1], y=y[end]
# #   X = repeat(x,1,Nz)
# #   Z = repeat(z,1,Nx)
# #   mayavis.mesh(X,y[1]*ones(Nx,Nz),Z',scalars=squeeze(phi.value[2:end-1,2,2:end-1],2), vmin=vmin, vmax=vmax, opacity=0.8)
# #   mayavis.mesh(X,y[end]*ones(Nx,Nz),Z',scalars=squeeze(phi.value[2:end-1,end-1,2:end-1],2), vmin=vmin, vmax=vmax, opacity=0.8)
# #   mayavis.axes()
# #
# #   # surfaces 5,6 (z=z[1], z=z[end]
# #   X = repeat(x,1,Ny)
# #   Y = repeat(y,1,Nx)
# #   mayavis.mesh(X,Y',z[1]*ones(Nx,Ny),scalars=phi.value[2:end-1,2:end-1,2], vmin=vmin, vmax=vmax, opacity=0.8)
# #   mayavis.mesh(X,Y',z[end]*ones(Nx,Ny),scalars=phi.value[2:end-1,2:end-1,end-1], vmin=vmin, vmax=vmax, opacity=0.8)

#   mayavis.colorbar()
#   mayavis.axes()
#   mshot= mayavis.screenshot()
#   mayavis.show()
#   return mshot

# elseif d==3.2
#   Nx = phi.domain.dims[1]
#   Ny = phi.domain.dims[2]
#   Nz = phi.domain.dims[3]
#   r=phi.domain.cellcenters.x
#   theta = zeros(1,Ny)
#   theta[:]=phi.domain.cellcenters.y
#   z=zeros(1,1,Nz)
#   z[:]=phi.domain.cellcenters.z
#   a=ones(Nx,Ny,Nz)
#   R=r.*a
#   TH = theta.*a
#   Z = z.*a

#   X=R.*cos(TH)
#   Y=R.*sin(TH)

#   #vmin = minimum(phi0)
#   #vmax = maximum(phi0)
#   # 6 surfaces
#   # surfaces 1,2 (x=x[1], x=x[end])
#   mayavis.quiver3d(X,Y,Z, phi.xvalue.*cos(TH)-phi.yvalue.*sin(TH),
#   phi.xvalue.*sin(TH)+phi.yvalue.*cos(TH), phi.zvalue)
#   mayavis.colorbar()
#   mayavis.axes()
#   mshot=mayavis.screenshot()
#   mayavis.show()
#   return mshot
# end
# end
