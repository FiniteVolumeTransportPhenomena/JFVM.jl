# Minimal plotting helpers shared by the JFVTool example notebooks.
#
# JFVTool itself does not depend on a plotting package: it discretizes and solves,
# and leaves visualization to you. These helpers cover the two cases the
# notebooks need (1D line plots and 2D maps) in ~40 lines of Plots.jl, so the
# notebooks can stay focused on the finite-volume workflow.
#
# Usage from a notebook or script:
#
#     using JFVTool, Plots
#     include("jfvtool_plots.jl")
#     plotcells(phi)

using JFVTool
using Plots

"""
    plotcells(phi::CellValue; kwargs...)

Plot the interior (non-ghost) values of a cell variable.

* 1D meshes give a line plot over the cell centres,
* Cartesian/cylindrical 2D meshes give a heat map over the cell centres,
* 2D radial meshes are drawn in the physical `(x, y)` plane.

Extra keyword arguments are forwarded to `Plots`.
"""
function plotcells(phi::CellValue; kwargs...)
    m = phi.domain
    z = internalCells(phi)
    if is_1d(m)
        return plot(m.cellcenters.x, z; legend = false, xlabel = "x", kwargs...)
    elseif m.coordinatesystem isa Radial2D
        return plotradial(phi; kwargs...)
    elseif is_2d(m)
        return heatmap(m.cellcenters.x, m.cellcenters.y, permutedims(z);
                       xlabel = "x", ylabel = "y", kwargs...)
    end
    error("plotcells supports 1D and 2D meshes; got $(m.coordinatesystem). " *
          "For 3D, plot a slice of `internalCells(phi)` yourself.")
end

"""
    plotradial(phi::CellValue; kwargs...)

Draw a `Radial2D` cell variable in the physical `(x, y)` plane, with the
r-direction along `m.cellcenters.x` and the θ-direction along `m.cellcenters.y`.
"""
function plotradial(phi::CellValue; kwargs...)
    m = phi.domain
    r = m.cellcenters.x
    θ = m.cellcenters.y
    x = r .* cos.(θ)'          # Nr × Nθ
    y = r .* sin.(θ)'
    scatter(vec(x), vec(y); marker_z = vec(internalCells(phi)),
            markershape = :rect, markerstrokewidth = 0, markersize = 2.5,
            legend = false, aspect_ratio = :equal, xlabel = "x", ylabel = "y",
            kwargs...)
end

"""
    plotslice(phi::CellValue, dim::Integer, index::Integer; kwargs...)

Heat map of one slice of a 3D cell variable: `dim` is the constant direction
(1 = x, 2 = y, 3 = z) and `index` the cell index along it.
"""
function plotslice(phi::CellValue, dim::Integer, index::Integer; kwargs...)
    m = phi.domain
    is_3d(m) || error("plotslice expects a 3D mesh; got $(m.coordinatesystem)")
    v = internalCells(phi)
    axes_labels = ("x", "y", "z")
    coords = (m.cellcenters.x, m.cellcenters.y, m.cellcenters.z)
    keep = filter(!=(dim), 1:3)
    z = dim == 1 ? v[index, :, :] : dim == 2 ? v[:, index, :] : v[:, :, index]
    heatmap(coords[keep[1]], coords[keep[2]], permutedims(z);
            xlabel = axes_labels[keep[1]], ylabel = axes_labels[keep[2]], kwargs...)
end
