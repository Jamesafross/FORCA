# ForcaPlotsExt: figures for every command, loaded automatically when Plots.jl
# is (`using Plots` next to `using Forca`). Without Plots, results are still
# written as CSV files.
module ForcaPlotsExt

using Forca, Plots, Printf
import Forca: variable_index, mode_columns
using Forca.PrecompileTools: @compile_workload

const TYPE_COLORS = Dict(
    :hopf => :red,
    :turing => :blue,
    :turing_hopf => :purple,
    :real => :orange,
    :fold => :green,
    :short_wave => :gray,
    :local => :brown,
)

const PALETTE = (
    :black,
    :red,
    :blue,
    :purple,
    :orange,
    :green,
    :brown,
    :magenta,
    :cyan,
    :gray,
    :olive,
    :navy,
)

function __init__()
    return Forca.PLOTTER[] = (kind, data, path) -> draw(Val(kind), data, path)
end

draw(::Val{K}, data, path) where {K} = draw(K, data, path)

draw(kind::Symbol, data, path) = savefig(figure(Val(kind), data), path)

# The variables to draw of a field simulation: `d.vars` if given, else the first two record
# variables
_drawn(d) = hasproperty(d, :vars) ? d.vars : d.res.model.record[1:min(2, end)]

# Colours of a variable or quantity: the range the model file gives a quantity, else
# `limits`; colours that close up for an angle, whose ends -π and π are the same
function _colours(m, name, limits=:auto)
    q = Forca.find_quantity(m, name)
    isnothing(q) && return (; c=:inferno, clims=limits)
    return (;
        c=q.cyclic ? :twilight : :inferno, clims=isnothing(q.range) ? limits : q.range
    )
end
# Angles are drawn as points: a line would jump across the panel wherever they pass π
function _profile_style(m, name)
    q = Forca.find_quantity(m, name)
    return isnothing(q) || !q.cyclic ? (; lw=2) : (; seriestype=:scatter, ms=1.5, msw=0)
end

# Draw the frames of a GIF one after the other, with a progress bar
function _each_frame(draw_frame, frames)
    Forca.with_progress("GIF frame", length(frames)) do bar
        for (i, f) in enumerate(frames)
            draw_frame(f)
            Forca.advance!(bar, i)
        end
    end
end

include("ring.jl")
include("diagram.jl")
include("time_course.jl")
include("sheet.jl")
include("compare.jl")
include("branches.jl")
include("two_par.jl")
include("explore.jl")
include("space.jl")

# Compile the drawing code once, at install (see src/precompile.jl)
@compile_workload begin
    withenv("GKSwstype" => "100") do
        Forca.PLOTTER[] = (kind, data, path) -> draw(Val(kind), data, path)
        Forca.run_tiny_jobs([
            ("sim", "point", "field.settings.yaml"),
            ("sim", "space", "field.settings.yaml"),
            ("sim", "space", "field.settings.yaml", "field.dimension=2"),
            ("continue", "steady-state", "cycles.yaml"),
            ("continue", "all", "cycles.yaml"),
        ])
        Forca.PLOTTER[] = nothing
    end
end

end
