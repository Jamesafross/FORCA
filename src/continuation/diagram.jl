# diagram.jl
# XPP/AUTO-style bifurcation diagrams, drawn from the CSV files that
# `make continue` saves, so they can be redrawn in seconds (`make diagram`)
# with another variable, range or style, without recomputing anything.
#
#   1-parameter panel: steady states (stable: thick solid, unstable: thin
#   dashed), limit cycles as their max and min over the orbit (stable:
#   filled circles, unstable: open circles, from the Floquet multipliers),
#   labelled special points (HB, LP, BP; LPC, PD, NS on cycles)
#   2-parameter panel: fold (LP) and Hopf (HB) curves, curves from codim-2
#   points, labelled codim-2 points (BT, CP, GH, ZH, HH)

"""
    read_table(path)

Read a CSV file written by Forca into `(header, rows)`: column names and a
vector of rows (vectors of strings). Returns `nothing` if the file does not
exist.
"""
function read_table(path::AbstractString)
    isfile(path) || return nothing
    lines = filter(!isempty, strip.(readlines(path)))
    isempty(lines) && return nothing
    return (
        header=String.(split(lines[1], ',')),
        rows=[String.(split(l, ',')) for l in lines[2:end]],
    )
end

function _column(t, name::Union{Symbol,AbstractString}; parse_as=Float64)
    j = findfirst(==(String(name)), t.header)
    isnothing(j) && error("Column '$name' not found (columns: $(join(t.header, ", ")))")
    return if parse_as === String
        [r[j] for r in t.rows]
    elseif parse_as === Bool
        [r[j] == "true" for r in t.rows]
    else
        [parse(Float64, r[j]) for r in t.rows]
    end
end

"""
    read_diagram(dir)

Read the continuation results saved by [`save_continuation`](@ref) in `dir`.
Returns a NamedTuple with `param1`, `param2` (or `nothing`), the record
variables `variables`, and the tables `equilibria`, `special_points`,
`periodic_orbits`, `orbit_points`, `codim2_curves`, `codim2_points` (each
`nothing` when absent).
"""
function read_diagram(dir)
    eq = read_table(joinpath(dir, "equilibria.csv"))
    isnothing(eq) && error(
        "No continuation results in $dir: run `make continue` with the same PARAMS / SET first",
    )
    param1 = eq.header[2]
    variables = eq.header[3:(end - 1)]
    c2 = read_table(joinpath(dir, "codim2_curves.csv"))
    return (;
        dir,
        param1,
        param2=isnothing(c2) ? nothing : c2.header[4],
        variables,
        equilibria=eq,
        special_points=read_table(joinpath(dir, "special_points.csv")),
        periodic_orbits=read_table(joinpath(dir, "periodic_orbits.csv")),
        orbit_points=read_table(joinpath(dir, "orbit_points.csv")),
        codim2_curves=c2,
        codim2_points=read_table(joinpath(dir, "codim2_points.csv")),
    )
end

"""
    DiagramSettings

Options of the XPP-style diagram, from the `diagram` section:

- `y`: variable on the vertical axis of the 1-parameter panel (default: the
  first record variable)
- `orbits = "maxmin"`: draw limit cycles by their max and min, or
  `"amplitude"` for max − min, or `"none"`
- `panels = "both"`: `"1"` (1-parameter only), `"2"` (2-parameter only) or `"both"`
- `xlims`, `ylims`: axis limits of the 1-parameter panel (default: automatic)
- `xlims2`, `ylims2`: axis limits of the 2-parameter panel (default: `range1`, `range2`)
- `colors = "xpp"`: the colours: `"xpp"`, `"forca"` or `"colour-blind"`
- `labels = true`: label special points (HB, LP, BP, LPC, PD, NS; BT, CP, GH, ZH, HH)
- `format = "png"`: file format: png, pdf or svg
"""
Base.@kwdef struct DiagramSettings
    y::Union{String,Nothing} = nothing
    orbits::String = "maxmin"
    panels::String = "both"
    xlims::Union{Tuple{Float64,Float64},Nothing} = nothing
    ylims::Union{Tuple{Float64,Float64},Nothing} = nothing
    xlims2::Union{Tuple{Float64,Float64},Nothing} = nothing
    ylims2::Union{Tuple{Float64,Float64},Nothing} = nothing
    colors::NamedTuple = DIAGRAM_COLORS["xpp"]
    labels::Bool = true
    format::String = "png"
end

_lims(v) = isnothing(v) ? nothing : (Float64(v[1]), Float64(v[2]))

"""
Build [`DiagramSettings`](@ref) from the `diagram` section (and default 2-parameter limits
from `continuation`).
"""
function diagram_settings(cfg::AbstractDict)
    d = _section(cfg, "diagram")
    c = _section(cfg, "continuation")
    orbits = String(get(d, "orbits", "maxmin"))
    orbits in ("maxmin", "amplitude", "none") || error(
        "diagram.orbits must be \"maxmin\", \"amplitude\" or \"none\", got \"$orbits\""
    )
    panels = string(get(d, "panels", "both"))
    panels in ("1", "2", "both") ||
        error("diagram.panels must be \"1\", \"2\" or \"both\", got \"$panels\"")
    fmt = String(get(d, "format", "png"))
    fmt in ("png", "pdf", "svg") ||
        error("diagram.format must be png, pdf or svg, got \"$fmt\"")
    return DiagramSettings(;
        y=haskey(d, "y") ? String(d["y"]) : nothing,
        orbits,
        panels,
        xlims=_lims(get(d, "xlims", nothing)),
        ylims=_lims(get(d, "ylims", nothing)),
        xlims2=_lims(get(d, "xlims2", get(c, "range1", nothing))),
        ylims2=_lims(get(d, "ylims2", get(c, "range2", nothing))),
        colors=diagram_colors(cfg),
        labels=Bool(get(d, "labels", true)),
        format=fmt,
    )
end

"Short XPP/AUTO-style labels of special points."
const POINT_LABELS = Dict(
    "hopf" => "HB",
    "fold" => "LP",
    "bp" => "BP",
    "pd" => "PD",
    "ns" => "NS",
    "bt" => "BT",
    "cusp" => "CP",
    "gh" => "GH",
    "zh" => "ZH",
    "hh" => "HH",
)
point_label(t) = get(POINT_LABELS, String(t), t == "fold_po" ? "LPC" : uppercase(String(t)))

"""
    diagram_data(dir, s::DiagramSettings)

Everything the diagram shows, ready to draw: equilibrium segments split by
stability, orbit points split by stability (max / min or amplitude), special
points with labels, and 2-parameter curves and points.
"""
function diagram_data(dir, s::DiagramSettings)
    D = read_diagram(dir)
    y = something(s.y, D.variables[1])
    y in D.variables || error(
        "diagram.y = \"$y\" is not a recorded variable; recorded: $(join(D.variables, ", ")) (set `record:` in the model file)",
    )
    # equilibria: runs of equal stability, each extended to the next point so lines join up
    eq = D.equilibria
    br, x, v, st = _column(eq, "branch"),
    _column(eq, D.param1), _column(eq, y),
    _column(eq, "stable"; parse_as=Bool)
    segments = NamedTuple[]
    i = 1
    while i <= length(x)
        j = i
        while j < length(x) && br[j + 1] == br[i] && st[j + 1] == st[i]
            j += 1
        end
        stop = (j < length(x) && br[j + 1] == br[i]) ? j + 1 : j
        push!(segments, (x=x[i:stop], y=v[i:stop], stable=st[i]))
        i = j + 1
    end
    points = NamedTuple[]
    sp = D.special_points
    if !isnothing(sp) && !isempty(sp.rows)
        for (t, px, py) in
            zip(_column(sp, "type"; parse_as=String), _column(sp, D.param1), _column(sp, y))
            push!(points, (x=px, y=py, label=point_label(t), kind=t))
        end
    end
    orbits = NamedTuple[]
    po = D.periodic_orbits
    if s.orbits != "none" && !isnothing(po) && !isempty(po.rows)
        px, ymax, ymin = _column(po, D.param1),
        _column(po, "$(y)_max"),
        _column(po, "$(y)_min")
        pst = _column(po, "stable"; parse_as=Bool)
        if s.orbits == "maxmin"
            push!(orbits, (x=vcat(px, px), y=vcat(ymax, ymin), stable=vcat(pst, pst)))
        else
            push!(orbits, (x=px, y=ymax .- ymin, stable=pst))
        end
        op = D.orbit_points
        if !isnothing(op) && !isempty(op.rows)
            for (t, ox, omax, omin) in zip(
                _column(op, "type"; parse_as=String),
                _column(op, D.param1),
                _column(op, "$(y)_max"),
                _column(op, "$(y)_min"),
            )
                if t == "fold"
                    t = "fold_po"
                end
                push!(
                    points,
                    (
                        x=ox,
                        y=s.orbits == "maxmin" ? omax : omax - omin,
                        label=point_label(t),
                        kind=t,
                    ),
                )
            end
        end
    end
    curves = NamedTuple[]
    # there is a second parameter when there are curves in two
    c2, param2 = D.codim2_curves, D.param2
    if !isnothing(c2) && !isnothing(param2) && !isempty(c2.rows)
        kind, cid = _column(c2, "kind"; parse_as=String), _column(c2, "curve")
        cx, cy = _column(c2, D.param1), _column(c2, param2)
        for key in unique(zip(kind, cid))
            idx = findall(i -> (kind[i], cid[i]) == key, eachindex(kind))
            push!(curves, (kind=key[1], x=cx[idx], y=cy[idx]))
        end
    end
    points2 = NamedTuple[]
    cp = D.codim2_points
    if !isnothing(cp) && !isnothing(param2) && !isempty(cp.rows)
        for (t, px, py) in zip(
            _column(cp, "type"; parse_as=String), _column(cp, D.param1), _column(cp, param2)
        )
            push!(points2, (x=px, y=py, label=point_label(t)))
        end
    end
    return (;
        param1=D.param1,
        param2=D.param2,
        y,
        segments,
        orbits,
        points,
        curves,
        points2,
        settings=s,
    )
end

"""
    draw_diagram(cfg, dir = results_dir(cfg, "continuation"))

Draw the XPP-style diagram from the continuation results in `dir` and save
it as `diagram.<format>` there (needs Plots). Returns the file path, or
`nothing` without Plots.
"""
function draw_diagram(cfg::AbstractDict, dir=results_dir(cfg, "continuation"))
    s = diagram_settings(cfg)
    data = diagram_data(dir, s)
    return save_plot(:diagram, data, joinpath(dir, "diagram." * s.format))
end

"""
    run_diagram(cfg)

`make diagram`: redraw the bifurcation diagram of the last `make continue`
with the same PARAMS / SET (results/<name>/continuation/), with the
`diagram` options (see [`DiagramSettings`](@ref)), e.g.
`make diagram SET="diagram.y=x diagram.orbits=amplitude"`. Options in the
`diagram` section never change the results folder, so they can be varied freely.
"""
function run_diagram(cfg::AbstractDict)
    dir = joinpath(dirname(results_dir(cfg, "continuation")), "continuation")
    isfile(joinpath(dir, "equilibria.csv")) || error(
        "No continuation results in $dir: run `make continue` with the same PARAMS and SET first",
    )
    isnothing(PLOTTER[]) && error(
        "make diagram needs Plots: run `make setup`, or `using Plots` before calling it"
    )
    path = draw_diagram(cfg, dir)
    println("Saved ", path)
    return path
end
