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

# Animated GIF of a field simulation: the variables `d.vars` along the ring,
# one frame per saved time (thinned to at most `frames`), fixed axes, with a
# space-time map whose marker shows the current time
function draw(::Val{:spacetime_gif}, d, path)
    res, m = d.res, d.res.model
    g, N, t = res.g, res.g.N, res.sol.t
    vars = _drawn(d)
    idx = [Forca.field_index(m, r) for r in vars]
    # N × nt each
    X = [reduce(hcat, [y[((i - 1) * N + 1):(i * N)] for y in res.sol.u]) for i in idx]
    lims = [_colours(m, r, (minimum(x), maximum(x))).clims for (r, x) in zip(vars, X)]
    pad(l) =
        if l[2] > l[1]
            (l[1] - 0.05(l[2] - l[1]), l[2] + 0.05(l[2] - l[1]))
        else
            (l[1] - 1e-6, l[2] + 1e-6)
        end
    frames = unique(round.(Int, range(1, length(t); length=min(d.frames, length(t)))))
    ring = get(res, :boundary, "periodic") == "periodic"
    xc = ring ? vcat(g.x, g.L) : g.x                 # close the ring
    anim = Animation()
    _each_frame(frames) do f
        panels = Any[]
        for (j, r) in enumerate(vars)
            push!(
                panels,
                plot(
                    xc,
                    ring ? vcat(X[j][:, f], X[j][1, f]) : X[j][:, f];
                    xlabel="x",
                    ylabel=string(r),
                    label="",
                    ylims=pad(lims[j]),
                    color=j == 1 ? :black : :red,
                    _profile_style(m, r)...,
                    title=j == 1 ? @sprintf("t = %.1f", t[f]) : "",
                ),
            )
        end
        hm = heatmap(
            g.x,
            t,
            X[1]';
            xlabel="x",
            ylabel="t",
            title="$(vars[1])(x, t)",
            colorbar=false,
            _colours(m, vars[1])...,
        )
        hline!(hm, [t[f]]; color=:white, lw=2, label="")
        push!(panels, hm)
        return frame(
            anim,
            plot(
                panels...;
                layout=(1, length(panels)),
                size=(420 * length(panels), 360),
                plot_title=d.title,
                plot_titlefontsize=9,
                margin=4Plots.mm,
            ),
        )
    end
    gif(anim, path; fps=d.fps, show_msg=false)
    return path
end

# XPP/AUTO-style bifurcation diagram (data from Forca.diagram_data):
#   steady states: stable thick solid, unstable thin dashed
#   limit cycles: max and min (or amplitude), stable filled circles, unstable open circles
#   2-parameter panel: LP (fold) curves, HB (Hopf) curves, curves from codim-2 points
const EQ_COLOR, PO_STABLE, PO_UNSTABLE = :black, :green3, :royalblue
const POINT_COLORS = Dict(
    "hopf" => :red,
    "fold" => :darkorange,
    "bp" => :purple,
    "fold_po" => :darkorange,
    "pd" => :magenta,
    "ns" => :brown,
)

# Draw labelled special points inside the current axis limits. Annotations are not clipped
# by Plots, so points outside the limits are skipped, and a label is dropped when another
# label already sits within 3% of the axis span (earlier points, steady-state ones first,
# win).
function _draw_points!(pl, points, labels; colors, ms)
    (x0, x1), (y0, y1) = Plots.xlims(pl), Plots.ylims(pl)
    dx, dy = 0.03 * (x1 - x0), 0.03 * (y1 - y0)
    placed = Tuple{String,Float64,Float64}[]
    inside = filter(q -> x0 <= q.x <= x1 && y0 <= q.y <= y1, points)
    for q in Iterators.reverse(inside)   # earlier points drawn on top
        scatter!(pl, [q.x], [q.y]; ms=ms, color=colors(q), msw=0, label="")
    end
    labels || return pl
    for q in inside
        any(p -> abs(p[2] - q.x) < dx && abs(p[3] - q.y) < dy, placed) && continue
        push!(placed, (q.label, q.x, q.y))
        annotate!(pl, q.x, q.y, text(" " * q.label, 8, :left, :bottom))
    end
    return pl
end

function figure(::Val{:diagram}, d)
    s = d.settings
    panels = Any[]
    if s.panels in ("1", "both")
        ylab = s.orbits == "amplitude" ? "$(d.y)   (cycles: max − min)" : d.y
        pl = plot(;
            xlabel=d.param1,
            ylabel=ylab,
            legend=:outerright,
            framestyle=:box,
            grid=false,
            title="Bifurcation diagram",
        )
        for (i, seg) in enumerate(d.segments)
            plot!(
                pl,
                seg.x,
                seg.y;
                color=EQ_COLOR,
                lw=seg.stable ? 2.5 : 1.0,
                ls=seg.stable ? :solid : :dash,
                label="",
            )
        end
        any(seg -> seg.stable, d.segments) &&
            plot!(pl, [NaN], [NaN]; color=EQ_COLOR, lw=2.5, label="stable steady state")
        any(seg -> !seg.stable, d.segments) && plot!(
            pl,
            [NaN],
            [NaN];
            color=EQ_COLOR,
            lw=1.0,
            ls=:dash,
            label="unstable steady state",
        )
        for o in d.orbits
            st = o.stable
            any(st) && scatter!(
                pl,
                o.x[st],
                o.y[st];
                ms=2.5,
                msw=0,
                color=PO_STABLE,
                label="stable limit cycle",
            )
            any(.!st) && scatter!(
                pl,
                o.x[.!st],
                o.y[.!st];
                ms=2.5,
                msw=0.8,
                mc=:white,
                msc=PO_UNSTABLE,
                label="unstable limit cycle",
            )
        end
        isnothing(s.xlims) || xlims!(pl, s.xlims...)
        isnothing(s.ylims) || ylims!(pl, s.ylims...)
        _draw_points!(
            pl, d.points, s.labels; colors=q -> get(POINT_COLORS, q.kind, :black), ms=5
        )
        push!(panels, pl)
    end
    if s.panels in ("2", "both") && !isnothing(d.param2)
        pl2 = plot(;
            xlabel=d.param1,
            ylabel=d.param2,
            legend=:outerright,
            framestyle=:box,
            grid=false,
            title="Two-parameter diagram",
        )
        seen = Set{String}()
        for c in d.curves
            col, ls, lab = if c.kind == "fold"
                (:darkorange, :solid, "LP (fold)")
            elseif c.kind == "hopf"
                (:red, :solid, "HB (Hopf)")
            else
                (:purple, :dash, "from codim-2 point")
            end
            plot!(pl2, c.x, c.y; color=col, ls=ls, lw=1.8, label=lab in seen ? "" : lab)
            push!(seen, lab)
        end
        isnothing(s.xlims2) || xlims!(pl2, s.xlims2...)
        isnothing(s.ylims2) || ylims!(pl2, s.ylims2...)
        _draw_points!(pl2, d.points2, s.labels; colors=q -> :black, ms=4)
        push!(panels, pl2)
    end
    isempty(panels) && return plot(; framestyle=:none, title="nothing to draw")
    return plot(
        panels...;
        layout=(1, length(panels)),
        size=(720 * length(panels), 480),
        margin=6Plots.mm,
    )
end

# Point-model time series
function figure(::Val{:timeseries}, d)
    m, sol = d.model, d.sol
    t = sol.t
    w = findall(>=(t[end] - d.t_plot), t)
    rec = m.record
    idx = [variable_index(m, r) for r in rec]
    whole = length(w) == length(t)      # the window is the whole run: one panel shows both
    panels = Any[plot(
        t[w],
        reduce(hcat, [sol[i, w] for i in idx]);
        label=permutedims(string.(rec)),
        xlabel="t",
        title=whole ? "whole run" : "final $(d.t_plot) time units",
    )]
    length(idx) >= 2 && push!(
        panels,
        plot(
            sol[idx[1], w],
            sol[idx[2], w];
            xlabel=string(rec[1]),
            ylabel=string(rec[2]),
            label="",
            title="phase plane",
        ),
    )
    whole || push!(
        panels,
        plot(
            t,
            sol[idx[1], :];
            xlabel="t",
            ylabel=string(rec[1]),
            label="",
            title="whole run",
        ),
    )
    n = length(panels)
    return plot(
        panels...; layout=(1, n), size=(n == 1 ? 700 : 467 * n, 400), margin=5Plots.mm
    )
end

# Field simulation: space-time plots of the variables drawn, and the end of the first one
function figure(::Val{:spacetime}, d)
    d.res isa Forca.SheetRun && return figure(Val(:sheet), d)
    res, m = d.res, d.res.model
    g, N = res.g, res.g.N
    t = res.sol.t
    panels = Any[]
    vars = _drawn(d)
    for r in vars
        i = Forca.field_index(m, r)
        X = reduce(hcat, [y[((i - 1) * N + 1):(i * N)] for y in res.sol.u])
        push!(
            panels,
            heatmap(
                g.x, t, X'; xlabel="x", ylabel="t", title="$r(x, t)", _colours(m, r)...
            ),
        )
    end
    i1 = Forca.field_index(m, vars[1])
    fin = res.sol.u[end][((i1 - 1) * N + 1):(i1 * N)]
    push!(
        panels,
        plot(
            g.x,
            fin;
            xlabel="x",
            label="",
            title="final profile of $(vars[1])",
            _profile_style(m, vars[1])...,
        ),
    )
    push!(
        panels,
        plot(
            t,
            [sum(y[((i1 - 1) * N + 1):(i1 * N)]) / N for y in res.sol.u];
            xlabel="t",
            label="",
            title="spatial mean of $(vars[1])",
        ),
    )
    rows = cld(length(panels), 2)
    return plot(panels...; layout=(rows, 2), size=(1100, 400rows), plot_title=d.title)
end

# One frame of a sheet simulation
_sheet_axis(res) = res.g.axis.x
_sheet_frame(res, i, slot) = reshape(view(res.sol.u[i], :, slot), res.g.n, res.g.n)'
function _sheet_heatmap(res, i, slot, clims; kw...)
    x = _sheet_axis(res)
    return heatmap(
        x,
        x,
        _sheet_frame(res, i, slot);
        aspect_ratio=1,
        c=_colours(res.model, res.model.record[slot]).c,
        clims,
        xlims=(0, res.g.L),
        ylims=(0, res.g.L),
        xlabel="x",
        ylabel="y",
        kw...,
    )
end
# colour range over the frames after the start
function _sheet_clims(res, slot)
    fixed = _colours(res.model, res.model.record[slot]).clims
    fixed isa Tuple && return fixed
    lo, hi = Float64.(
        extrema(
            reduce(
                vcat,
                [collect(extrema(view(u, :, slot))) for u in res.sol.u[min(2, end):end]],
            ),
        ),
    )
    return hi > lo ? (lo, hi) : (lo - 1e-6, lo + 1e-6)
end

# Field on a sheet: snapshots, a cut through y = 0 over time, and the whole run's range
function figure(::Val{:sheet}, d)
    res, name = d.res, _drawn(d)[1]
    slot = Forca.record_slot(res, name)
    t, nt = res.sol.t, length(res.sol.t)
    clims = _sheet_clims(res, slot)
    panels = Any[
        _sheet_heatmap(
            res,
            i,
            slot,
            clims;
            title=@sprintf("%s at t = %.5g", name, t[i]),
            colorbar=false,
        ) for i in unique(round.(Int, range(min(2, nt), nt; length=4)))
    ]
    w = min(2, nt):nt
    cut = reduce(hcat, [res.sol.u[i][1:res.g.n, slot] for i in w])
    push!(
        panels,
        heatmap(
            _sheet_axis(res),
            t[w],
            cut';
            c=_colours(res.model, name).c,
            clims=clims,
            xlabel="x",
            ylabel="t",
            title="$name(x, y = 0, t)",
        ),
    )
    # the trace over the whole run is kept for the first record variable only
    tr, traced = res.trace, res.model.record[1]
    pr = plot(
        tr.t,
        [tr.high tr.mean tr.low];
        label=["max" "mean" "min"],
        xlabel="t",
        ylabel=string(traced),
        title="$traced, whole run",
        legend=:topleft,
    )
    push!(panels, pr)
    pm = plot(
        tr.t,
        max.(tr.mode, 1e-16);
        yscale=:log10,
        label="",
        xlabel="t",
        title=@sprintf("%s: size of k = %.3g", traced, res.k),
    )
    push!(panels, pm)
    return plot(
        panels...;
        layout=@layout([grid(1, length(panels) - 3); grid(1, 3)]),
        size=(1500, 800),
        plot_title=d.title,
        plot_titlefontsize=9,
        margin=4Plots.mm,
    )
end

# Animated GIF of a sheet simulation: the variables `d.vars`, fixed colours
function draw(::Val{:sheet_gif}, d, path)
    res, t = d.res, d.res.sol.t
    vars = _drawn(d)
    slots = [Forca.record_slot(res, v) for v in vars]
    clims = [_sheet_clims(res, slot) for slot in slots]
    anim = Animation()
    _each_frame(
        unique(round.(Int, range(1, length(t); length=min(d.frames, length(t)))))
    ) do i
        panels = [
            _sheet_heatmap(
                res,
                i,
                slot,
                clims[j];
                title=j == 1 ? @sprintf("%s, t = %.1f", vars[j], t[i]) : string(vars[j]),
            ) for (j, slot) in enumerate(slots)
        ]
        return frame(
            anim,
            plot(
                panels...;
                layout=(1, length(panels)),
                size=(480 * length(panels), 430),
                plot_title=d.title,
                plot_titlefontsize=9,
                margin=3Plots.mm,
            ),
        )
    end
    gif(anim, path; fps=d.fps, show_msg=false)
    return path
end

# One set at several parameter values: a column per value, one colour range per variable
function _compare_clims(d, slot)
    m = d.runs[1].res.model
    fixed = _colours(m, m.record[slot]).clims
    fixed isa Tuple && return fixed
    ranges = [Forca.shown_range(r.res, slot) for r in d.runs]
    lo, hi = Float64(minimum(first, ranges)), Float64(maximum(last, ranges))
    return hi > lo ? (lo, hi) : (lo - 1e-6, lo + 1e-6)
end
function _compare_title(d, r)
    return @sprintf("%s = %g", d.name, r.value) * (r.value == d.own ? " (the set)" : "")
end

# A colour bar as a panel of its own, so that it takes no room from the sheet next to it
function _colorbar_panel(clims, c)
    y = range(clims...; length=200)
    return heatmap(
        [0.0, 1.0],
        y,
        repeat(y, 1, 2);
        c,
        clims,
        colorbar=false,
        xticks=false,
        ylims=clims,
        ymirror=true,
    )
end

# sheets: the frames nearest to the times `ts`, one row per variable (or per time)
function _compare_sheets(d, rows)
    clims = [_compare_clims(d, slot) for slot in eachindex(d.runs[1].res.model.record)]
    panels = Any[]
    for (row, (slot, t)) in enumerate(rows)
        for r in d.runs
            times = r.res.sol.t
            i = argmin(abs.(times .- t))
            what = @sprintf("%s, t = %.5g", r.res.model.record[slot], times[i])
            push!(
                panels,
                _sheet_heatmap(
                    r.res,
                    i,
                    slot,
                    clims[slot];
                    xlabel="",
                    ylabel="",
                    colorbar=false,
                    title=row == 1 ? _compare_title(d, r) * "\n" * what : what,
                    titlefontsize=11,
                ),
            )
        end
        push!(
            panels,
            _colorbar_panel(
                clims[slot],
                _colours(d.runs[1].res.model, d.runs[1].res.model.record[slot]).c,
            ),
        )
    end
    # the colour bars' column is this wide, next to panels of width 1
    nc, bar = length(d.runs), 0.25
    widths = [fill(1 / (nc + bar), nc); bar / (nc + bar)]
    return plot(
        panels...;
        layout=grid(length(rows), nc + 1; widths),
        size=(round(Int, 320 * (nc + bar)), 350 * length(rows) + 30),
        plot_title=d.title,
        plot_titlefontsize=9,
        margin=2Plots.mm,
    )
end

function figure(::Val{:compare}, d)
    res = d.runs[1].res
    slots = eachindex(res.model.record)
    t_end = maximum(r -> r.res.sol.t[end], d.runs)
    if res isa Forca.SheetRun
        # the first variable early, halfway and at the end, then the others at the end
        return _compare_sheets(
            d,
            [
                [(1, f * t_end) for f in (0.2, 0.6, 1.0)];
                [(slot, t_end) for slot in slots[2:end]]
            ],
        )
    end
    panels = Any[]
    for slot in slots, r in d.runs
        v = Forca.field_index(r.res.model, r.res.model.record[slot])
        F = reduce(hcat, [Forca._grid_field(r.res, y, v) for y in r.res.sol.u])
        push!(
            panels,
            heatmap(
                r.res.g.x,
                r.res.sol.t,
                F';
                c=_colours(r.res.model, r.res.model.record[slot]).c,
                clims=_compare_clims(d, slot),
                xlabel="x",
                ylabel="t",
                title=_compare_title(d, r) * ": $(r.res.model.record[slot])",
                titlefontsize=11,
            ),
        )
    end
    return plot(
        panels...;
        layout=(length(slots), length(d.runs)),
        size=(420 * length(d.runs), 380 * length(slots) + 30),
        plot_title=d.title,
        plot_titlefontsize=9,
        margin=4Plots.mm,
    )
end

# Several parameters, one at a time: a row per parameter, a column per value, one colour
# range per row
function figure(::Val{:compare_overview}, d)
    nc = maximum(r -> length(r.runs), d.rows)
    panels = Any[]
    for row in d.rows
        lo, hi = Float64(minimum(r -> r.range[1], row.runs)),
        Float64(maximum(r -> r.range[2], row.runs))
        clims = hi > lo ? (lo, hi) : (lo - 1e-6, lo + 1e-6)
        for r in row.runs
            shape =
                d.sheet ? (; aspect_ratio=1, xlims=extrema(r.x), ylims=extrema(r.y)) : (;)
            push!(
                panels,
                heatmap(
                    r.x,
                    r.y,
                    r.F;
                    c=:inferno,
                    clims,
                    title=@sprintf("%s = %g", row.name, r.value) *
                          (r.own ? " (the set)" : ""),
                    titlefontsize=10,
                    titlefontcolor=r.own ? :firebrick : :black,
                    ticks=d.sheet ? false : :auto,
                    colorbar=!d.sheet,
                    shape...,
                ),
            )
        end
        append!(panels, [plot(; framestyle=:none) for _ in (length(row.runs) + 1):nc])
    end
    what = d.sheet ? "$(d.variable) at the end" : "$(d.variable) over x and t"
    return plot(
        panels...;
        layout=(length(d.rows), nc),
        size=(240 * nc, 250 * length(d.rows) + 40),
        plot_title=isempty(d.title) ? what : "$(d.title): $what",
        plot_titlefontsize=11,
        margin=1Plots.mm,
    )
end

function draw(::Val{:compare_gif}, d, path)
    res = d.runs[1].res
    t_end = maximum(r -> r.res.sol.t[end], d.runs)
    anim = Animation()
    clims = [_compare_clims(d, slot) for slot in eachindex(res.model.record)]
    _each_frame(
        range(0, t_end; length=min(d.frames, maximum(r -> length(r.res.sol.t), d.runs)))
    ) do t
        if res isa Forca.SheetRun
            frame(
                anim,
                _compare_sheets(d, [(slot, t) for slot in eachindex(res.model.record)]),
            )
        else
            panels = Any[]
            for (slot, name) in enumerate(res.model.record), r in d.runs
                i = argmin(abs.(r.res.sol.t .- t))
                v = Forca.field_index(r.res.model, name)
                push!(
                    panels,
                    plot(
                        r.res.g.x,
                        Forca._grid_field(r.res, r.res.sol.u[i], v);
                        ylims=clims[slot],
                        label="",
                        _profile_style(r.res.model, name)...,
                        xlabel="x",
                        ylabel=string(name),
                        title=_compare_title(d, r) * @sprintf(", t = %.1f", r.res.sol.t[i]),
                        titlefontsize=11,
                    ),
                )
            end
            frame(
                anim,
                plot(
                    panels...;
                    layout=(length(res.model.record), length(d.runs)),
                    size=(420 * length(d.runs), 300 * length(res.model.record) + 30),
                    plot_title=d.title,
                    plot_titlefontsize=9,
                    margin=4Plots.mm,
                ),
            )
        end
    end
    gif(anim, path; fps=d.fps, show_msg=false)
    return path
end

# Dispersion curves on each side of every field event
function figure(::Val{:dispersion}, d)
    pd = plot(;
        xlabel="k",
        ylabel="Re λ(k)",
        title="Dispersion either side of each instability",
        legend=:outerright,
    )
    hline!(pd, [0.0]; color=:black, ls=:dash, label="")
    for c in d.curves
        plot!(
            pd,
            d.ks,
            real.(c.λ);
            color=get(TYPE_COLORS, c.event.type, :black),
            ls=c.side < 0 ? :dot : :solid,
            label=if c.side > 0
                "$(c.event.type) at $(d.param)=$(round(c.event.param, sigdigits = 4))"
            else
                ""
            end,
        )
    end
    return plot(pd; size=(900, 450))
end

# All branches along one parameter, with the named bifurcations, and the stable pattern or
# the wave nearest the set if just one was followed
function figure(::Val{:branches}, found)
    m = found.model
    r = variable_index(m, m.record[1])
    patterns = [f.pattern for f in found.followed if !isnothing(f.pattern)]
    cycles = Forca.named_cycles(found)
    dim = isempty(m.inputs) ? 0 : Forca.field_dimension(m)
    pb = plot(;
        xlabel=_tex_name(found.name),
        ylabel=_tex_name(string(m.record[1])),
        title=dim == 0 ? "" : "$(dim)D",
        titlefontsize=12,
        fontfamily="Computer Modern",
        guidefontsize=12,
        tickfontsize=9,
        legendfontsize=8,
        legend=:outertop,
        legend_columns=2,
        framestyle=:box,
        grid=false,
        foreground_color_legend=nothing,
        margin=5Plots.mm,
    )
    labelled = Set{String}()
    label(text) = text in labelled ? "" : (push!(labelled, text); text)
    # everything drawn, to keep the labels off it
    lines = Vector{NTuple{2,Float64}}[]
    # a line in two styles: each part also reaches the next point, so that the parts join up
    function styled!(
        x, y, stable, colour, name; solid=:solid, broken=:dot, stable_word="stable"
    )
        push!(lines, collect(zip(x, y)))
        for (ok, ls, word) in ((true, solid, stable_word), (false, broken, "unstable"))
            any(==(ok), stable) || continue
            show = [stable[i] == ok || (i > 1 && stable[i - 1] == ok) for i in eachindex(x)]
            plot!(
                pb,
                x,
                [s ? v : NaN for (v, s) in zip(y, show)];
                color=colour,
                ls=ls,
                lw=ok ? 2 : 1.4,
                label=label("$name, $word"),
            )
        end
    end
    for br in found.branches
        # the exact onsets as points of the line, so that its style changes there
        x, y, st = Float64[], Float64[], Bool[]
        for i in eachindex(br.values)
            if i > 1
                a, b = br.values[i - 1], br.values[i]
                between = sort(
                    filter(
                        o ->
                            min(a, b) < o.param < max(a, b) &&
                            o.type != :fold &&
                            br.growths[i - 1] * br.growths[i] < 0,
                        br.onsets,
                    );
                    by=o -> abs(o.param - a),
                )
                isempty(between) || (
                    push!(x, between[end].param);
                    push!(y, between[end].state[r]);
                    push!(st, br.growths[i] < 0)
                )
            end
            push!(x, br.values[i])
            push!(y, br.states[i][r])
            push!(st, br.growths[i] < 0)
        end
        styled!(
            x,
            y,
            st,
            :black,
            isempty(m.inputs) ? "steady state" : "uniform state";
            broken=:dash,
        )
    end
    for br in patterns
        pts = br.points
        all(q -> isnan(q.growth), pts) && continue
        stable = Forca.pattern_is_stable(br)
        onset = [br.uniform[r]]
        for extreme in (maximum, minimum)
            styled!(
                [br.onset; [q.param for q in pts]],
                [onset; [extreme(q.U[:, r]) for q in pts]],
                [stable[1]; stable],
                "#2a78d6",
                "pattern",
            )
        end
    end
    # limit cycles are tested only against changes that are the same everywhere in space
    for q in cycles, extreme in (q.cycle.high, q.cycle.low)
        doubled = !isempty(q.parent)
        x, y, st = copy(q.cycle.values), extreme[:, 1], Forca.is_stable(q.cycle)
        # the exact period doublings as points of the line, so that its style changes there
        for e in q.cycle.events
            e.type == :pd || continue
            i = findfirst(1:(length(x) - 1)) do i
                a, b = minmax(x[i], x[i + 1])
                return st[i] != st[i + 1] && a <= e.value <= b
            end
            isnothing(i) && continue
            insert!(x, i + 1, e.value)
            insert!(y, i + 1, extreme === q.cycle.high ? e.high[1] : e.low[1])
            insert!(st, i + 1, st[i + 1])
        end
        styled!(
            x,
            y,
            st,
            doubled ? DOUBLED_COLOR : "#d1495b",
            doubled ? "period-doubled cycle" : "limit cycle";
            stable_word=isempty(m.inputs) ? "stable" : "stable to uniform changes",
        )
    end
    for (_, w) in found.waves
        isempty(w.points) && continue
        a, st = _recorded(w, m), Forca.wave_is_stable(w)
        x, ys = [q.param for q in w.points],
        [[Forca._wave_extrema(q, a)[i] for q in w.points] for i in (2, 1)]
        if !isnan(w.onset)
            u0 = found.followed[findfirst(
                f -> f.point.onset.param == w.onset, found.followed
            )].point.onset.state[r]
            x, ys, st = [w.onset; x], [[u0; y] for y in ys], [st[1]; st]
        end
        foreach(y -> styled!(x, y, st, WAVE_COLOR, "travelling wave"), ys)
    end
    xlims!(pb, found.range...)
    # two parameters move: the value of the second under that of the first
    if !isnothing(found.line)
        at = filter(
            v -> found.range[1] <= v <= found.range[2],
            Plots.optimize_ticks(found.range...; k_min=4, k_max=7)[1],
        )
        short(v) =
            @sprintf("%.3g", abs(v) < 1e-9 * (found.range[2] - found.range[1]) ? 0.0 : v)
        plot!(
            pb;
            xticks=(
                at, [short(v) * "\n" * short(Forca.second_value(found.line, v)) for v in at]
            ),
            xlabel=_tex_name(found.name) *
                   " (first row) and " *
                   _tex_name(string(found.line.names[2])) *
                   " (second row)",
            bottom_margin=9Plots.mm,
        )
    end
    vline!(
        pb,
        [found.set];
        color=:gray30,
        ls=:dash,
        lw=0.8,
        label=label(found.set_on_line ? "the set" : "nearest to the set"),
    )
    marks = Tuple{String,Float64,Float64}[]
    for f in found.followed
        o = f.point.onset
        scatter!(
            pb,
            [o.param],
            [o.state[r]];
            color=get(TYPE_COLORS, o.type, :black),
            ms=5,
            msc=:white,
            label=label(
                if o.type == :fold
                    "saddle-node"
                else
                    first(split(Forca.TYPE_NAMES[o.type], " ("))
                end,
            ),
        )
        push!(marks, (f.point.name, o.param, o.state[r]))
    end
    # where limit cycles end with an infinite period, and where their period doubles
    for q in cycles, (i, e) in enumerate(q.cycle.events)
        e.type in (:snic, :homoclinic, :pd) || continue
        name, text, marker, colour = if e.type == :pd
            "period doubling", q.points[i], :rect, DOUBLED_COLOR
        elseif e.type == :snic
            "SNIC", "SNIC", :diamond, "#d1495b"
        else
            "homoclinic orbit", "HOM", :diamond, "#d1495b"
        end
        scatter!(
            pb,
            [e.value],
            [e.high[1]];
            marker,
            color=colour,
            ms=e.type == :pd ? 4 : 6,
            msc=:white,
            label=label(name),
        )
        push!(marks, (text, e.value, e.high[1]))
    end
    for (_, w) in found.waves, c in w.changes
        a = _recorded(w, m)
        q = w.points[argmin([
            abs(q.param - c.param) + abs(q.speed - c.speed) for q in w.points
        ])]
        scatter!(
            pb,
            [c.param],
            [Forca._wave_extrema(q, a)[2]];
            marker=c.kind == :unlock ? :utriangle : :rect,
            color=WAVE_COLOR,
            ms=6,
            msc=:white,
            label=label(c.kind == :unlock ? "neighbours unlock" : "a disturbance grows"),
        )
    end
    ylims!(pb, ylims(pb)...)
    place = _line_label_placer(found.range, ylims(pb), lines, [q[2:3] for q in marks])
    for (nm, x, y) in marks
        (lx, ly), far = _place!(
            place,
            nm,
            [
                (x, y, d, a) for d in (0.012, 0.02, 0.03, 0.05, 0.08, 0.11, 0.14) for
                a in 0:30:330
            ];
            room=0.006,
            near=0.04,
            overlap=0.1,
        )
        far && plot!(
            pb, _leader(place, (x, y), (lx, ly), nm)...; color=:gray25, lw=0.6, label=""
        )
        annotate!(pb, lx, ly, text(nm, 9, :center, "Computer Modern"))
    end
    length(found.waves) == 1 &&
        !isempty(found.waves[1].second.points) &&
        return _with_wave_panels(pb, found)
    near =
        length(patterns) == 1 ? Forca._stable_pattern_near(patterns[1], found.set) : nothing
    isnothing(near) && return plot(pb; size=(800, 560), dpi=200)
    H = size(near.U, 1) - 1
    pp = plot(
        vcat(0:H, (H + 1):2H) .* (π / H / patterns[1].k),
        near.U[vcat(1:(H + 1), H:-1:1), r];
        color="#2a78d6",
        lw=2,
        label="",
        xlabel="\$x\$, one wavelength",
        ylabel=_tex_name(string(m.record[1])),
        framestyle=:box,
        grid=false,
        fontfamily="Computer Modern",
        guidefontsize=12,
        tickfontsize=9,
        title="stable pattern at " *
              _tex_name(found.name)[1:(end - 1)] *
              @sprintf(" = %.3g\$", near.param),
        titlefontsize=11,
        margin=5Plots.mm,
    )
    return plot(
        pb,
        pp;
        layout=grid(1, 2; widths=[0.65, 0.35]),
        size=(1200, 560),
        dpi=200,
        top_margin=4Plots.mm,
    )
end

const WAVE_COLOR = "#7a4fb5"
const DOUBLED_COLOR = "#e0822d"
_recorded(w, m) = findfirst(==(variable_index(m, m.record[1])), w.split.core)

# Beside the diagram: the speed along the branch, and the recorded variables over one
# wavelength of the wave nearest the set
function _with_wave_panels(pb, found)
    m, w = found.model, found.waves[1].second
    look = (;
        framestyle=:box,
        grid=false,
        fontfamily="Computer Modern",
        guidefontsize=12,
        tickfontsize=9,
        titlefontsize=11,
        margin=5Plots.mm,
    )
    st, x, s = Forca.wave_is_stable(w),
    [q.param for q in w.points],
    [q.speed for q in w.points]
    ps = plot(;
        xlabel=_tex_name(found.name), ylabel="speed", xlims=found.range, label="", look...
    )
    for (ok, ls, lw) in ((true, :solid, 2), (false, :dot, 1.4))
        show = [st[i] == ok || (i > 1 && st[i - 1] == ok) for i in eachindex(st)]
        any(show) && plot!(
            ps,
            x,
            [a ? v : NaN for (v, a) in zip(s, show)];
            color=WAVE_COLOR,
            ls,
            lw,
            label="",
        )
    end
    vline!(ps, [found.set]; color=:gray30, ls=:dash, lw=0.8, label="")
    for c in w.changes
        scatter!(
            ps,
            [c.param],
            [c.speed];
            marker=c.kind == :unlock ? :utriangle : :rect,
            color=WAVE_COLOR,
            ms=6,
            msc=:white,
            label="",
        )
    end
    q = Forca._wave_near(w, found.set)
    pp = plot(;
        xlabel="\$\\xi = x - st\$, one wavelength",
        legend=:best,
        foreground_color_legend=nothing,
        title="wave at " *
              _tex_name(found.name)[1:(end - 1)] *
              @sprintf(" = %.4g\$, speed %.3g", q.param, q.speed),
        look...,
    )
    ξ = range(0, 2π / w.k; length=802)
    fine = Forca._resample(q.U, 400)
    for (i, r) in enumerate(Forca.recorded_variables(m)[1:min(2, end)])
        a = findfirst(==(variable_index(m, r)), w.split.core)
        isnothing(a) || plot!(
            pp,
            ξ,
            fine[[1:end; 1], a];
            color=("#2a78d6", "#d1495b")[i],
            lw=2,
            label=_tex_name(string(r)),
        )
    end
    return plot(
        pb,
        plot(ps, pp; layout=(2, 1));
        layout=grid(1, 2; widths=[0.6, 0.4]),
        size=(1200, 640),
        dpi=200,
        top_margin=4Plots.mm,
    )
end

# Pastel fills of the regions of a two-parameter diagram; a name not listed takes the next
# spare colour
const REGION_COLORS = Dict(
    "Uniform state" => "#eceef2",
    "Steady state stable" => "#eceef2",
    "Bistability" => "#b3dcc0",
    "Perhaps bistable" => "#dfeee2",
    "Turing" => "#f8d982",
    "Bulk oscillation" => "#b9d3f0",
    "Oscillation (Hopf)" => "#b9d3f0",
    "Turing + bulk oscillation" => "#e9a594",
    "Waves" => "#d2bfe8",
    "Steady state unstable" => "#f6cfae",
    "uniform state gone" => "#ffffff",
    "steady state gone" => "#ffffff",
)
const SPARE_REGION_COLORS = (
    "#a8dcd6", "#e6b8d6", "#d6dca2", "#c9c9c9", "#f3c49b", "#bfb3d9", "#9fc7e0", "#e3d6a6"
)
# a name without a colour of its own takes the spare colour that goes with its numeral (VIII
# the first)
function _region_fill(name, numeral)
    haskey(REGION_COLORS, name) && return REGION_COLORS[name]
    i = something(findfirst(==(numeral[name]), Forca._MORE_NUMERALS), 1)
    return SPARE_REGION_COLORS[mod1(i, length(SPARE_REGION_COLORS))]
end

# Onset curves in two parameters (forca continue two-par), one panel for each number of
# dimensions
const CURVE_STYLES = Dict(
    :turing => :solid,
    :hopf => :dash,
    :turing_hopf => :dashdot,
    :fold => :solid,
    :real => :dot,
    :pattern_fold => :dot,
)
const CURVE_LABELS = Dict(
    :turing => "Turing",
    :hopf => "Hopf",
    :turing_hopf => "Turing–Hopf",
    :fold => "saddle-node",
    :real => "branch point",
    :pattern_fold => "saddle-node of patterns",
)
const GREEK = (
    "alpha",
    "beta",
    "gamma",
    "delta",
    "epsilon",
    "zeta",
    "eta",
    "theta",
    "iota",
    "kappa",
    "lambda",
    "mu",
    "nu",
    "xi",
    "pi",
    "rho",
    "sigma",
    "tau",
    "phi",
    "chi",
    "psi",
    "omega",
    "Gamma",
    "Delta",
    "Theta",
    "Lambda",
    "Xi",
    "Pi",
    "Sigma",
    "Phi",
    "Psi",
    "Omega",
)
# A parameter name as a formula: etaE => η_E, sigmaIE => σ_IE, Du => D_u, a => a
function _tex_name(name)
    g = findfirst(l -> startswith(name, l), sort(collect(GREEK); by=length, rev=true))
    head, rest = if isnothing(g)
        (name[1:1], name[2:end])
    else
        (
            "\\" * sort(collect(GREEK); by=length, rev=true)[g],
            name[(length(sort(collect(GREEK); by=length, rev=true)[g]) + 1):end],
        )
    end
    return isempty(rest) ? "\$" * head * "\$" : "\$" * head * "_{" * rest * "}\$"
end
# Where to put a short label in a two-parameter panel: the candidate farthest from the
# curves, the region numerals, the set and the labels already placed (in box-scaled
# coordinates, the text taken as a box of its own size)
struct _LabelPlacer
    lo::Tuple{Float64,Float64}
    span::Tuple{Float64,Float64}
    obstacles::Vector{Tuple{Float64,Float64}}
    boxes::Vector{NTuple{4,Float64}}      # centre and half size of numerals and labels
end
function _LabelPlacer(map, rg)
    lo = (map.ranges[1][1], map.ranges[2][1])
    span = (map.ranges[1][2] - lo[1], map.ranges[2][2] - lo[2])
    sc(x, y) = ((x - lo[1]) / span[1], (y - lo[2]) / span[2])
    obstacles = Tuple{Float64,Float64}[]
    # curves densely enough that no gap hides a line
    for c in map.curves, k in 1:(length(c.points) - 1)
        a, b = sc(c.points[k].p...), sc(c.points[k + 1].p...)
        m = max(1, ceil(Int, hypot((b .- a)...) / 0.005))
        append!(obstacles, [a .+ (b .- a) .* (j / m) for j in 0:(m - 1)])
    end
    # the set: keep labels off it, so nobody reads them as its name
    boxes = [(sc(map.set...)..., 0.03, 0.03)]
    append!(boxes, [(sc(q.p...)..., 0.012, 0.012) for q in map.points])
    if !isnothing(rg)
        for (x, y, name, style) in rg.labels
            u, v = sc(x, y)
            if style == :arrow
                right = u < 0.5
                push!(boxes, (u + (right ? 0.11 : -0.11), v, 0.04, 0.025))
                append!(obstacles, [(u + (right ? 1 : -1) * t, v) for t in 0:0.01:0.08])
            else
                push!(boxes, (u, v, 0.04, 0.025))
            end
        end
    end
    return _LabelPlacer(lo, span, obstacles, boxes)
end
# The same for a one-parameter diagram: `lines` as lists of points (x, y), and the marked
# `points`
function _line_label_placer(xr, yr, lines, points)
    lo, span = Float64.((xr[1], yr[1])), Float64.((xr[2] - xr[1], yr[2] - yr[1]))
    sc((x, y)) = ((x - lo[1]) / span[1], (y - lo[2]) / span[2])
    obstacles = Tuple{Float64,Float64}[]
    for l in lines, k in 1:(length(l) - 1)
        a, b = sc(l[k]), sc(l[k + 1])
        m = max(1, ceil(Int, hypot((b .- a)...) / 0.005))
        append!(obstacles, [a .+ (b .- a) .* (j / m) for j in 0:(m - 1)])
    end
    return _LabelPlacer(lo, span, obstacles, [(sc(q)..., 0.008, 0.012) for q in points])
end
_half_size(label) = (0.0095 * length(label) + 0.006, 0.02)
# Candidates are (x, y, distance, direction): direction an angle in degrees around a point,
# or with `along` a curve, ±1 for the side of the curve at that point
function _place!(
    P::_LabelPlacer, label, cands; along=nothing, room=0.02, near=0.06, overlap=0.0
)
    hw, hh = _half_size(label)
    best, best_score, best_far = (0.0, 0.0), -Inf, false
    for (x, y, r, dir) in cands
        u, v = (x - P.lo[1]) / P.span[1], (y - P.lo[2]) / P.span[2]
        if isnothing(along)
            du, dv = cosd(dir), sind(dir)
        else
            i = argmin([hypot(q.p[1] - x, q.p[2] - y) for q in along.points])
            j0, j1 = max(i - 1, 1), min(i + 1, length(along.points))
            tu = (along.points[j1].p[1] - along.points[j0].p[1]) / P.span[1]
            tv = (along.points[j1].p[2] - along.points[j0].p[2]) / P.span[2]
            nt = hypot(tu, tv)
            nt == 0 && continue
            du, dv = -dir * tv / nt, dir * tu / nt
        end
        # the box touches the point at distance r, whatever the direction
        cu = u + du * (r + hw * abs(du))
        cv = v + dv * (r + hh * abs(dv))
        (cu - hw < 0.01 || cu + hw > 0.99 || cv - hh < 0.01 || cv + hh > 0.99) && continue
        score = minimum(
            o -> hypot(max(abs(o[1] - cu) - hw, 0), max(abs(o[2] - cv) - hh, 0) * 1.4),
            P.obstacles;
            init=1.0,
        )
        for (bu, bv, bw, bh) in P.boxes
            score = min(
                score,
                hypot(max(abs(bu - cu) - hw - bw, 0), max(abs(bv - cv) - hh - bh, 0) * 1.4),
            )
        end
        if score <= 0
            score = -overlap
        end
        # enough room is enough: then nearer the point, and nearer the middle of a curve
        score =
            min(score, room) - 0.25 * r -
            (isnothing(along) ? 0.0 : 0.02 * abs(_fraction(along, x, y) - 0.5))
        if score > best_score
            (best, best_score, best_far) = ((cu, cv), score, r > near)
        end
    end
    best_score == -Inf && return ((cands[1][1], cands[1][2]), false)
    push!(P.boxes, (best..., hw, hh))
    return ((P.lo[1] + best[1] * P.span[1], P.lo[2] + best[2] * P.span[2]), best_far)
end
function _fraction(c, x, y)
    nearest = argmin([hypot(q.p[1] - x, q.p[2] - y) for q in c.points])
    return (nearest - 1) / max(length(c.points) - 1, 1)
end
# A short line from a point to its label, stopping at the edge of the label
function _leader(P::_LabelPlacer, (x, y), (lx, ly), label)
    hw, hh = _half_size(label)
    u, v = (x - P.lo[1]) / P.span[1], (y - P.lo[2]) / P.span[2]
    lu, lv = (lx - P.lo[1]) / P.span[1], (ly - P.lo[2]) / P.span[2]
    t = 1 - min(hw / max(abs(lu - u), 1e-9), hh / max(abs(lv - v), 1e-9), 1)
    s0 = 0.015 / max(hypot(lu - u, lv - v), 1e-9)       # clear of the marker
    a, b = (u + (lu - u) * s0, v + (lv - v) * s0), (u + (lu - u) * t, v + (lv - v) * t)
    return [P.lo[1] + a[1] * P.span[1], P.lo[1] + b[1] * P.span[1]],
    [P.lo[2] + a[2] * P.span[2], P.lo[2] + b[2] * P.span[2]]
end
function figure(::Val{:two_par}, d)
    kinds = unique(c.type for map in d.maps for c in map.curves)
    numeral, names = Forca.region_numerals(
        unique(
            reduce(
                vcat,
                [map.regions.names for map in d.maps if !isnothing(map.regions)];
                init=String[],
            ),
        ),
    )
    fill_of = Dict(name => _region_fill(name, numeral) for name in names)
    panels = map(d.maps) do map
        rg = map.regions
        pl = if isnothing(rg)
            plot()
        else
            heatmap(
                rg.xs,
                rg.ys,
                rg.index;
                c=cgrad(
                    [
                        fill_of[nm] for
                        nm in (length(rg.names) == 1 ? [rg.names; rg.names] : rg.names)
                    ],
                    max(length(rg.names), 2);
                    categorical=true,
                ),
                clims=(0.5, max(length(rg.names), 2) + 0.5),
                colorbar=false,
                label="",
            )
        end
        plot!(
            pl;
            xlims=map.ranges[1],
            ylims=map.ranges[2],
            framestyle=:box,
            xlabel=_tex_name(map.names[1]),
            ylabel=_tex_name(map.names[2]),
            fontfamily="Computer Modern",
            guidefontsize=12,
            tickfontsize=9,
            legend=:outertop,
            legend_columns=min(2, length(kinds) + 1),
            legendfontsize=8,
            grid=false,
            foreground_color_legend=nothing,
            title=map.dimension == 0 ? "" : "$(map.dimension)D",
            titlefontsize=12,
        )
        function look(kind)
            return (;
                color=kind == :pattern_fold ? "#2a78d6" : get(TYPE_COLORS, kind, :black),
                ls=get(CURVE_STYLES, kind, :solid),
                lw=2,
            )
        end
        foreach(
            kind -> plot!(pl, [NaN], [NaN]; look(kind)..., label=CURVE_LABELS[kind]), kinds
        )
        for c in map.curves
            plot!(
                pl,
                [q.p[1] for q in c.points],
                [q.p[2] for q in c.points];
                look(c.type)...,
                label="",
            )
        end
        # Curve names and codim-2 labels go where they are farthest from every line, numeral
        # and marker
        place = _LabelPlacer(map, rg)
        for q in map.points
            scatter!(
                pl, [q.p[1]], [q.p[2]]; color=:white, msc=:black, msw=1.2, ms=5, label=""
            )
            (x, y), far = _place!(
                place,
                q.label,
                [
                    (q.p[1], q.p[2], r, a) for r in (0.05, 0.08, 0.11, 0.14) for
                    a in 0:30:330
                ],
            )
            far && plot!(
                pl,
                _leader(place, (q.p[1], q.p[2]), (x, y), q.label)...;
                color=:gray25,
                lw=0.6,
                label="",
            )
            annotate!(pl, x, y, text(q.label, 9, :center, "Computer Modern"))
        end
        for c in map.curves
            n = length(c.points)
            cands = [
                (c.points[i].p[1], c.points[i].p[2], 0.015, side) for
                i in unique(clamp.(round.(Int, n .* (0.1:0.05:0.9)), 1, n)) for
                side in (-1, 1)
            ]
            (x, y), _ = _place!(place, c.name, cands; along=c)
            annotate!(
                pl, x, y, text(c.name, 9, :center, look(c.type).color, "Computer Modern")
            )
        end
        scatter!(
            pl,
            [map.set[1]],
            [map.set[2]];
            color=:black,
            ms=5,
            msc=:white,
            msw=1,
            label="the set",
        )
        if !isnothing(rg)
            w = map.ranges[1][2] - map.ranges[1][1]
            for (x, y, name, style) in rg.labels
                if style == :arrow
                    # outside the region, towards the middle of the plot, with an arrow to
                    # it
                    right = x < map.ranges[1][1] + w / 2
                    xt = x + (right ? 1 : -1) * 0.08w
                    plot!(pl, [xt, x], [y, y]; color=:gray25, lw=0.8, label="")
                    scatter!(
                        pl,
                        [x],
                        [y];
                        marker=right ? :ltriangle : :rtriangle,
                        ms=3.5,
                        color=:gray25,
                        msw=0,
                        label="",
                    )
                    annotate!(
                        pl,
                        xt,
                        y,
                        text(
                            (right ? " " : "") * numeral[name] * (right ? "" : " "),
                            10,
                            right ? :left : :right,
                            :gray15,
                            "Computer Modern",
                        ),
                    )
                else
                    annotate!(
                        pl,
                        x,
                        y,
                        text(numeral[name], 10, :center, :gray15, "Computer Modern"),
                    )
                end
            end
            # every panel lists every region, so that the panels are equally high
            for name in names
                scatter!(
                    pl,
                    [NaN],
                    [NaN];
                    marker=:square,
                    ms=6,
                    msw=0.5,
                    color=fill_of[name],
                    label=numeral[name] * "  " * name,
                )
            end
        end
        return pl
    end
    return plot(
        panels...;
        layout=(1, length(panels)),
        size=(560 * length(panels), 560),
        margin=4Plots.mm,
        dpi=200,
    )
end

# Onset curves of each instability type in the two-parameter plane
function figure(::Val{:onset_map}, d)
    pm = plot(;
        xlabel=d.param1,
        ylabel=d.param2,
        title="Onset of field instabilities",
        xlims=d.range1,
        ylims=d.range2,
        legend=:outerright,
    )
    for t in (:hopf, :turing, :turing_hopf, :real, :fold, :short_wave, :local)
        pts = filter(x -> x[2].type == t, d.om)
        isempty(pts) && continue
        scatter!(
            pm,
            [x[2].param for x in pts],
            first.(pts);
            color=TYPE_COLORS[t],
            ms=3,
            msw=0,
            label=Forca.TYPE_NAMES[t],
        )
    end
    return plot(pm; size=(900, 500))
end

# Sensitivity bars per event
function figure(::Val{:sensitivity}, d)
    isempty(d.events) && return plot(; framestyle=:none, title="no events")
    panels = map(enumerate(d.events)) do (ie, ev)
        rows = filter(r -> r.event == ie && !isnan(r.shift_per_percent), d.table)[1:min(
            end, 12
        )]
        return bar(
            string.(getfield.(rows, :parameter)),
            getfield.(rows, :shift_per_percent);
            orientation=:h,
            yflip=true,
            legend=false,
            xlabel="shift in $(d.param) per +1%",
            title=@sprintf("%s at %s = %.4g", ev.type, d.param, ev.param),
            titlefontsize=9,
        )
    end
    n = length(panels)
    return plot(panels...; layout=n, size=(500 * min(n, 3), 400 * cld(n, 3)))
end

# Every pair of sampled parameters, coloured by regime
function figure(::Val{:regimes}, d)
    names, X, labels = d.names, d.X, d.labels
    ulabels = first.(d.counts)
    cols = get(d, :colors, Dict())
    col = Dict(
        l => get(cols, l, PALETTE[mod1(i, length(PALETTE))]) for
        (i, l) in enumerate(ulabels)
    )
    panels = Any[]
    for a in 1:length(names), b in (a + 1):length(names)
        pl = plot(; xlabel=names[a], ylabel=names[b], legend=false)
        for l in ulabels
            idx = findall(==(l), labels)
            scatter!(pl, X[idx, a], X[idx, b]; ms=2, msw=0, color=col[l])
        end
        push!(panels, pl)
    end
    leg = plot(; legend=:left, framestyle=:none, grid=false)
    for l in ulabels
        scatter!(leg, [NaN], [NaN]; color=col[l], label=l)
    end
    push!(panels, leg)
    nc = min(3, length(panels))
    return plot(
        panels...; layout=length(panels), size=(380 * nc, 330 * cld(length(panels), nc))
    )
end

# Dispersion curves Re λ(k) of every sampled set, one panel per simulated outcome
function figure(::Val{:dispersion_sample}, d)
    panels = Any[]
    for (l, c) in d.counts
        rs = filter(r -> r.label == l && !isempty(r.λ), d.rows)
        isempty(rs) && continue
        pl = plot(; xlabel="k", ylabel="Re λ(k)", title="$l ($c runs)", legend=false)
        hline!(pl, [0.0]; color=:black, ls=:dash)
        for r in rs
            plot!(pl, d.ks, real.(r.λ); color=get(d.colors, l, :black), alpha=0.35, lw=1)
        end
        push!(panels, pl)
    end
    isempty(panels) && return plot(; framestyle=:none, title="no dispersion curves")
    nc = min(2, length(panels))
    return plot(
        panels...;
        layout=length(panels),
        size=(520 * nc, 380 * cld(length(panels), nc)),
        plot_title="Dispersion relation of the starting state, by simulated outcome",
    )
end

# Dispersion relation of one run: Re λ and Im λ against k, ring modes marked
function figure(::Val{:dispersion_run}, d)
    ks, λ = d.ks, d.λ
    pr = plot(ks, real.(λ); xlabel="k", ylabel="Re λ", label="", color=d.color, lw=2)
    hline!(pr, [0.0]; color=:black, ls=:dash, label="")
    kr = [2π * j / d.L for j in 0:(d.N ÷ 2 - 1) if 2π * j / d.L <= maximum(ks)]
    vline!(pr, kr; color=:gray, alpha=0.25, label="ring modes")
    pi_ = plot(
        ks, abs.(imag.(λ)); xlabel="k", ylabel="|Im λ|", label="", color=d.color, lw=2
    )
    return plot(
        pr,
        pi_;
        layout=(1, 2),
        size=(1000, 380),
        plot_title=d.title,
        plot_titlefontsize=9,
        margin=4Plots.mm,
    )
end

# Fold / Hopf curves for every value of the swept parameter
function figure(::Val{:sweep}, d)
    vals = [r.value for r in d.runs]
    lo, hi = extrema(vals)
    s1 = Symbol(d.param1)
    # without the pale end, too faint for lines on white
    colors = cgrad(cgrad(:inferno)[range(0, 0.85; length=64)])
    pc = plot(;
        xlabel=d.param1,
        ylabel=d.param2,
        title="Fold (dashed) and Hopf (solid) curves vs $(d.name3)",
        xlims=d.range1,
        ylims=d.range2,
        legend=false,
        colorbar_title=d.name3,
    )
    for r in d.runs,
        (kind, curves) in ((:fold, r.res.folds), (:hopf, r.res.hopfs)),
        c in curves

        x = getproperty(c, s1)
        plot!(
            pc,
            x,
            c.param;
            line_z=fill(r.value, length(x)),
            color=colors,
            clims=(lo, hi + eps(hi)),
            ls=kind == :fold ? :dash : :solid,
            colorbar=true,
        )
    end
    return plot(pc; size=(900, 550))
end

# PDE continuation: homogeneous and pattern branches, and the patterns
function figure(::Val{:space_atlas}, res)
    m, G = res.model, res.G
    # thick solid where stable, thin dashed where unstable, as in the diagram of a point
    # model
    function draw_branch!(pl, br, y, color)
        # so the two meet
        near(ok) = [any(ok[max(i - 1, 1):min(i + 1, end)]) for i in eachindex(ok)]
        plot!(pl, br.param, ifelse.(br.stable, y, NaN); color=color, lw=2.5)
        return plot!(
            pl, br.param, ifelse.(near(.!br.stable), y, NaN); color=color, lw=1, ls=:dash
        )
    end
    # then the states are profiles, and the minimum is just the edge
    fixed_ends = G.grid.boundary == :dirichlet
    r = m.record[1]
    kmax, kmin = Symbol(r, "_max"), Symbol(r, "_min")
    pb = plot(;
        xlabel=string(res.param1),
        ylabel=fixed_ends ? "$r (max over the domain)" : "$r (max / min over the domain)",
        title=fixed_ends ? "Steady states" : "Homogeneous states (black) and patterns",
        legend=false,
    )
    for br in res.homogeneous
        y = getproperty(br, kmax)
        draw_branch!(pb, br, y, :black)
        for sp in br.specialpoint
            sp.type in (:bp, :nd, :hopf, :fold) || continue
            scatter!(
                pb,
                [sp.param],
                [getproperty(sp.printsol, kmax)];
                ms=5,
                color=if sp.type in (:bp, :nd)
                    :blue
                elseif sp.type == :hopf
                    :red
                else
                    :green
                end,
            )
        end
    end
    for (i, pt) in enumerate(res.patterns)
        br = pt.branch
        c = PALETTE[mod1(i + 1, length(PALETTE))]
        for key in (fixed_ends ? (kmax,) : (kmax, kmin))
            draw_branch!(pb, br, getproperty(br, key), c)
        end
    end
    isnothing(res.ylims) || ylims!(pb, Tuple(Float64.(res.ylims)))
    isempty(res.patterns) && return plot(pb; size=(800, 450), margin=5Plots.mm)
    pp = plot(;
        xlabel="x",
        ylabel=string(r),
        title="Pattern at the end of each branch",
        legend=:outerright,
    )
    ir = variable_index(m, r)
    for (i, pt) in enumerate(res.patterns)
        sol = pt.branch.sol[end]
        q = Forca.set_param(res.params, res.param1, sol.p)
        L = Forca.domain_length(m, q)
        v = sol.x[((ir - 1) * G.grid.n_points + 1):(ir * G.grid.n_points)]
        if G.grid.dims == 1
            plot!(
                pp,
                G.grid.x .* L,
                v;
                color=PALETTE[mod1(i + 1, length(PALETTE))],
                label=@sprintf("%s = %.4g", res.param1, sol.p),
            )
        else
            xs, ys, V = Forca.grid_image(G, v, q)
            pp = heatmap(xs, ys, V'; c=:inferno, aspect_ratio=1, title="pattern 1: $r")
            break
        end
    end
    return plot(pb, pp; layout=(1, 2), size=(1300, 450), margin=5Plots.mm)
end

# Colours of the variables of a PDE simulation, the same at every time: the
# gradient given for each (`d.colors`), over the values it takes in the run
function _space_colours(d)
    G, sol = d.res.G, d.res.sol
    return map(enumerate(d.vars)) do (k, r)
        lo = minimum(minimum(Forca.grid_values(G, y, r)) for y in sol.u)
        hi = maximum(maximum(Forca.grid_values(G, y, r)) for y in sol.u)
        # round-off next to 0
        if abs(lo) < 1e-6 * abs(hi)
            lo = zero(lo)
        end
        if !(hi - lo > 1e-9 * (1 + abs(hi)))
            hi = lo + 1e-6 * (1 + abs(lo))
        end
        base = _colours(d.res.model, r, (lo, hi))
        return k <= length(d.colors) ? (; base..., c=d.colors[k]) : base
    end
end

# One variable on a 2D domain at saved time i; a map-shaped domain gets its outline
function _space_map(d, i, k, style; kw...)
    G, sol, p = d.res.G, d.res.sol, d.res.params
    xs, ys, V = Forca.grid_image(G, Forca.grid_values(G, sol.u[i], d.vars[k]), p)
    region = G.grid.region
    pl = heatmap(xs, ys, V'; style..., aspect_ratio=1, kw...)
    if isnothing(region)
        plot!(pl; xlabel="x", ylabel="y", xlims=extrema(xs), ylims=extrema(ys))
    else
        for ring in region.rings
            plot!(
                pl,
                [first.(ring); ring[1][1]],
                [last.(ring); ring[1][2]];
                color=:gray40,
                lw=0.6,
                label="",
            )
        end
        edge = 0.02 * Forca.region_size(region)
        plot!(
            pl;
            axis=false,
            ticks=false,
            background_color_inside=RGB(0.91, 0.95, 0.98),
            xlims=(region.x0 - edge, region.x0 + region.width + edge),
            ylims=(region.y0 - edge, region.y0 + region.height + edge),
        )
    end
    return pl
end

# (width, height) of a 2D panel `width` pixels wide, with `beside` of them for the colour
# bar and `above` for the title
function _space_panel_size(d, width; beside, above)
    region = d.res.G.grid.region
    shape = isnothing(region) ? 1.0 : region.height / region.width
    return (width, round(Int, clamp((width - beside) * shape, 0.5width, 2width)) + above)
end

_space_time(t) = @sprintf("t = %.5g", t)

function _space_means!(pl, d)
    G, sol = d.res.G, d.res.sol
    for (k, r) in enumerate(d.vars)
        plot!(
            pl,
            sol.t,
            [sum(Forca.grid_values(G, y, r)) / G.grid.n_points for y in sol.u];
            label=string(r),
            lw=2,
            color=k <= length(d.colors) ? cgrad(d.colors[k])[0.75] : PALETTE[k],
        )
    end
    return pl
end

# PDE simulation: space-time plots and the final profile (1D), or maps at four times (2D),
# and the means
function figure(::Val{:space_sim}, d)
    G, sol = d.res.G, d.res.sol
    styles = _space_colours(d)
    means = _space_means!(
        plot(;
            xlabel="t",
            title="mean over the domain",
            legend=length(d.vars) > 1 ? :best : false,
        ),
        d,
    )
    if G.grid.dims == 1
        panels = Any[
            heatmap(
                d.res.coords,
                sol.t,
                reduce(hcat, [Forca.grid_values(G, y, r) for y in sol.u])';
                styles[k]...,
                xlabel="x",
                ylabel="t",
                title="$r(x, t)",
            ) for (k, r) in enumerate(d.vars)
        ]
        push!(
            panels,
            plot(
                d.res.coords,
                Forca.grid_values(G, sol.u[end], d.vars[1]);
                xlabel="x",
                label="",
                title="final profile of $(d.vars[1])",
            ),
        )
        push!(panels, means)
        return plot(
            panels...;
            layout=length(panels),
            size=(550 * min(length(panels), 2), 400 * cld(length(panels), 2)),
        )
    end
    times = unique(round.(Int, range(1, length(sol.t); length=4)))
    # the colours of a row are explained once, over its first map
    label(k) = @sprintf("%s, colours from %.3g to %.3g", d.vars[k], styles[k].clims...)
    maps = [
        _space_map(
            d,
            i,
            k,
            styles[k];
            colorbar=false,
            titlefontsize=11,
            title=(i == first(times) ? label(k) * "\n" : "\n") * _space_time(sol.t[i]),
        ) for k in eachindex(d.vars) for i in times
    ]
    w, h = _space_panel_size(d, 330; beside=0, above=60)
    rows = length(d.vars)
    return plot(
        maps...,
        means;
        layout=@layout([grid(rows, length(times)); a{0.25h}]),
        size=(w * length(times), round(Int, rows * h / 0.75)),
        margin=3Plots.mm,
    )
end

# Animated GIF of a PDE simulation: one panel per variable, fixed colours
function draw(::Val{:space_gif}, d, path)
    G, sol = d.res.G, d.res.sol
    styles = _space_colours(d)
    anim = Animation()
    _each_frame(
        unique(round.(Int, range(1, length(sol.t); length=min(d.frames, length(sol.t)))))
    ) do i
        panels = map(eachindex(d.vars)) do k
            title = k == 1 ? "$(d.vars[k]), $(_space_time(sol.t[i]))" : string(d.vars[k])
            G.grid.dims == 2 && return _space_map(d, i, k, styles[k]; title)
            lo, hi = styles[k].clims
            return plot(
                d.res.coords,
                Forca.grid_values(G, sol.u[i], d.vars[k]);
                title,
                lw=2,
                label="",
                xlabel="x",
                ylims=(lo - 0.05(hi - lo), hi + 0.05(hi - lo)),
            )
        end
        w, h =
            G.grid.dims == 2 ? _space_panel_size(d, 430; beside=125, above=60) : (480, 360)
        return frame(
            anim,
            plot(
                panels...;
                layout=(1, length(panels)),
                size=(w * length(panels), h),
                margin=3Plots.mm,
            ),
        )
    end
    gif(anim, path; fps=d.fps, show_msg=false)
    return path
end

# Compile the drawing code once, at install (see src/precompile.jl)
@compile_workload begin
    withenv("GKSwstype" => "100") do
        Forca.PLOTTER[] = (kind, data, path) -> draw(Val(kind), data, path)
        Forca.run_tiny_jobs([
            ("sim", "mass"), ("sim", "field"), ("sim", "field", "field.dimension=2")
        ])
        Forca.PLOTTER[] = nothing
    end
end

end
