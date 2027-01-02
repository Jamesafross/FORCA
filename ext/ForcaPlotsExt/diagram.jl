# diagram.jl
# The bifurcation diagram of forca continue, in the style of XPP and AUTO.

# XPP/AUTO-style bifurcation diagram (data from Forca.diagram_data):
#   steady states: stable thick solid, unstable thin dashed
#   limit cycles: max and min (or amplitude), stable filled circles, unstable open circles
#   2-parameter panel: LP (fold) curves, HB (Hopf) curves, curves from codim-2 points
#   colours: DIAGRAM_COLORS (src/continuation/colors.jl)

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
    s, colors = d.settings, d.settings.colors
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
                color=colors.steady[seg.stable ? 1 : 2],
                lw=seg.stable ? 2.5 : 1.0,
                ls=seg.stable ? :solid : :dash,
                label="",
            )
        end
        any(seg -> seg.stable, d.segments) && plot!(
            pl,
            [NaN],
            [NaN];
            color=colors.steady[1],
            lw=2.5,
            label="stable steady state",
        )
        any(seg -> !seg.stable, d.segments) && plot!(
            pl,
            [NaN],
            [NaN];
            color=colors.steady[2],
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
                color=colors.cycle[1],
                label="stable limit cycle",
            )
            any(.!st) && scatter!(
                pl,
                o.x[.!st],
                o.y[.!st];
                ms=2.5,
                msw=0.8,
                mc=:white,
                msc=colors.cycle[2],
                label="unstable limit cycle",
            )
        end
        isnothing(s.xlims) || xlims!(pl, s.xlims...)
        isnothing(s.ylims) || ylims!(pl, s.ylims...)
        _draw_points!(
            pl, d.points, s.labels; colors=q -> Forca.point_color(colors, q.kind), ms=5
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
                (Forca.point_color(colors, "fold"), :solid, "LP (fold)")
            elseif c.kind == "hopf"
                (Forca.point_color(colors, "hopf"), :solid, "HB (Hopf)")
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
