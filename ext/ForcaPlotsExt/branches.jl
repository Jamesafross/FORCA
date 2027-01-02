# branches.jl
# The diagram of forca continue all, pattern, cycle and wave.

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

# The diagram of forca continue all, pattern, cycle or wave while it is drawn
struct _BranchPlot
    plot::Plots.Plot
    found::Forca.BranchMap
    # one of Forca.DIAGRAM_COLORS
    colors::NamedTuple
    # the variable drawn, by number
    r::Int
    # what the legend has already
    legend::Set{String}
    # every line drawn, and every marked point with its name: names keep off both
    lines::Vector{Vector{NTuple{2,Float64}}}
    marks::Vector{Tuple{String,Float64,Float64}}
end

# A text for the legend, the first time only
_legend!(B::_BranchPlot, text) = text in B.legend ? "" : (push!(B.legend, text); text)

# A line in two styles: each part also reaches the next point, so that the parts join up
function _line!(
    B::_BranchPlot,
    x,
    y,
    stable,
    (colour, unstable_colour),
    name;
    solid=:solid,
    broken=:dot,
    stable_word="stable",
)
    push!(B.lines, collect(zip(x, y)))
    for (ok, ls, word) in ((true, solid, stable_word), (false, broken, "unstable"))
        any(==(ok), stable) || continue
        show = [stable[i] == ok || (i > 1 && stable[i - 1] == ok) for i in eachindex(x)]
        plot!(
            B.plot,
            x,
            [s ? v : NaN for (v, s) in zip(y, show)];
            color=ok ? colour : unstable_colour,
            ls=ls,
            lw=ok ? 2 : 1.4,
            label=_legend!(B, "$name, $word"),
        )
    end
end

function _steady_lines!(B::_BranchPlot)
    for br in B.found.branches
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
                    push!(y, between[end].state[B.r]);
                    push!(st, br.growths[i] < 0)
                )
            end
            push!(x, br.values[i])
            push!(y, br.states[i][B.r])
            push!(st, br.growths[i] < 0)
        end
        _line!(
            B,
            x,
            y,
            st,
            B.colors.steady,
            isempty(B.found.model.inputs) ? "steady state" : "uniform state";
            broken=:dash,
        )
    end
end

function _pattern_lines!(B::_BranchPlot, patterns)
    for br in patterns
        pts = br.points
        all(q -> isnan(q.growth), pts) && continue
        stable = Forca.pattern_is_stable(br)
        onset = [br.uniform[B.r]]
        for extreme in (maximum, minimum)
            _line!(
                B,
                [br.onset; [q.param for q in pts]],
                [onset; [extreme(q.U[:, B.r]) for q in pts]],
                [stable[1]; stable],
                (B.colors.pattern, B.colors.pattern),
                "pattern",
            )
        end
    end
end

# Does the stability of a branch change at the event `e` between its points `i` and `i + 1`? A
# fold lies just beyond both, or between them.
function _changes_at(e, x, stable, i)
    stable[i] == stable[i + 1] && return false
    a, b = minmax(x[i], x[i + 1])
    a <= e.value <= b && return true
    near = x[max(i - 1, 1):min(i + 2, end)]
    return e.type == :fold &&
           min(abs(a - e.value), abs(b - e.value)) <= maximum(abs, diff(near))
end

# Limit cycles are tested only against changes that are the same everywhere in space
function _cycle_lines!(B::_BranchPlot, cycles)
    for q in cycles, extreme in (q.cycle.high, q.cycle.low)
        # with a name of their own only where they have colours of their own
        doubled = !isempty(q.parent) && B.colors.doubled != B.colors.cycle
        x, y, st = copy(q.cycle.values), extreme[:, 1], Forca.is_stable(q.cycle)
        # the exact period doublings and folds as points of the line, so that its style
        # changes there
        for e in q.cycle.events
            e.type in (:pd, :fold) || continue
            i = findfirst(i -> _changes_at(e, x, st, i), 1:(length(x) - 1))
            isnothing(i) && continue
            insert!(x, i + 1, e.value)
            insert!(y, i + 1, extreme === q.cycle.high ? e.high[1] : e.low[1])
            insert!(st, i + 1, st[i + 1])
        end
        _line!(
            B,
            x,
            y,
            st,
            doubled ? B.colors.doubled : B.colors.cycle,
            doubled ? "period-doubled cycle" : "limit cycle";
            stable_word=if isempty(B.found.model.inputs)
                "stable"
            else
                "stable to uniform changes"
            end,
        )
    end
end

function _wave_lines!(B::_BranchPlot)
    for (_, w) in B.found.waves
        isempty(w.points) && continue
        a, st = _recorded(w, B.found.model), Forca.wave_is_stable(w)
        x, ys = [q.param for q in w.points],
        [[Forca._wave_extrema(q, a)[i] for q in w.points] for i in (2, 1)]
        if !isnan(w.onset)
            u0 = B.found.followed[findfirst(
                f -> f.point.onset.param == w.onset, B.found.followed
            )].point.onset.state[B.r]
            x, ys, st = [w.onset; x], [[u0; y] for y in ys], [st[1]; st]
        end
        foreach(
            y -> _line!(B, x, y, st, (B.colors.wave, B.colors.wave), "travelling wave"), ys
        )
    end
end

# Two parameters move: the value of the second under that of the first
function _second_axis!(B::_BranchPlot)
    at = filter(
        v -> B.found.range[1] <= v <= B.found.range[2],
        Plots.optimize_ticks(B.found.range...; k_min=4, k_max=7)[1],
    )
    short(v) =
        @sprintf("%.3g", abs(v) < 1e-9 * (B.found.range[2] - B.found.range[1]) ? 0.0 : v)
    return plot!(
        B.plot;
        xticks=(
            at, [short(v) * "\n" * short(Forca.second_value(B.found.line, v)) for v in at]
        ),
        xlabel=_tex_name(B.found.name) *
               " (first row) and " *
               _tex_name(string(B.found.line.names[2])) *
               " (second row)",
        bottom_margin=9Plots.mm,
    )
end

function _onset_marks!(B::_BranchPlot)
    for f in B.found.followed
        o = f.point.onset
        scatter!(
            B.plot,
            [o.param],
            [o.state[B.r]];
            color=Forca.point_color(B.colors, o.type),
            ms=5,
            msc=:white,
            label=_legend!(
                B,
                if o.type == :fold
                    "saddle-node"
                else
                    first(split(Forca.TYPE_NAMES[o.type], " ("))
                end,
            ),
        )
        push!(B.marks, (f.point.name, o.param, o.state[B.r]))
    end
end

# Where limit cycles end with an infinite period, and where their period doubles; and the
# names of the branches that were found by simulation, which start at no point with a name
function _cycle_marks!(B::_BranchPlot, cycles)
    for q in cycles
        isnan(q.cycle.found_at) && continue
        i = argmax(q.cycle.high[:, 1])
        push!(B.marks, (q.name, q.cycle.values[i], q.cycle.high[i, 1]))
    end
    for q in cycles, (i, e) in enumerate(q.cycle.events)
        e.type in (:snic, :homoclinic, :pd) || continue
        name, text, marker = if e.type == :pd
            "period doubling", q.points[i], :rect
        elseif e.type == :snic
            "SNIC", "SNIC", :diamond
        else
            "homoclinic orbit", "HOM", :diamond
        end
        scatter!(
            B.plot,
            [e.value],
            [e.high[1]];
            marker,
            color=Forca.point_color(B.colors, e.type),
            ms=e.type == :pd ? 4 : 6,
            msc=:white,
            label=_legend!(B, name),
        )
        push!(B.marks, (text, e.value, e.high[1]))
    end
end

function _wave_marks!(B::_BranchPlot)
    for (_, w) in B.found.waves, c in w.changes
        a = _recorded(w, B.found.model)
        q = w.points[argmin([
            abs(q.param - c.param) + abs(q.speed - c.speed) for q in w.points
        ])]
        scatter!(
            B.plot,
            [c.param],
            [Forca._wave_extrema(q, a)[2]];
            marker=c.kind == :unlock ? :utriangle : :rect,
            color=B.colors.wave,
            ms=6,
            msc=:white,
            label=_legend!(
                B, c.kind == :unlock ? "neighbours unlock" : "a disturbance grows"
            ),
        )
    end
end

# The names of the marked points, off the lines and off each other
function _name_marks!(B::_BranchPlot)
    ylims!(B.plot, ylims(B.plot)...)
    place = _line_label_placer(
        B.found.range, ylims(B.plot), B.lines, [q[2:3] for q in B.marks]
    )
    for (nm, x, y) in B.marks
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
            B.plot,
            _leader(place, (x, y), (lx, ly), nm)...;
            color=:gray25,
            lw=0.6,
            label="",
        )
        annotate!(B.plot, lx, ly, text(nm, 9, :center, "Computer Modern"))
    end
end

# Beside the diagram: one wavelength of the pattern `near` of a branch
function _with_pattern_panel(B::_BranchPlot, br, near)
    H = size(near.U, 1) - 1
    pp = plot(
        vcat(0:H, (H + 1):2H) .* (π / H / br.k),
        near.U[vcat(1:(H + 1), H:-1:1), B.r];
        color=B.colors.pattern,
        lw=2,
        label="",
        xlabel="\$x\$, one wavelength",
        ylabel=_tex_name(string(B.found.model.record[1])),
        framestyle=:box,
        grid=false,
        fontfamily="Computer Modern",
        guidefontsize=12,
        tickfontsize=9,
        title="stable pattern at " *
              _tex_name(B.found.name)[1:(end - 1)] *
              @sprintf(" = %.3g\$", near.param),
        titlefontsize=11,
        margin=5Plots.mm,
    )
    return plot(
        B.plot,
        pp;
        layout=grid(1, 2; widths=[0.65, 0.35]),
        size=(1200, 560),
        dpi=200,
        top_margin=4Plots.mm,
    )
end

# All branches along one parameter, with the named bifurcations, and the stable pattern or
# the wave nearest the set if just one was followed
function figure(::Val{:branches}, d)
    found, colors = d.found, d.colors
    m = found.model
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
    B = _BranchPlot(
        pb, found, colors, variable_index(m, m.record[1]), Set{String}(), [], []
    )
    _steady_lines!(B)
    _pattern_lines!(B, patterns)
    _cycle_lines!(B, cycles)
    _wave_lines!(B)
    xlims!(pb, found.range...)
    isnothing(found.line) || _second_axis!(B)
    vline!(
        pb,
        [found.set];
        color=:gray30,
        ls=:dash,
        lw=0.8,
        label=_legend!(B, found.set_on_line ? "the set" : "nearest to the set"),
    )
    _onset_marks!(B)
    _cycle_marks!(B, cycles)
    _wave_marks!(B)
    _name_marks!(B)
    if length(found.waves) == 1 && !isempty(found.waves[1].second.points)
        return _with_wave_panels(B)
    end
    near =
        length(patterns) == 1 ? Forca._stable_pattern_near(patterns[1], found.set) : nothing
    isnothing(near) || return _with_pattern_panel(B, patterns[1], near)
    return plot(pb; size=(800, 560), dpi=200)
end

_recorded(w, m) = findfirst(==(variable_index(m, m.record[1])), w.split.core)

# Beside the diagram: the speed along the branch, and the recorded variables over one
# wavelength of the wave nearest the set
function _with_wave_panels(B::_BranchPlot)
    pb, found = B.plot, B.found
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
            color=B.colors.wave,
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
            color=B.colors.wave,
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
