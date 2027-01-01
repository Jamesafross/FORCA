# compare.jl
# One set at several values of a parameter, side by side.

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
