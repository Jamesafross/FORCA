# sheet.jl
# A field on a sheet: snapshots and GIF.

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
