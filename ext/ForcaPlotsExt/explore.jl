# explore.jl
# Figures of forca instabilities and forca explore: onset maps, sensitivity, samples, sweeps.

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
