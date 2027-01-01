# ring.jl
# The GIF of a field simulation on a ring.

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
