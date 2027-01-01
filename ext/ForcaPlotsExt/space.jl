# space.jl
# PDE models: branches, patterns and simulations on a line or a map.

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
