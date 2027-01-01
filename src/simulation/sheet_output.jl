# sheet_output.jl
# Save a run on the sheet, plot it, and read it back.

"""
    save_field_run(res::SheetRun, dir; title = "", t_plot = Inf, gif = false, gif_frames = 150, gif_fps = 15, show = Symbol[])

Save a 2D simulation: `trace.csv` (mean, range and target mode over the
whole run), `final_<variable>.csv` (the last frame on the grid),
`frames_<variable>.f32` (all kept frames: Float32, x fastest, then y, then
time; `frame_times.csv` lists the times), `summary.txt` and, with Plots
loaded, `pattern.png` (and `pattern.gif` with `gif = true`) of the last `t_plot`
time units. `show` lists the variables to draw (default: the first two record
variables); pattern.png draws the first of them. Returns the summary.
"""
function save_field_run(res::SheetRun, dir; title="", kw...)
    # the last fifth of the run: an earlier window would include the starting noise
    window = res.trace.t[end] / 5
    g, growth, rough = res.g, measured_growth(res), unresolved_power(res; window)
    c = classify_dynamics(res; window)
    @printf(
        "Measured growth at the target k: %s (predicted %.4g)\n",
        isnan(growth) ? "n/a" : @sprintf("%.4g", growth),
        real(res.λ)
    )
    @printf(
        "End state: %s (%s)%s\n",
        c.label,
        c.detail,
        c.k_dom > 0 ? @sprintf(", dominant k = %.4g", c.k_dom) : ""
    )
    c.pattern_amp > 1e-3 && warn_unresolved(rough)
    tr = res.trace
    write_csv(
        joinpath(dir, "trace.csv"),
        ["t,mean,min,max,target_mode"],
        (sig.(row, 8) for row in zip(tr.t, tr.mean, tr.low, tr.high, tr.mode)),
    )
    write_csv(joinpath(dir, "frame_times.csv"), ["t"], ((sig(t, 8),) for t in res.sol.t))
    remove_stale_variables(dir, res.model, v -> ("frames_$v.f32", "final_$v.csv"))
    for (r, name) in enumerate(res.model.record)
        open(joinpath(dir, "frames_$name.f32"), "w") do io
            return foreach(f -> write(io, htol.(f[:, r])), res.sol.u)
        end
        X = reshape(res.sol.u[end][:, r], g.n, g.n)
        write_csv(
            joinpath(dir, "final_$name.csv"),
            ["y\\x"; sig.(g.axis.x, 6)],
            ([sig(g.axis.x[b], 6); sig.(X[:, b], 8)] for b in 1:g.n),
        )
    end
    summary = (;
        label=c.label,
        detail=c.detail,
        k_dom=c.k_dom,
        omega=c.omega,
        stripes=c.stripes,
        sync=c.sync,
        burst_period=c.burst_period,
        burst_pulses=c.burst_pulses,
        burst_sync=c.burst_sync,
        k_target=res.k,
        lambda_re=real(res.λ),
        lambda_im=imag(res.λ),
        growth_measured=growth,
        dimension=2,
        L=g.L,
        n_x=g.n,
        directions=res.F.directions,
        frames=length(res.sol.t),
        boundary=boundary_name(res.F.edges),
        perturb=res.kind,
        amplitude=res.amplitude,
    )
    open(joinpath(dir, "summary.txt"), "w") do io
        for (key, val) in pairs(summary)
            println(io, key, " = ", val)
        end
    end
    plot_field_run(res, dir; title, kw...)
    return summary
end

function last_window(res::SheetRun, t_plot)
    t = res.sol.t
    (length(t) < 2 || !isfinite(t_plot)) && return res
    idx = findall(>=(t[end] - t_plot), t)
    return setproperties(
        res, (; sol=(; t=t[idx], u=res.sol.u[idx], retcode=res.sol.retcode))
    )
end

function plot_field_run(
    res::SheetRun,
    dir;
    title="",
    t_plot=Inf,
    gif=false,
    gif_frames=150,
    gif_fps=15,
    show=Symbol[],
)
    # the start is kept for the classification, not for the plots
    t = res.sol.t
    kept = length(t) > 2 ? t[end] - t[2] : Inf
    w = last_window(res, min(t_plot, kept))
    vars = plotted_variables(res.model, show)
    out = save_plot(:sheet, (; res=w, title, vars), joinpath(dir, "pattern.png"))
    isnothing(out) && return nothing
    if gif
        file = save_plot(
            :sheet_gif,
            (; res=w, title, vars, frames=gif_frames, fps=gif_fps),
            joinpath(dir, "pattern.gif"),
        )
        isnothing(file) || println("Animation: ", file)
    end
    return out
end

"A 2D simulation saved by [`save_field_run`](@ref) in `dir`, read back to plot it again."
function read_sheet_run(cfg::AbstractDict, dir)
    m = cfg["_model"]
    isfile(joinpath(dir, "trace.csv")) || error(
        "No saved 2D simulation in $dir: run make sim MODE=space first (same PARAMS and SET)",
    )
    summ = Dict(
        strip(a) => strip(b) for (a, b) in (
            split(l, '='; limit=2) for
            l in eachline(joinpath(dir, "summary.txt")) if occursin('=', l)
        )
    )
    num(key) = parse(Float64, summ[key])
    g = SheetGrid(num("L"), parse(Int, summ["n_x"]))
    t = [
        parse(Float64, l) for
        l in Iterators.drop(eachline(joinpath(dir, "frame_times.csv")), 1)
    ]
    for name in m.record
        isfile(joinpath(dir, "frames_$name.f32")) || error(
            "$name was not saved in $dir: simulate again with show = \"$name\" (forca sim … --show $name)",
        )
    end
    data = [
        ltoh.(
            reshape(
                reinterpret(Float32, read(joinpath(dir, "frames_$name.f32"))),
                g.N,
                length(t),
            ),
        ) for name in m.record
    ]
    rows = [
        parse.(Float64, split(l, ',')) for
        l in Iterators.drop(eachline(joinpath(dir, "trace.csv")), 1)
    ]
    col(i) = [r[i] for r in rows]
    trace = (; t=col(1), mean=col(2), low=col(3), high=col(4), mode=col(5))
    k = num("k_target")
    return SheetRun(
        m,
        (;
            t,
            u=[reduce(hcat, [X[:, i] for X in data]) for i in eachindex(t)],
            retcode=:Success,
        ),
        trace,
        g,
        Float64[],
        round(Int, k * g.L / 2π),
        k,
        complex(num("lambda_re"), num("lambda_im")),
        String(summ["perturb"]),
        num("amplitude"),
        nothing,
    )
end
