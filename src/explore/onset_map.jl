# onset_map.jl
# Field analysis: every instability of the homogeneous state along param1, and onset curves
# in the plane of param1 and param2 (make instabilities).

_range_of(sec, key) = Tuple(Float64.(sec[key]))

function _print_events(events, name)
    isempty(events) && println("  none")
    for ev in events
        @printf(
            "  %-30s at %s = %.6g   k_c = %.4g   ω_c = %.4g\n",
            get(TYPE_NAMES, ev.type, string(ev.type)),
            name,
            ev.param,
            ev.k,
            ev.ω
        )
    end
end

# --------------------------------------------------------------------------
# Field analysis

"""
    field_onset_map(level, p, param1, range1, param2, range2; n1 = 150, n2 = 30)

For `n2` values of `param2`, locate every instability along `param1` (with
[`locate_events`](@ref)). Returns a vector of `(value of param2, event)`;
plotted, these trace the onset curve of each instability type.
"""
function field_onset_map(
    L::Level, p::Parameters, param1, range1, param2, range2; n1=150, n2=30
)
    out = Tuple{Float64,Event}[]
    for v in range(range2[1], range2[2]; length=n2)
        for e in locate_events(L, set_param(p, param2, v), param1, range1; n=n1)
            push!(out, (v, e))
        end
    end
    return out
end

"""
    run_instabilities(cfg)

`make instabilities`: instabilities at every wavelength, with `[field]`, `[continuation]`
(param1/range1, param2/range2) and `[instabilities]` (`n1`, `n2`; `n2 = 0`
skips the onset map). Prints every instability along param1 and saves
events.csv, dispersion.csv, onset_map.csv (and plots with Plots loaded) in
results/<name>/instabilities/.
"""
function run_instabilities(cfg::AbstractDict)
    m, p = cfg["_model"], model_params(cfg)
    L = level_from_config(cfg, "space")
    e = _section(cfg, "continuation")
    sc = _section(cfg, "instabilities")
    n1, n2 = Int(get(sc, "n1", 150)), Int(get(sc, "n2", 30))
    s1, range1 = e["param1"], _range_of(e, "range1")
    dir = results_dir(cfg, "instabilities")
    println(
        if isempty(m.inputs)
            ""
        else
            "Kernels: " * join(("$(i.name) $(i.kernel)" for i in m.inputs), ", ") * "; "
        end,
        "k ∈ [0, $(round(maximum(L.field.ks), sigdigits = 3))]",
    )
    events = locate_events(L, p, s1, range1; n=n1)
    println("\nInstabilities of the homogeneous state along $s1:")
    _print_events(events, s1)
    write_events(joinpath(dir, "events.csv"), s1, events, m)

    # dispersion curves on each side of every event
    δ = 0.01 * (range1[2] - range1[1])
    curves = []
    for ev in events, side in (-1, 1)
        isempty(ev.state) && continue
        pv = set_param(p, s1, ev.param + side * δ)
        u, ok = newton(m, pv, ev.state)
        ok || continue
        push!(curves, (event=ev, side, λ=dispersion(u, m, pv, @something(L.field))))
    end
    write_csv(
        joinpath(dir, "dispersion.csv"),
        ["event", "type", s1, "k", "re_lambda", "im_lambda"],
        (
            (
                i,
                c.event.type,
                sig(c.event.param + c.side * δ, 10),
                sig(k, 6),
                sig(real(λ), 8),
                sig(imag(λ), 8),
            ) for (i, c) in enumerate(curves) for (k, λ) in zip(L.field.ks, c.λ)
        ),
    )
    save_plot(
        :dispersion, (; ks=L.field.ks, curves, param=s1), joinpath(dir, "dispersion.png")
    )

    om = Tuple{Float64,Event}[]
    if n2 > 0 && haskey(e, "param2")
        s2, range2 = e["param2"], _range_of(e, "range2")
        println("\nOnset map: $n2 values of $s2 × $n1 of $s1 …")
        om = field_onset_map(L, p, s1, range1, s2, range2; n1, n2)
        write_csv(
            joinpath(dir, "onset_map.csv"),
            [s2, "type", s1, "k_c", "omega_c"],
            (
                (sig(v, 10), ev.type, sig(ev.param, 10), sig(ev.k, 6), sig(ev.ω, 6)) for
                (v, ev) in om
            ),
        )
        save_plot(
            :onset_map,
            (; om, param1=s1, param2=s2, range1, range2),
            joinpath(dir, "onset_map.png"),
        )
    end
    println("Saved results in ", dir)
    return events, om
end
