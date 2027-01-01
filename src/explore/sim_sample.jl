# sim_sample.jl
# Random parameter sets, each simulated as a field on a ring and classified
# by what the field is doing over the last `window` time units of the run
# (make explore MODE=simulate):
#
#   steady       homogeneous and constant in time
#   hopf         homogeneous, oscillating in time (bulk oscillation)
#   turing       a stationary spatial pattern
#   turing_hopf  a pattern that moves or oscillates: travelling or standing
#                waves, or a pattern on top of a bulk oscillation
#   irregular    a moving pattern with no dominant wavelength (incoherent
#                local oscillations, spatio-temporal chaos)
#   diverged     the solver stopped or the solution blew up
#
# Every set is also labelled by the dispersion relation of the steady state
# it starts from (the linear prediction), so the two can be compared, and
# its dispersion curve Re λ(k) is kept for plotting.

"""
    DYNAMICS_COLORS

Plot colour of each simulated outcome (shared with the regime plots).
"""
const DYNAMICS_COLORS = Dict(
    "steady" => :gray,
    "hopf" => :red,
    "turing" => :blue,
    "turing_hopf" => :purple,
    "irregular" => :green,
    "diverged" => :black,
    "no_steady_state" => :orange,
    "error" => :brown,
)

_mean(x) = sum(x) / length(x)

"""
    oscillation_frequency(t, s)

Angular frequency of the signal `s(t)` from its mean crossings; NaN if it
crosses its mean fewer than three times.
"""
function oscillation_frequency(t, s)
    μ = _mean(s)
    tc = Float64[]
    for i in 2:length(s)
        a, b = s[i - 1] - μ, s[i] - μ
        if a < 0 <= b || a >= 0 > b
            push!(tc, t[i - 1] + (t[i] - t[i - 1]) * a / (a - b))
        end
    end
    length(tc) < 3 && return NaN
    return π * (length(tc) - 1) / (tc[end] - tc[1])
end

"""
    classify_dynamics(res; window = Inf, variable = nothing, tol = 1e-4)

What a field simulation from [`simulate_field`](@ref) is doing over its
last `window` time units, from one variable (default: the model's first
`record` variable). Writing u(x, t) = μ(t) + P(x, t), with μ the spatial
mean:

- the pattern is the largest spread max P − min P over the window;
- the bulk oscillation is max μ − min μ over the window;
- the pattern moves if its dominant ring mode drifts in phase (by more
  than 0.3 rad over the window, mod π) or its amplitude oscillates, or, for
  a pattern with no dominant mode, if its shape P(·, t)/‖P(·, t)‖ changes;
  growth or decay of a fixed shape does not count.

Amounts below `tol × (1 + |mean of u|)` count as zero; a spatial mean
that changes without oscillating is a run still settling, not a bulk
oscillation; a pattern under 20 % of a bulk oscillation is reported as a
weak modulation of the bulk oscillation. The label is
`"steady"` (no pattern, no bulk oscillation), `"hopf"` (bulk oscillation
only), `"turing"` (a pattern that does not move), `"turing_hopf"` (a
pattern that moves, or a pattern with a bulk oscillation), `"irregular"`
(a moving pattern whose dominant wavelength, with its two neighbours, holds
less than half of the pattern's power) or `"diverged"`.
A run whose
size shrinks by 30 % from each third of the window to the next is still
decaying towards the steady state and is labelled `"steady"`.

Returns a NamedTuple: `label`, `detail` (e.g. "travelling wave", "standing
wave", "still growing: raise t_end", "other homogeneous state"), `k_dom`
(dominant wavenumber of the pattern), `omega` (angular frequency, NaN if
not oscillating), `pattern_amp`, `bulk_amp`, `mean`.
"""
function classify_dynamics(res; window=Inf, variable=nothing, tol=1e-4)
    m, g, N = res.model, res.g, res.g.N
    r = variable_index(m, isnothing(variable) ? m.record[1] : variable)
    sol = res.sol
    t = sol.t
    failed = (;
        label="diverged",
        detail="solver stopped at t = $(isempty(t) ? 0.0 : t[end])",
        k_dom=NaN,
        omega=NaN,
        pattern_amp=NaN,
        bulk_amp=NaN,
        mean=NaN,
    )
    (string(sol.retcode) == "Success" && length(t) >= 4) || return failed
    idx = findall(>=(t[end] - window), t)
    if length(idx) < 4
        idx = max(1, length(t) - 3):length(t)
    end
    tw = t[idx]
    X = reduce(hcat, [collect(_grid_field(res, sol.u[i], r)) for i in idx])   # N × nt
    all(isfinite, X) || return failed
    μ = vec(sum(X; dims=1)) ./ N
    P = X .- μ'
    thr = tol * (1 + abs(_mean(μ)))

    spread = [maximum(c) - minimum(c) for c in eachcol(P)]
    pattern_amp = maximum(spread)
    bulk_amp = maximum(μ) - minimum(μ)
    # the bulk oscillates only if the spatial mean crosses its own mean (a
    # monotone drift is a run still settling); a pattern counts only above
    # 20 % of a bulk oscillation, and a bulk oscillation above 1 % of the pattern
    drifting = bulk_amp > thr && isnan(oscillation_frequency(tw, μ))
    has_bulk = bulk_amp > max(thr, 0.01pattern_amp) && !drifting
    has_pattern = pattern_amp > max(thr, has_bulk ? 0.2bulk_amp : 0.0)
    weak_pattern = !has_pattern && pattern_amp > max(thr, 0.01bulk_amp)

    # dominant ring mode of the pattern, its amplitude and phase over time
    C = g.T * P
    modes = 1:(N ÷ 2 - 1)
    amp(j, c) = hypot(C[mode_columns(g, j)[1], c], C[mode_columns(g, j)[2], c])
    power = [_mean([amp(j, c)^2 for c in axes(C, 2)]) for j in modes]
    jdom = isempty(modes) ? 0 : modes[argmax(power)]
    # share of the pattern's power in the dominant mode and its neighbours
    share = if isempty(modes)
        1.0
    else
        sum(power[max(1, jdom - 1):min(end, jdom + 1)]) / max(sum(power), floatmin())
    end
    k_dom = has_pattern && jdom > 0 ? 2π * jdom / g.L : 0.0

    # does the pattern move? Growth or decay of a fixed shape does not count.
    # Dominant mode: amplitude a(t), phase ϕ(t) and its drift mod π (a
    # standing wave flips sign but does not drift)
    cj, sj = jdom > 0 ? mode_columns(g, jdom) : (1, 1)
    a = jdom > 0 ? [amp(jdom, c) for c in axes(C, 2)] : zeros(length(tw))
    ϕ = [atan(C[sj, c], C[cj, c]) for c in axes(C, 2)]
    drift = if jdom > 0
        sum(abs(rem(ϕ[i] - ϕ[i - 1], π, RoundNearest)) for i in 2:length(ϕ))
    else
        0.0
    end
    amp_oscillates =
        jdom > 0 &&
        (maximum(a) - minimum(a)) > 0.1 * maximum(a) &&
        !isnan(oscillation_frequency(tw, a))
    # the shape P(·, t)/‖P(·, t)‖ of the whole pattern, for patterns with no dominant mode
    nrm = [sqrt(sum(abs2, c)) for c in eachcol(P)]
    big = findall(>(0.1 * maximum(nrm)), nrm)
    shape(c) = view(P, :, c) ./ nrm[c]
    reshaping =
        maximum(nrm) > 0 &&
        maximum(c -> sqrt(sum(abs2, shape(c) .- shape(big[end]))), big) > 0.05
    moving =
        pattern_amp > thr && (drift > 0.3 || amp_oscillates || (share < 0.5 && reshaping))

    # still growing or decaying? compare the three thirds of the window
    h = length(tw) ÷ 3
    size_of(cols) = maximum(spread[cols]) + maximum(μ[cols]) - minimum(μ[cols])
    a1, a2, a3 = size_of(1:h), size_of((h + 1):2h), size_of((2h + 1):length(tw))
    decaying = a3 < 0.7a2 && a2 < 0.7a1
    growing = a3 > 1.4a2 && a2 > 1.4a1 && a1 > thr

    # frequency: of the spatial mean, else of the dominant mode's cos part
    omega = if has_bulk
        oscillation_frequency(tw, μ)
    elseif (has_pattern && moving && jdom > 0)
        oscillation_frequency(tw, C[mode_columns(g, jdom)[1], :])
    else
        NaN
    end

    label, detail = if !has_pattern && !has_bulk
        "steady",
        if abs(μ[end] - res.u[r]) < max(thr, 1e-3 * abs(res.u[r]))
            "starting state"
        else
            "other homogeneous state"
        end
    elseif decaying
        "steady", "still decaying: raise t_end"
    elseif !has_pattern
        "hopf",
        if weak_pattern
            "bulk oscillation with a weak spatial modulation"
        else
            "bulk oscillation"
        end
    elseif !moving && !has_bulk
        "turing", "stationary pattern"
    elseif moving && share < 0.5
        "irregular", "no dominant wavelength: incoherent or spatio-temporal chaos"
    else
        steady_amp = (maximum(a) - minimum(a)) < 0.1 * _mean(a)
        "turing_hopf",
        if !moving
            "pattern with bulk oscillation"
        elseif (steady_amp && drift > π)
            "travelling wave"
        elseif amp_oscillates && drift < π / 2
            "standing wave"
        else
            "mixed waves"
        end
    end
    if growing
        detail *= "; still growing: raise t_end"
    end
    if drifting && label == "steady"
        detail = "mean still drifting: raise t_end"
    elseif drifting && occursin("raise t_end", detail)
        detail *= "; mean still drifting"
    elseif drifting
        detail *= "; mean still drifting: raise t_end"
    end
    if has_pattern && label != "steady" && jdom >= N ÷ 2 - 2
        detail *= "; grid-scale pattern: raise n_x"
    end
    return (; label, detail, k_dom, omega, pattern_amp, bulk_amp, mean=_mean(μ))
end

"""
    linear_label(ks, λs)

Label of a homogeneous steady state from its dispersion relation `λs` at
wavenumbers `ks`: `"stable"`, or the types of its unstable modes joined by
"+" (`hopf`, `turing`, `turing_hopf`, `real`, …). With the [`spectra`](@ref) instead of the
fastest growth at each k, a mode below a faster one is found too.
"""
function linear_label(ks, λs)
    md = unstable_modes(ks, λs)
    return isempty(md) ? "stable" : join(sort(unique(string.(getfield.(md, :type)))), "+")
end

"""
    sample_dynamics(m, p, ranges, fs, sc; n = 100, method = "lhs", seed = 1,
                    steady = SteadyStateSettings(), window = 300.0, tol = 1e-4,
                    variable = nothing, n_examples = 2)

Draw `n` parameter sets from `ranges` (Dict name => (lo, hi)), Latin
hypercube or uniform random. For each: find the homogeneous steady states,
take the one chosen by `sc["which_state"]`, compute its dispersion relation
on `fs.ks`, simulate the field on a ring with [`simulate_field`](@ref)
(settings `sc`, as in `[simulate_field]`; each run gets its own random
seed) and classify the last `window` time units with
[`classify_dynamics`](@ref). Runs on all threads.

Returns `(names, X, rows, examples)`: `X` is the n×d matrix of values, each
row a NamedTuple with the simulated `label` and `detail`, the `linear`
label, the dispersion relation `λ` and the fields of `classify_dynamics`;
`examples` maps each label to up to `n_examples` `(index, simulation)`
pairs, for plotting.
"""
function sample_dynamics(
    m::Model,
    p,
    ranges,
    fs::FieldSettings,
    sc;
    n=100,
    method="lhs",
    seed=1,
    decimals=3,
    kw...,
)
    names, X = draw_sets(ranges; n, method, seed, decimals)
    return simulate_sets(m, p, names, X, fs, sc; seed, kw...)
end

"""
    simulate_sets(m, p, names, X, fs, sc; seed = 1, steady = SteadyStateSettings(),
                  window = 300.0, tol = 1e-4, variable = nothing, n_examples = 2)

Simulate and classify given parameter sets: row i of `X` holds the values
of the parameters `names`. Same as [`sample_dynamics`](@ref), which calls
it, and returns `(names, X, rows, examples)` likewise.
"""
function simulate_sets(
    m::Model,
    p,
    names,
    X,
    fs::FieldSettings,
    sc;
    seed=1,
    steady=SteadyStateSettings(),
    window=300.0,
    tol=1e-4,
    variable=nothing,
    n_examples=2,
)
    n = size(X, 1)
    t_end = Float64(get(sc, "t_end", 1000.0))
    rows = Vector{Any}(undef, n)
    examples = Dict{String,Vector{Any}}()
    lk = ReentrantLock()
    errors = fill("", n)
    pr = Progress(n, "runs")
    blank(label, detail; linear="", λ=ComplexF64[], L=NaN, N=0) = (;
        label,
        detail,
        linear,
        λ,
        k_dom=NaN,
        omega=NaN,
        pattern_amp=NaN,
        bulk_amp=NaN,
        mean=NaN,
        growth=NaN,
        k_c=NaN,
        omega_c=NaN,
        L,
        N,
    )
    Threads.@threads for i in 1:n
        pi_ = p
        for (j, nm) in enumerate(names)
            pi_ = set_param(pi_, nm, X[i, j])
        end
        rows[i] = try
            states = find_steady_states(m, pi_; settings=steady)
            if isempty(states)
                blank("no_steady_state", "")
            else
                probes = [field_probe(u, m, pi_, fs) for u in states]
                u = states[pick_state(states, probes, get(sc, "which_state", 1))]
                λs = spectra(field_level(m, fs), u, pi_, fs.ks)
                λ = first.(λs)
                ic = argmax(real.(λ))
                sci = merge(
                    sc,
                    Dict{String,Any}(
                        "seed" => seed + i, "save_from" => max(0.0, t_end - window)
                    ),
                )
                res = simulate_field(m, pi_, fs, sci; state=u, verbose=false)
                c = classify_dynamics(res; window, tol, variable)
                lock(lk) do
                    ex = get!(examples, c.label, Any[])
                    length(ex) < n_examples && push!(ex, (i, res))
                end
                merge(
                    c,
                    (;
                        linear=linear_label(fs.ks, λs),
                        λ,
                        growth=real(λ[ic]),
                        k_c=fs.ks[ic],
                        omega_c=abs(imag(λ[ic])),
                        L=res.g.L,
                        N=res.g.N,
                    ),
                )
            end
        catch err
            err isa InterruptException && rethrow()
            errors[i] = _short_error(err)
            blank("error", errors[i])
        end
        tick!(pr, rows[i].label)
    end
    _warn_errors(errors, "runs")
    return names, X, rows, examples
end

"""
    sim_sample_settings(cfg)

`[sim_sample]` merged over [`field_sim_settings`](@ref), with the defaults
of `make explore MODE=simulate` (`perturb = "random"`, `amplitude = 0.01`,
`t_end = 1000`, `window = 300`, `save_every = 0.25`).
"""
function sim_sample_settings(cfg)
    sc = merge(
        field_sim_settings(cfg),
        Dict{String,Any}(
            "perturb" => "random",
            "amplitude" => 0.01,
            "t_end" => 1000.0,
            "window" => 300.0,
            "save_every" => 0.25,
        ),
    )
    for (k, v) in _section(cfg, "sim_sample")
        if !(v isa AbstractDict)
            sc[k] = v
        end
    end
    return sc
end

"""
    run_sim_sample(cfg)

`make explore MODE=simulate`: draw `n` random parameter sets from
`[sim_sample.ranges]` (or `[sample.ranges]`), simulate each as a field on
a ring and classify the last `window` time units as steady, hopf, turing,
turing_hopf or irregular ([`sample_dynamics`](@ref)). Ring settings come from
`[simulate_field]`, overridden by `[sim_sample]`. Saves in
results/<name>/sim_sample/: sim_samples.csv (one row per set, with the
simulated and the linear label), counts.txt (simulated against linear
labels), and with Plots loaded regimes.png (pairs of parameters coloured by
outcome), dispersion.png (every dispersion curve, by outcome) and, in
examples/, a space-time plot, the dispersion relation and a parameter file
for a few runs of each outcome.

With `keep = ["turing", "turing_hopf"]` (linear labels, as in `make explore
MODE=sample`), `n_screen` sets are first labelled by the dispersion
relation alone ([`sample_regimes`](@ref)); the kept ones are saved by
label in sets_by_regime.toml ([`group_by_regime`](@ref)) and up to `n` of
them are simulated.
"""
function run_sim_sample(cfg)
    m, p = cfg["_model"], model_params(cfg)
    isempty(m.inputs) &&
        isempty(m.diffusion) &&
        error(
            "make explore MODE=simulate needs a field model (inputs with kernels, or diffusion)",
        )
    ss = _section(cfg, "sim_sample")
    rsec = haskey(ss, "ranges") ? ss["ranges"] : _section(_section(cfg, "sample"), "ranges")
    isempty(rsec) &&
        error("Give the parameter ranges in [sim_sample.ranges] (or [sample.ranges])")
    ranges = Dict(String(k) => Tuple(Float64.(v)) for (k, v) in rsec)
    for nm in keys(ranges)
        is_parameter(m, nm) ||
            error("[sim_sample.ranges] '$nm' is not a parameter of model \"$(m.name)\"")
    end
    sc = sim_sample_settings(cfg)
    fs = field_settings(cfg)
    n = Int(get(sc, "n", 100))
    window = Float64(sc["window"])
    var = get(sc, "variable", "")
    variable = isempty(var) ? nothing : Symbol(var)
    opts = (;
        seed=Int(get(sc, "seed", 1)),
        steady=steady_state_settings(cfg),
        window,
        tol=Float64(get(sc, "tol", 1e-4)),
        variable,
        n_examples=Int(get(sc, "examples", 2)),
    )
    keep = get(sc, "keep", String[])
    decimals = _decimals(sc, _section(cfg, "sample"))
    names, X, rows, examples = if isempty(keep)
        @printf(
            "Simulating %d random parameter sets over %s (t_end = %g, classifying the last %g) on %d thread(s) …\n",
            n,
            join(sort(collect(keys(ranges))), ", "),
            Float64(sc["t_end"]),
            window,
            Threads.nthreads()
        )
        sample_dynamics(
            m, p, ranges, fs, sc; n, method=get(sc, "method", "lhs"), decimals, opts...
        )
    else
        # fast linear screen first, then simulate only the sets of the kept regimes
        nscreen = Int(get(sc, "n_screen", 10n))
        @printf(
            "Screening %d parameter sets with the dispersion relation, keeping %s …\n",
            nscreen,
            join(keep, ", ")
        )
        nm, Xs, res = sample_regimes(
            level_from_config(cfg, "field"),
            p,
            ranges;
            n=nscreen,
            method=get(sc, "method", "lhs"),
            seed=opts.seed,
            decimals,
            show=keep,
        )
        groups = group_by_regime(nm, Xs, res; keep)
        save_regime_sets(
            joinpath(results_dir(cfg, "sim_sample"), "sets_by_regime.toml"), groups
        )
        for l in sort(collect(keys(groups)))
            @printf("  %-36s %5d\n", l, length(groups[l]))
        end
        idx = sort(findall(r -> keeps_label(r.label, keep), res))[1:min(end, n)]
        isempty(idx) && error(
            "No screened set has a label in keep = $keep; labels found: " *
            join(sort(unique(r.label for r in res)), ", "),
        )
        @printf(
            "Simulating %d of them (t_end = %g, classifying the last %g) on %d thread(s) …\n",
            length(idx),
            Float64(sc["t_end"]),
            window,
            Threads.nthreads()
        )
        simulate_sets(m, p, nm, Xs[idx, :], fs, sc; opts...)
    end
    n = size(X, 1)

    labels = [r.label for r in rows]
    counts = sort([(l, count(==(l), labels)) for l in unique(labels)]; by=x -> -x[2])
    lin = sort(unique(r.linear for r in rows if !isempty(r.linear)))
    println("\nWhat the field does at the end of the run:")
    for (l, c) in counts
        @printf("  %-16s %5d  (%.1f%%)\n", l, c, 100c / n)
    end
    dir = results_dir(cfg, "sim_sample")
    open(joinpath(dir, "sim_samples.csv"), "w") do io
        println(
            io,
            join(names, ","),
            ",label,detail,linear_label,k_dom,omega,pattern_amp,bulk_amp,mean,",
            "growth,k_c,omega_c,L,N",
        )
        for i in 1:n
            r = rows[i]
            println(
                io,
                join((@sprintf("%.8g", x) for x in X[i, :]), ","),
                ",",
                r.label,
                ",\"",
                replace(r.detail, "\"" => "'"),
                "\",",
                r.linear,
                ",",
                join(
                    (
                        @sprintf("%.6g", x) for x in (
                            r.k_dom,
                            r.omega,
                            r.pattern_amp,
                            r.bulk_amp,
                            r.mean,
                            r.growth,
                            r.k_c,
                            r.omega_c,
                            r.L,
                        )
                    ),
                    ",",
                ),
                ",",
                r.N,
            )
        end
    end
    open(joinpath(dir, "counts.txt"), "w") do io
        for out in (stdout, io)
            println(
                out,
                "\nSimulated outcome (rows) against linear prediction of the starting state (columns):",
            )
            @printf(out, "%-16s", "")
            for l in lin
                @printf(out, " %14s", l)
            end
            println(out)
            for (l, _) in counts
                @printf(out, "%-16s", l)
                for ll in lin
                    @printf(out, " %14d", count(r -> r.label == l && r.linear == ll, rows))
                end
                println(out)
            end
        end
    end
    save_plot(
        :regimes,
        (; names, X, labels, counts, colors=DYNAMICS_COLORS),
        joinpath(dir, "regimes.png"),
    )
    save_plot(
        :dispersion_sample,
        (; ks=fs.ks, rows, counts, colors=DYNAMICS_COLORS),
        joinpath(dir, "dispersion.png"),
    )
    for (l, ex) in examples, (i, res) in ex
        exdir = joinpath(dir, "examples", "$(l)_$(i)")
        mkpath(exdir)
        vals = Dict(nm => X[i, j] for (j, nm) in enumerate(names))
        write_param_file(cfg, joinpath(exdir, "params.toml"); values=vals)
        title =
            "$l ($(rows[i].detail)); " *
            join((@sprintf("%s=%.4g", nm, v) for (nm, v) in sort(collect(vals))), ", ")
        save_plot(:spacetime, (; res, title), joinpath(exdir, "spacetime.png"))
        save_plot(
            :dispersion_run,
            (;
                ks=fs.ks,
                λ=rows[i].λ,
                L=res.g.L,
                N=res.g.N,
                title,
                color=get(DYNAMICS_COLORS, l, :black),
            ),
            joinpath(exdir, "dispersion.png"),
        )
    end
    println("Saved results in ", dir)
    return names, X, rows
end
