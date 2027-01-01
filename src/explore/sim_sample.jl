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
    linear_label(ks, λs; one_way = false)

Label of a homogeneous steady state from its dispersion relation `λs` at
wavenumbers `ks`: `"stable"`, or the types of its unstable modes joined by
"+" (`hopf`, `turing`, `turing_hopf`, `real`, …). With the [`spectra`](@ref) instead of the
fastest growth at each k, a mode below a faster one is found too.
"""
function linear_label(ks::AbstractVector, λs; one_way=false)
    md = if λs isa AbstractVector{<:AbstractVector}
        unstable_modes(ks, λs; one_way)
    else
        unstable_modes(ks, λs)
    end
    return isempty(md) ? "stable" : join(sort(unique(string.(getfield.(md, :type)))), "+")
end

"""
    sample_dynamics(m, p, ranges, fs, sc; n = 100, method = "lhs", seed = 1,
                    steady = SteadyStateSettings(), window = 300.0, tol = 1e-4,
                    variable = nothing, n_examples = 2)

Draw `n` parameter sets from `ranges` (Dict name => (lo, hi)), Latin
hypercube or uniform random. For each: find the homogeneous steady states,
take the one chosen by `sc["which_state"]`, compute its dispersion relation
on `fs.ks`, simulate the field on a ring with [`simulate_space`](@ref)
(settings `sc`, as in `[simulate_space]`; each run gets its own random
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
    p::Parameters,
    ranges,
    fs::FieldSettings,
    sc::AbstractDict;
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
    p::Parameters,
    names,
    X,
    fs::FieldSettings,
    sc::AbstractDict;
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
                res = simulate_space(m, pi_, fs, sci; state=u, verbose=false)
                c = classify_dynamics(res; window, tol, variable)
                lock(lk) do
                    ex = get!(examples, c.label, Any[])
                    length(ex) < n_examples && push!(ex, (i, res))
                end
                merge(
                    c,
                    (;
                        linear=linear_label(fs.ks, λs; one_way=has_advection(m)),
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
function sim_sample_settings(cfg::AbstractDict)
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
`[simulate_space]`, overridden by `[sim_sample]`. Saves in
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
function run_sim_sample(cfg::AbstractDict)
    m, p = cfg["_model"], model_params(cfg)
    is_spatial(m) || error(
        "make explore MODE=simulate needs a model in space (inputs with kernels, diffusion or advection)",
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
    names, X, rows, examples = if isempty(get(sc, "keep", String[]))
        _simulate_random_sets(cfg, m, p, ranges, fs, sc, n, opts)
    else
        _simulate_kept_sets(cfg, m, p, ranges, fs, sc, n, opts)
    end

    labels = [r.label for r in rows]
    counts = sort([(l, count(==(l), labels)) for l in unique(labels)]; by=x -> -x[2])
    println("\nWhat the field does at the end of the run:")
    for (l, c) in counts
        @printf("  %-16s %5d  (%.1f%%)\n", l, c, 100c / length(rows))
    end
    dir = results_dir(cfg, "sim_sample")
    _save_sim_samples(joinpath(dir, "sim_samples.csv"), names, X, rows)
    open(joinpath(dir, "counts.txt"), "w") do io
        return foreach(out -> _print_outcomes(out, rows, first.(counts)), (stdout, io))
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
        vals = Dict(nm => X[i, j] for (j, nm) in enumerate(names))
        _save_example(cfg, exdir, l, rows[i], vals, res, fs)
    end
    println("Saved results in ", dir)
    return names, X, rows
end

# `n` random sets, all simulated
function _simulate_random_sets(
    cfg::AbstractDict, m, p::Parameters, ranges, fs, sc::AbstractDict, n, opts
)
    @printf(
        "Simulating %d random parameter sets over %s (t_end = %g, classifying the last %g) on %d thread(s) …\n",
        n,
        join(sort(collect(keys(ranges))), ", "),
        Float64(sc["t_end"]),
        opts.window,
        Threads.nthreads()
    )
    decimals = _decimals(sc, _section(cfg, "sample"))
    return sample_dynamics(
        m, p, ranges, fs, sc; n, method=get(sc, "method", "lhs"), decimals, opts...
    )
end

# Many random sets labelled by the dispersion relation, which is fast; then up to `n` of
# those with a label in the setting `keep` are simulated
function _simulate_kept_sets(
    cfg::AbstractDict, m, p::Parameters, ranges, fs, sc::AbstractDict, n, opts
)
    keep = sc["keep"]
    n_screen = Int(get(sc, "n_screen", 10n))
    @printf(
        "Screening %d parameter sets with the dispersion relation, keeping %s …\n",
        n_screen,
        join(keep, ", ")
    )
    names, X, screened = sample_regimes(
        level_from_config(cfg, "space"),
        p,
        ranges;
        n=n_screen,
        method=get(sc, "method", "lhs"),
        seed=opts.seed,
        decimals=_decimals(sc, _section(cfg, "sample")),
        show=keep,
    )
    groups = group_by_regime(names, X, screened; keep)
    save_regime_sets(
        joinpath(results_dir(cfg, "sim_sample"), "sets_by_regime.toml"), groups
    )
    for l in sort(collect(keys(groups)))
        @printf("  %-36s %5d\n", l, length(groups[l]))
    end
    chosen = sort(findall(r -> keeps_label(r.label, keep), screened))[1:min(end, n)]
    isempty(chosen) && error(
        "No screened set has a label in keep = $keep; labels found: $(join(sort(unique(String[r.label for r in screened])), ", "))",
    )
    @printf(
        "Simulating %d of them (t_end = %g, classifying the last %g) on %d thread(s) …\n",
        length(chosen),
        Float64(sc["t_end"]),
        opts.window,
        Threads.nthreads()
    )
    return simulate_sets(m, p, names, X[chosen, :], fs, sc; opts...)
end

# sim_samples.csv: one row for each simulated set
function _save_sim_samples(path::AbstractString, names, X, rows)
    columns = "label,detail,linear_label,k_dom,omega,pattern_amp,bulk_amp,mean,growth,k_c,omega_c,L,N"
    measured(r) = [r.k_dom, r.omega, r.pattern_amp, r.bulk_amp, r.mean]
    predicted(r) = [r.growth, r.k_c, r.omega_c]
    return write_csv(
        path,
        [names; columns],
        (
            [
                sig.(x, 8)
                r.label
                quoted(r.detail)
                r.linear
                sig.([measured(r); predicted(r); r.L], 6)
                r.N
            ] for (x, r) in zip(eachrow(X), rows)
        ),
    )
end

# A table of the simulated `labels` (rows) against the labels of the dispersion relation
function _print_outcomes(io::IO, rows, labels)
    println(
        io,
        "\nSimulated outcome (rows) against linear prediction of the starting state (columns):",
    )
    predicted = sort(unique(r.linear for r in rows if !isempty(r.linear)))
    @printf(io, "%-16s", "")
    foreach(l -> @printf(io, " %14s", l), predicted)
    println(io)
    for label in labels
        @printf(io, "%-16s", label)
        for l in predicted
            @printf(io, " %14d", count(r -> r.label == label && r.linear == l, rows))
        end
        println(io)
    end
    return nothing
end

# One simulated set as an example of its label: parameter file, space-time plot, dispersion
function _save_example(cfg::AbstractDict, dir, label, row, values, res, fs)
    mkpath(dir)
    write_param_file(cfg, joinpath(dir, "params.toml"); values)
    title =
        "$label ($(row.detail)); " *
        join((@sprintf("%s=%.4g", nm, v) for (nm, v) in sort(collect(values))), ", ")
    save_plot(:spacetime, (; res, title), joinpath(dir, "spacetime.png"))
    save_plot(
        :dispersion_run,
        (;
            ks=fs.ks,
            λ=row.λ,
            L=res.g.L,
            N=res.g.N,
            title,
            color=get(DYNAMICS_COLORS, label, :black),
        ),
        joinpath(dir, "dispersion.png"),
    )
    return nothing
end
