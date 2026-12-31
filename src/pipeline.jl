# pipeline.jl
# The staged exploration: each stage runs on its own and saves what the next
# one reads; `make pipeline` chains them.
#
#   select   sample parameter space ([sample]) and save the interesting sets
#            (nearest onset first) as complete parameter files
#   events   for one parameter file: steady states + every bifurcation along
#            param1 near it, saved as events.csv (optionally the full
#            continuation too)
#   simpast  for one parameter file: step just past each bifurcation, kick the
#            state that lost stability along the critical mode, and simulate
#            with the matching mode (field on a ring at the field level,
#            point model at the mass level)

function _pipeline_level(cfg)
    pc = _section(cfg, "pipeline")
    m = cfg["_model"]
    return String(get(pc, "level", isempty(m.inputs) ? "mass" : "field"))
end

"""
    pipeline_sets(cfg)

Parameter sets selected from a `[sample]` run: for each label in
`pipeline.labels`, the `pipeline.per_label` samples with the smallest
positive growth rate (the ones nearest an onset). Returns NamedTuples
`(name, label, values)`.
"""
function pipeline_sets(cfg)
    pc = _section(cfg, "pipeline")
    p = model_params(cfg)
    L = level_from_config(cfg, _pipeline_level(cfg))
    sc = cfg["sample"]
    ranges = Dict(String(k) => Tuple(Float64.(v)) for (k, v) in sc["ranges"])
    n = Int(get(sc, "n", 500))
    println(
        "Stage select: sampling $n parameter sets over $(join(sort(collect(keys(ranges))), ", ")) …",
    )
    names, X, res = sample_regimes(
        L,
        p,
        ranges;
        n,
        method=get(sc, "method", "lhs"),
        seed=Int(get(sc, "seed", 1)),
        decimals=_decimals(sc),
    )
    wanted = String.(get(pc, "labels", ["turing", "turing_hopf", "hopf"]))
    per = Int(get(pc, "per_label", 2))
    sets = NamedTuple[]
    taken = Set{Int}()
    for lab in wanted
        idx = findall(
            i -> lab in split(res[i].label, '+') && res[i].growth > 0 && !(i in taken), 1:n
        )
        sort!(idx; by=i -> res[i].growth)
        println(
            "  $(length(idx)) samples labelled $lab",
            isempty(idx) ? "" : "; keeping the $(min(per, length(idx))) nearest onset",
        )
        for i in first(idx, per)
            push!(taken, i)
            push!(
                sets,
                (
                    name="$(lab)_sample$(i)",
                    label=lab,
                    values=Dict(nm => X[i, j] for (j, nm) in enumerate(names)),
                ),
            )
        end
    end
    return sets
end

"""
    run_select(cfg)

Stage `select` (`make pipeline STAGE=select`): sample parameter space and
save each selected set as a parameter file `<name>_setNN_<label>.toml` plus
sets.csv in results/<name>/select/. Returns the file paths.
"""
function run_select(cfg)
    sets = pipeline_sets(cfg)
    dir = results_dir(cfg, "select")
    base = splitext(basename(cfg["_source"]))[1]
    paths = String[]
    open(joinpath(dir, "sets.csv"), "w") do io
        names = isempty(sets) ? String[] : sort(collect(keys(sets[1].values)))
        println(io, "file,", join(names, ","))
        for (i, s) in enumerate(sets)
            path = joinpath(dir, @sprintf("%s_set%02d_%s.toml", base, i, s.label))
            write_param_file(cfg, path; values=s.values)
            push!(paths, path)
            println(
                io,
                basename(path),
                ",",
                join((@sprintf("%.8g", s.values[nm]) for nm in names), ","),
            )
        end
    end
    println("\nSaved $(length(paths)) parameter file(s) in ", dir)
    return paths
end

"""
    run_events(cfg)

Stage `events` (`make pipeline STAGE=events`): list the steady states and
locate every bifurcation along `continuation.param1` within ±
`pipeline.window` × range width of its current value. Saves
steady_states.txt and events.csv in results/<name>/events/ (and runs the
continuation too if `pipeline.continuation = true`). Returns the events.
"""
function run_events(cfg)
    pc = _section(cfg, "pipeline")
    m, p = cfg["_model"], model_params(cfg)
    L = level_from_config(cfg, _pipeline_level(cfg))
    e = cfg["continuation"]
    s1, range1 = e["param1"], _range_of(e, "range1")
    window = Float64(get(pc, "window", 0.25)) * (range1[2] - range1[1])
    dir = results_dir(cfg, "events")
    states = level_states(L, p)
    probes = [level_probe(L, u, p) for u in states]
    describe_states(m, states, probes)
    open(
        io -> describe_states(m, states, probes; io),
        joinpath(dir, "steady_states.txt"),
        "w",
    )
    v0 = getproperty(p, Symbol(s1))
    r = (max(range1[1], v0 - window), min(range1[2], v0 + window))
    events = locate_events(L, p, s1, r; n=Int(get(pc, "n_events", 150)))
    println(
        "Bifurcations along $s1 in $(round.(r, sigdigits = 4)) ($s1 = $(round(v0, sigdigits = 5)) now):",
    )
    _print_events(events, s1)
    write_events(joinpath(dir, "events.csv"), s1, events, m)
    if Bool(get(pc, "continuation", false))
        println("Continuation …")
        try
            run_continuation(cfg)
        catch err
            @warn "Continuation failed" exception = err
        end
    end
    println("Saved results in ", dir)
    return events
end

# Steady state that has just lost stability with the event's mode type, a
# small step past the event. Returns (value, parameters, state) or nothing.
function _past_event(L::Level, p, name, ev, δ)
    isempty(ev.state) && return nothing
    for side in (1, -1)
        v = ev.param + side * δ
        pv = set_param(p, name, v)
        u, ok = newton(L.model, pv, ev.state)
        (ok && _is_admissible(L.model, u)) || continue
        pr = level_probe(L, u, pv)
        pr.growth > 0 && pr.type == ev.type && return (v, pv, u)
    end
    return nothing
end

function _simulate_at(cfg, L::Level, pv, u, dir; title="")
    m = L.model
    if isnothing(L.field)
        sc = _section(cfg, "simulate")
        λ, v = leading_point_mode(u, m, pv)
        u0 = u .+ Float64(get(sc, "amplitude", 1e-3)) .* real.(v)
        sol = simulate(
            m,
            pv,
            u0,
            (0.0, Float64(get(sc, "t_end", 500.0)));
            save_every=Float64(get(sc, "save_every", 0.05)),
        )
        r = variable_index(m, m.record[1])
        x = sol[r, :]
        w = findall(>=(sol.t[end] - Float64(get(sc, "t_plot", 100.0))), sol.t)
        amp = maximum(x[w]) - minimum(x[w])
        label = amp < 1e-4 * (1 + abs(sum(x[w]) / length(w))) ? "steady" : "oscillation"
        open(joinpath(dir, "timeseries.csv"), "w") do io
            println(io, "t,", join(variable_names(m), ","))
            for i in eachindex(sol.t)
                println(
                    io,
                    @sprintf("%.6g", sol.t[i]),
                    ",",
                    join((@sprintf("%.10g", sol[j, i]) for j in 1:n_variables(m)), ","),
                )
            end
        end
        save_plot(
            :timeseries,
            (; model=m, sol, t_plot=Float64(get(sc, "t_plot", 100.0))),
            joinpath(dir, "timeseries.png"),
        )
        return (; label, lambda_re=real(λ), growth_measured=NaN, k_dom=0.0)
    end
    res = simulate_field(m, pv, L.field, field_sim_settings(cfg); state=u)
    sm = save_field_run(res, dir; title)
    return (
        label=sm.label,
        lambda_re=sm.lambda_re,
        growth_measured=sm.growth_measured,
        k_dom=sm.k_dom,
    )
end

"""
    run_simpast(cfg; events = nothing)

Stage `simpast` (`make pipeline STAGE=simpast`). Reads events.csv (from
`pipeline.events_file`, else results/<name>/events/ for the same overrides,
else for the plain file). If the parameter set itself is unstable with a
mode in `pipeline.types` (and `pipeline.simulate_set = true`) it is
simulated first. Then, for each event whose type is in `pipeline.types`,
param1 is moved `pipeline.offset` × range width onto the unstable side and
the state that has just lost stability is kicked along the critical mode
and simulated. One folder per simulation plus summary.csv in
results/<name>/simpast/. Returns the summary rows.
"""
function run_simpast(cfg; events=nothing)
    pc = _section(cfg, "pipeline")
    m, p = cfg["_model"], model_params(cfg)
    L = level_from_config(cfg, _pipeline_level(cfg))
    e = cfg["continuation"]
    s1, range1 = e["param1"], _range_of(e, "range1")
    δ = Float64(get(pc, "offset", 0.03)) * (range1[2] - range1[1])
    types = Symbol.(get(pc, "types", ["hopf", "turing", "turing_hopf"]))
    maxsims = Int(get(pc, "max_sims", 20))
    if isnothing(events)
        base = splitext(basename(cfg["_source"]))[1]
        cands = [
            joinpath(dirname(results_dir(cfg, "events")), "events", "events.csv"),
            joinpath(cfg["_results_root"], base, "events", "events.csv"),
        ]
        explicit = String(get(pc, "events_file", ""))
        isempty(explicit) || pushfirst!(cands, explicit)
        i = findfirst(isfile, cands)
        isnothing(i) && error(
            "No events.csv found (looked for $(join(unique(cands), ", "))): run `make pipeline STAGE=events` with the same PARAMS first",
        )
        events = read_events(cands[i])
        println("Read $(length(events)) bifurcation(s) from ", cands[i])
    end
    dir = results_dir(cfg, "simpast")
    rows = NamedTuple[]
    if Bool(get(pc, "simulate_set", true))
        v0 = getproperty(p, Symbol(s1))
        for (ui, u) in enumerate(level_states(L, p))
            pr = level_probe(L, u, p)
            (pr.growth > 0 && pr.type in types) || continue
            edir = joinpath(dir, @sprintf("00_set_state%d_%s_%s=%.5g", ui, pr.type, s1, v0))
            mkpath(edir)
            println(
                "\n--- The parameter set itself: state $ui is unstable ($(TYPE_NAMES[pr.type]))",
            )
            sm = _try("simulation of the set itself") do
                return _simulate_at(cfg, L, p, u, edir; title="set itself: $(pr.type)")
            end
            isnothing(sm) || push!(
                rows,
                (
                    event=Symbol("set_", pr.type),
                    event_at=NaN,
                    sim_at=v0,
                    k_c=pr.k,
                    omega_c=pr.ω,
                    predicted_growth=sm.lambda_re,
                    measured_growth=sm.growth_measured,
                    end_state=sm.label,
                    k_dom=sm.k_dom,
                    folder=edir,
                ),
            )
        end
    end
    for (ei, ev) in enumerate(events)
        ev.type in types || continue
        if length(rows) >= maxsims
            println("Reached max_sims = $maxsims; skipping the rest")
            break
        end
        past = _past_event(L, p, s1, ev, δ)
        if isnothing(past)
            println(
                "Could not find the unstable side of the $(ev.type) at $s1 = $(round(ev.param, sigdigits = 5)); skipped",
            )
            continue
        end
        v, pv, u = past
        edir = joinpath(dir, @sprintf("%02d_%s_%s=%.5g", ei, ev.type, s1, v))
        mkpath(edir)
        println(
            "\n--- Just past the $(TYPE_NAMES[ev.type]) at $s1 = $(round(ev.param, sigdigits = 5)): simulating at $s1 = $(round(v, sigdigits = 5))",
        )
        sm = _try("simulation past $(ev.type)") do
            return _simulate_at(
                cfg, L, pv, u, edir; title="$(ev.type) at $s1 = $(round(v, sigdigits = 5))"
            )
        end
        isnothing(sm) && continue
        push!(
            rows,
            (
                event=ev.type,
                event_at=ev.param,
                sim_at=v,
                k_c=ev.k,
                omega_c=ev.ω,
                predicted_growth=sm.lambda_re,
                measured_growth=sm.growth_measured,
                end_state=sm.label,
                k_dom=sm.k_dom,
                folder=edir,
            ),
        )
    end
    _write_summary(joinpath(dir, "summary.csv"), s1, rows)
    println("Saved results in ", dir)
    return rows
end

function _write_summary(path, s1, rows)
    open(path, "w") do io
        println(
            io,
            "set,event,$(s1)_event,$(s1)_sim,k_c,omega_c,predicted_growth,measured_growth,end_state,k_dom,folder",
        )
        for r in rows
            @printf(
                io,
                "%s,%s,%.8g,%.8g,%.6g,%.6g,%.6g,%.6g,%s,%.6g,%s\n",
                get(r, :set, ""),
                r.event,
                r.event_at,
                r.sim_at,
                r.k_c,
                r.omega_c,
                r.predicted_growth,
                r.measured_growth,
                r.end_state,
                r.k_dom,
                r.folder
            )
        end
    end
end

"""
    run_pipeline(cfg)

`make pipeline`: [`run_select`](@ref) (if `pipeline.source = "sample"`),
then [`run_events`](@ref) and [`run_simpast`](@ref) for every selected
parameter file (or just this one with `source = "current"`). summary.csv
and summary.txt over all simulations go in results/<name>/pipeline/.
"""
function run_pipeline(cfg)
    pc = _section(cfg, "pipeline")
    source = String(get(pc, "source", "sample"))
    source in ("sample", "current") ||
        error("pipeline.source must be \"sample\" or \"current\", got \"$source\"")
    cfgs = if source == "sample"
        [load_config(pth; results_root=cfg["_results_root"]) for pth in run_select(cfg)]
    else
        [cfg]
    end
    s1 = cfg["continuation"]["param1"]
    allrows = NamedTuple[]
    for (i, c) in enumerate(cfgs)
        name = splitext(basename(c["_source"]))[1]
        println("\n=== Set $i of $(length(cfgs)): $name")
        evs = run_events(c)
        for r in run_simpast(c; events=evs)
            push!(allrows, merge((set=name,), r))
        end
    end
    dir = results_dir(cfg, "pipeline")
    _write_summary(joinpath(dir, "summary.csv"), s1, allrows)
    open(joinpath(dir, "summary.txt"), "w") do io
        for out in (io, stdout)
            println(out, "\nPipeline summary: $(length(allrows)) simulation(s)")
            for r in allrows
                @printf(
                    out,
                    "  %-28s %-12s at %s = %-10.5g → %-18s growth %9.3g (predicted %9.3g)\n",
                    r.set,
                    r.event,
                    s1,
                    r.sim_at,
                    r.end_state,
                    r.measured_growth,
                    r.predicted_growth
                )
            end
        end
    end
    println("Saved summary in ", dir)
    return allrows
end
