# scans.jl
# Exploring parameter space without continuation:
#   - field analysis: every instability of the homogeneous state along param1
#     and onset curves in the (param1, param2) plane  (make field)
#   - sensitivity: how far each bifurcation moves per 1 % change of each
#     parameter                                       (make explore MODE=sensitivity)
#   - sampling: Latin-hypercube samples labelled by regime (make explore MODE=sample)
#   - sweep: 2-parameter continuation over a third parameter (make explore MODE=sweep)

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
function field_onset_map(L::Level, p, param1, range1, param2, range2; n1=150, n2=30)
    out = Tuple{Float64,Event}[]
    for v in range(range2[1], range2[2]; length=n2)
        for e in locate_events(L, set_param(p, param2, v), param1, range1; n=n1)
            push!(out, (v, e))
        end
    end
    return out
end

"""
    run_field(cfg)

`make field`: field instability analysis with `[field]`, `[continuation]`
(param1/range1, param2/range2) and `[field_scan]` (`n1`, `n2`; `n2 = 0`
skips the onset map). Prints every instability along param1 and saves
events.csv, dispersion.csv, onset_map.csv (and plots with Plots loaded) in
results/<name>/field/.
"""
function run_field(cfg)
    m, p = cfg["_model"], model_params(cfg)
    L = level_from_config(cfg, "field")
    e = _section(cfg, "continuation")
    sc = _section(cfg, "field_scan")
    n1, n2 = Int(get(sc, "n1", 150)), Int(get(sc, "n2", 30))
    s1, range1 = e["param1"], _range_of(e, "range1")
    dir = results_dir(cfg, "field")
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
        push!(curves, (event=ev, side, λ=dispersion(u, m, pv, L.field)))
    end
    open(joinpath(dir, "dispersion.csv"), "w") do io
        println(io, "event,type,$s1,k,re_lambda,im_lambda")
        for (i, c) in enumerate(curves), (k, λ) in zip(L.field.ks, c.λ)
            @printf(
                io,
                "%d,%s,%.10g,%.6g,%.8g,%.8g\n",
                i,
                c.event.type,
                c.event.param + c.side * δ,
                k,
                real(λ),
                imag(λ)
            )
        end
    end
    save_plot(
        :dispersion, (; ks=L.field.ks, curves, param=s1), joinpath(dir, "dispersion.png")
    )

    om = Tuple{Float64,Event}[]
    if n2 > 0 && haskey(e, "param2")
        s2, range2 = e["param2"], _range_of(e, "range2")
        println("\nOnset map: $n2 values of $s2 × $n1 of $s1 …")
        om = field_onset_map(L, p, s1, range1, s2, range2; n1, n2)
        open(joinpath(dir, "onset_map.csv"), "w") do io
            println(io, "$s2,type,$s1,k_c,omega_c")
            for (v, ev) in om
                @printf(io, "%.10g,%s,%.10g,%.6g,%.6g\n", v, ev.type, ev.param, ev.k, ev.ω)
            end
        end
        save_plot(
            :onset_map,
            (; om, param1=s1, param2=s2, range1, range2),
            joinpath(dir, "onset_map.png"),
        )
    end
    println("Saved results in ", dir)
    return events, om
end

# --------------------------------------------------------------------------
# Sensitivity

"""
    sensitivity(level, p, param1, range1; parameters, rel_step = 0.01, n_grid = 300)

Locate every bifurcation along `param1` in `range1` with
[`locate_events`](@ref), then for every parameter θ in `parameters`
re-locate each event at θ(1 ± rel_step) and take a central difference.
Returns `(events, table)`; `table` rows are `(event, parameter, value,
dparam, shift_per_percent)`: d(event location)/dθ and how far the event
moves in `param1` units when θ increases by 1 % (θ = 0: by +0.01).
"""
function sensitivity(
    L::Level, p, param1, range1; parameters=nothing, rel_step=0.01, n_grid=300
)
    m = L.model
    names = if isnothing(parameters)
        [k for k in user_parameters(m) if k != Symbol(param1)]
    else
        [Symbol(x) for x in parameters if Symbol(x) != Symbol(param1)]
    end
    events = locate_events(L, p, param1, range1; n=n_grid)
    width = 5 * (range1[2] - range1[1]) / n_grid
    table = NamedTuple[]
    for (ie, e) in enumerate(events), θ in names
        θ0 = getproperty(p, θ)
        isfinite(θ0) || continue
        δ = iszero(θ0) ? rel_step : rel_step * abs(θ0)
        xp = relocate_event(L, set_param(p, θ, θ0 + δ), param1, e, width)
        xm = relocate_event(L, set_param(p, θ, θ0 - δ), param1, e, width)
        d = (xp - xm) / (2δ)
        unit = iszero(θ0) ? 0.01 : 0.01 * abs(θ0)
        push!(
            table, (event=ie, parameter=θ, value=θ0, dparam=d, shift_per_percent=d * unit)
        )
    end
    sort!(
        table;
        by=r -> (r.event, -abs(isnan(r.shift_per_percent) ? Inf : r.shift_per_percent)),
    )
    return events, table
end

"""
    run_sensitivity(cfg)

`make explore MODE=sensitivity`: sensitivity scan with `[continuation]`
(param1, range1) and `[sensitivity]` (`parameters = "all"` or a list,
`rel_step`, `n_grid`, `level = "mass"` or `"field"`). Saves
sensitivity.csv in results/<name>/sensitivity/.
"""
function run_sensitivity(cfg)
    p = model_params(cfg)
    e = _section(cfg, "continuation")
    sc = _section(cfg, "sensitivity")
    pars = get(sc, "parameters", "all")
    L = level_from_config(cfg, String(get(sc, "level", "mass")))
    s1, range1 = e["param1"], _range_of(e, "range1")
    events, table = sensitivity(
        L,
        p,
        s1,
        range1;
        parameters=pars == "all" ? nothing : pars,
        rel_step=Float64(get(sc, "rel_step", 0.01)),
        n_grid=Int(get(sc, "n_grid", 300)),
    )
    dir = results_dir(cfg, "sensitivity")
    isempty(events) && println("No bifurcations of steady states found for $s1 in $range1.")
    for (ie, ev) in enumerate(events)
        @printf(
            "\nEvent %d: %s at %s = %.6g  (ω ≈ %.4g, k ≈ %.4g)\n",
            ie,
            ev.type,
            s1,
            ev.param,
            ev.ω,
            ev.k
        )
        println("  parameter      shift in $s1 per +1%")
        for r in filter(r -> r.event == ie, table)[1:min(end, 10)]
            @printf("  %-12s  %+.4g\n", r.parameter, r.shift_per_percent)
        end
    end
    open(joinpath(dir, "sensitivity.csv"), "w") do io
        println(
            io,
            "event,type,location,omega,k,parameter,value,dlocation_dparam,shift_per_percent",
        )
        for r in table
            ev = events[r.event]
            @printf(
                io,
                "%d,%s,%.10g,%.6g,%.6g,%s,%.10g,%.6g,%.6g\n",
                r.event,
                ev.type,
                ev.param,
                ev.ω,
                ev.k,
                r.parameter,
                r.value,
                r.dparam,
                r.shift_per_percent
            )
        end
    end
    save_plot(:sensitivity, (; events, table, param=s1), joinpath(dir, "sensitivity.png"))
    println("\nSaved results in ", dir)
    return events, table
end

# --------------------------------------------------------------------------
# Sampling

"""
    draw_sets(ranges; n, method = "lhs", seed = 1, decimals = 3)

Draw `n` parameter sets (Latin hypercube or uniform random) from `ranges`
(Dict name => (lo, hi)), each value rounded to `decimals` decimal places
(and kept inside its range; `decimals < 0` = no rounding). Exact
duplicates are dropped, so `X` can have fewer than `n` rows. Returns
`(names, X)` with `names` sorted and `X` the n×d matrix of values. Rounding
happens before anything is classified, so a label belongs to exactly the
values saved.
"""
function draw_sets(ranges; n, method="lhs", seed=1, decimals=3)
    names = sort(collect(String.(keys(ranges))))
    d = length(names)
    rng = Random.MersenneTwister(seed)
    U = method == "lhs" ? latin_hypercube(n, d; rng) : rand(rng, n, d)
    X = similar(U)
    for (j, nm) in enumerate(names)
        lo, hi = ranges[nm]
        X[:, j] .= lo .+ U[:, j] .* (hi - lo)
        if decimals >= 0
            X[:, j] .= clamp.(round.(X[:, j]; digits=decimals), min(lo, hi), max(lo, hi))
        end
    end
    # rounding can make two sets equal: keep the first of each
    keep = unique(i -> X[i, :], 1:size(X, 1))
    if length(keep) < size(X, 1)
        @info "Dropped $(size(X, 1) - length(keep)) duplicate set(s) after rounding to $decimals decimal places"
        X = X[keep, :]
    end
    return names, X
end

_decimals(sc, fallback=Dict()) = Int(get(sc, "decimals", get(fallback, "decimals", 3)))

# Progress of a long threaded loop: done/total, elapsed, time left and a
# running count of labels, printed at most every `every` seconds (and at the end).
mutable struct Progress
    n::Int
    what::String
    done::Int
    counts::Dict{String,Int}
    t0::Float64
    last::Float64
    every::Float64
    lock::ReentrantLock
end
function Progress(n, what; every=10.0)
    return Progress(n, what, 0, Dict{String,Int}(), time(), time(), every, ReentrantLock())
end

function _hms(seconds)
    s = round(Int, seconds)
    s < 60 && return "$s s"
    s < 3600 && return "$(s ÷ 60) min $(s % 60) s"
    return "$(s ÷ 3600) h $(s % 3600 ÷ 60) min"
end

"""
    tick!(pr::Progress, label = nothing; show = nothing)

Count one finished item (with its `label`) and print progress when due:
done/total, percentage, elapsed, estimated time left and the label counts
(for each entry of `show`, the sets whose label contains it, if given;
else the 6 commonest labels).
"""
function tick!(pr::Progress, label=nothing; show=nothing)
    lock(pr.lock) do
        pr.done += 1
        if !isnothing(label)
            pr.counts[label] = get(pr.counts, label, 0) + 1
        end
        now = time()
        (now - pr.last >= pr.every || pr.done == pr.n) || return nothing
        pr.last = now
        el = now - pr.t0
        left = el / pr.done * (pr.n - pr.done)
        labs = if isnothing(show)
            first(sort(collect(pr.counts); by=x -> -x[2]), 6)
        else
            kept(l) = (c for (lab, c) in pr.counts if keeps_label(lab, [l]))
            [(l, sum(kept(l); init=0)) for l in show]
        end
        cnt = isempty(labs) ? "" : "  |  " * join(("$l $c" for (l, c) in labs), ", ")
        @printf(
            "  %d/%d %s (%.1f%%), %s elapsed, ~%s left%s\n",
            pr.done,
            pr.n,
            pr.what,
            100pr.done / pr.n,
            _hms(el),
            _hms(left),
            cnt
        )
        return flush(stdout)
    end
end

"""
    sample_regimes(level, p, ranges; n = 500, method = "lhs", seed = 1, decimals = 3)

Draw `n` parameter sets with [`draw_sets`](@ref) from `ranges`
(Dict name => (lo, hi)), classify each with [`regime`](@ref) (printing
progress every 10 s when `progress`: sets done, time left and the count of
each label, or only of the labels in `show`) and return
`(names, X, results)` with `X` the n×d matrix of values. Runs on all
threads Julia was started with. A set whose calculation fails is labelled `error`, and a
warning at the end says how many did and why.
"""
function sample_regimes(
    L::Level,
    p,
    ranges;
    n=500,
    method="lhs",
    seed=1,
    decimals=3,
    show=nothing,
    progress=n >= 200,
)
    names, X = draw_sets(ranges; n, method, seed, decimals)
    n = size(X, 1)
    results = Vector{Any}(undef, n)
    errors = fill("", n)
    pr = Progress(n, "sets")
    Threads.@threads for i in 1:n
        pi_ = p
        for (j, nm) in enumerate(names)
            pi_ = set_param(pi_, nm, X[i, j])
        end
        results[i] = try
            regime(L, pi_)
        catch err
            err isa InterruptException && rethrow()
            errors[i] = _short_error(err)
            (n_states=-1, n_stable=-1, label="error", growth=NaN, ω=NaN, k=NaN)
        end
        progress && tick!(pr, results[i].label; show)
    end
    _warn_errors(errors, "sets")
    return names, X, results
end

# The first characters of an error's message (whole characters: a byte range can cut a Greek
# letter in two, which is an error of its own)
_short_error(err; n=120) = first(sprint(showerror, err), n)

# One warning for all that failed ("" = did not), with the most common message
function _warn_errors(errors, what)
    failed = filter(!isempty, errors)
    isempty(failed) && return nothing
    common = argmax(e -> count(==(e), failed), unique(failed))
    @warn "$(length(failed)) of $(length(errors)) $what failed and are labelled \"error\". " *
        "$(count(==(common), failed)) of them with: $common"
    return nothing
end

"""
    keeps_label(label, keep)

Whether a region label is kept by `keep` (a list of mode types or labels):
always when `keep` is empty, else when the label is in `keep` or any of its
`+`-separated parts is, so `keep = ["turing"]` also keeps "hopf+turing" and
"short_wave+turing".
"""
function keeps_label(label, keep)
    return isnothing(keep) ||
           isempty(keep) ||
           label in keep ||
           any(part -> part in keep, split(label, '+'))
end

"""
    group_by_regime(names, X, results; keep = nothing)

Parameter sets from [`sample_regimes`](@ref) grouped by regime label: a
Dict `label => [Dict(name => value, …), …]`. With `keep` (a list of
labels, e.g. `["turing", "turing_hopf"]`) only labels matching it are kept
([`keeps_label`](@ref)): `"hopf+turing_hopf"` is kept by `"turing_hopf"`.
"""
function group_by_regime(names, X, results; keep=nothing)
    groups = Dict{String,Vector{Dict{String,Float64}}}()
    for (i, r) in enumerate(results)
        keeps_label(r.label, keep) || continue
        push!(
            get!(groups, r.label, Dict{String,Float64}[]),
            Dict(String(nm) => X[i, j] for (j, nm) in enumerate(names)),
        )
    end
    return groups
end

"""
    save_regime_sets(path, groups)
    load_regime_sets(path)

Write / read the parameter sets of [`group_by_regime`](@ref) as a TOML file
with one array of tables per label (`[[turing]]`, `[[turing_hopf]]`, …).
"""
function save_regime_sets(path, groups)
    mkpath(dirname(path))
    open(path, "w") do io
        println(
            io,
            "# Parameter sets by regime label (simulate one: simulate_field.set = \"label:n\", n from 1 in file order)",
        )
        for l in sort(collect(keys(groups)))
            @printf(
                io,
                "#   %-36s %6d%s\n",
                l,
                length(groups[l]),
                if occursin("short_wave", l)
                    "   short waves grow too: likely grid-dependent"
                elseif l == "static"
                    "   turing sets that stood still when simulated on a sheet"
                elseif l == "local"
                    "   not wavelength-selected: grid-dependent"
                else
                    ""
                end
            )
        end
        return TOML.print(io, groups; sorted=true)
    end
    return path
end

"The groups of a `sets_by_regime.toml`: label => list of parameter sets."
function load_regime_sets(path)
    return Dict(
        String(k) => [Dict(String(a) => Float64(b) for (a, b) in d) for d in v] for
        (k, v) in TOML.parsefile(path)
    )
end

"""
    run_sample(cfg)

`make explore MODE=sample`: sample parameter space with `[sample]` (`n`,
`method` = "lhs" or "random", `seed`, `decimals` (values are rounded to
this many decimal places, default 3; -1 = no rounding), `level` = "field" or "mass", `keep`
= labels to keep, default all) and `[sample.ranges]` (`name = [lo, hi]` per
sampled parameter). Saves samples.csv, regime_counts.txt and
sets_by_regime.toml (the parameter sets grouped by label, see
[`group_by_regime`](@ref)) in results/<name>/sample/. With `static = true`
(sheets only) the `turing` sets are then simulated and those that end up
standing still are saved as `static` ([`find_static_sets`](@ref)).
"""
function run_sample(cfg)
    m, p = cfg["_model"], model_params(cfg)
    sc = _section(cfg, "sample")
    level = String(get(sc, "level", isempty(m.inputs) ? "mass" : "field"))
    L = level_from_config(cfg, level)
    static = Bool(get(sc, "static", false))
    if static
        require_sheet(cfg)
        level == "field" && keeps_label("turing", get(sc, "keep", String[])) || error(
            "sample.static needs sample.level = \"field\" and \"turing\" in sample.keep"
        )
    end
    ranges = Dict(String(k) => Tuple(Float64.(v)) for (k, v) in sc["ranges"])
    for nm in keys(ranges)
        is_parameter(m, nm) ||
            error("[sample.ranges] '$nm' is not a parameter of model \"$(m.name)\"")
    end
    n = Int(get(sc, "n", 500))
    println(
        "Sampling $n parameter sets over $(join(sort(collect(keys(ranges))), ", ")) at $level level …",
    )
    keep = String.(get(sc, "keep", String[]))
    names, X, res = sample_regimes(
        L,
        p,
        ranges;
        n,
        method=get(sc, "method", "lhs"),
        seed=Int(get(sc, "seed", 1)),
        decimals=_decimals(sc),
        show=isempty(keep) ? nothing : keep,
    )
    n = size(X, 1)
    labels = [r.label for r in res]
    counts = sort([(l, count(==(l), labels)) for l in unique(labels)]; by=x -> -x[2])
    println("\nRegimes found:")
    for (l, c) in counts
        @printf("  %-24s %5d  (%.1f%%)\n", l, c, 100c / n)
    end
    dir = results_dir(cfg, "sample")
    open(joinpath(dir, "samples.csv"), "w") do io
        println(io, join(names, ","), ",label,n_states,n_stable,growth,omega,k")
        for i in 1:n
            r = res[i]
            println(
                io,
                join((@sprintf("%.8g", x) for x in X[i, :]), ","),
                ",",
                r.label,
                ",",
                r.n_states,
                ",",
                r.n_stable,
                ",",
                @sprintf("%.6g,%.6g,%.6g", r.growth, r.ω, r.k),
            )
        end
    end
    open(joinpath(dir, "regime_counts.txt"), "w") do io
        for (l, c) in counts
            @printf(io, "%-24s %5d  (%.1f%%)\n", l, c, 100c / n)
        end
    end
    keep = get(sc, "keep", String[])
    sets_file = save_regime_sets(
        joinpath(dir, "sets_by_regime.toml"), group_by_regime(names, X, res; keep)
    )
    save_plot(:regimes, (; names, X, labels, counts), joinpath(dir, "regimes.png"))
    static && find_static_sets(cfg, sets_file)
    println("Saved results in ", dir)
    return names, X, res
end

# --------------------------------------------------------------------------
# Sweep

"""
    sweep_values(sw)

Values of the swept parameter from `[sweep]`: `values = [...]`, or
`range = [lo, hi]` with `n` points.
"""
function sweep_values(sw)
    return if haskey(sw, "values")
        Float64.(sw["values"])
    else
        collect(
            range(
                Float64(sw["range"][1]),
                Float64(sw["range"][2]);
                length=Int(get(sw, "n", 5)),
            ),
        )
    end
end

"""
    run_sweep(cfg)

`make explore MODE=sweep`: for each value of `[sweep] param3`, run the
continuation explorer with `[continuation]` (periodic orbits off unless
`sweep.periodic_orbits = true`). Saves curves.csv (every fold / Hopf curve
point with its param3 value) and codim2_points.csv (where each codim-2
point sits as param3 changes; one appearing or vanishing between two values
hints at a codim-3 point) in results/<name>/sweep/.
"""
function run_sweep(cfg)
    m, p0 = cfg["_model"], model_params(cfg)
    sw = cfg["sweep"]
    name3 = sw["param3"]
    vals = sweep_values(sw)
    e = cfg["continuation"]
    s1, s2 = e["param1"], e["param2"]
    settings = continuation_settings(cfg)
    settings = setproperties(
        settings; periodic_orbits=Bool(get(sw, "periodic_orbits", false))
    )
    runs = Any[]
    for (i, v) in enumerate(vals)
        @printf("[%d/%d] %s = %.6g\n", i, length(vals), name3, v)
        res = explore(
            m,
            set_param(p0, name3, v);
            param1=s1,
            range1=_range_of(e, "range1"),
            param2=s2,
            range2=_range_of(e, "range2"),
            settings,
            steady=steady_state_settings(cfg),
        )
        push!(runs, (value=v, res=res))
        @printf(
            "        %d fold curve(s), %d Hopf curve(s), codim-2 points: %s\n",
            length(res.folds),
            length(res.hopfs),
            if isempty(res.codim2_points)
                "none"
            else
                join(string.(getfield.(res.codim2_points, :type)), ", ")
            end
        )
    end
    dir = results_dir(cfg, "sweep")
    sym1 = Symbol(s1)
    open(joinpath(dir, "curves.csv"), "w") do io
        println(io, "$name3,kind,curve,$s1,$s2")
        for r in runs,
            (kind, curves) in ((:fold, r.res.folds), (:hopf, r.res.hopfs)),
            (ic, c) in enumerate(curves)

            x, y = getproperty(c, sym1), c.param
            for j in eachindex(x)
                @printf(io, "%.8g,%s,%d,%.8g,%.8g\n", r.value, kind, ic, x[j], y[j])
            end
        end
    end
    open(joinpath(dir, "codim2_points.csv"), "w") do io
        println(io, "$name3,type,on,$s1,$s2")
        for r in runs, q in r.res.codim2_points
            @printf(io, "%.8g,%s,%s,%.8g,%.8g\n", r.value, q.type, q.on, q.p1, q.p2)
        end
    end
    save_plot(
        :sweep,
        (;
            runs,
            name3,
            param1=s1,
            param2=s2,
            range1=_range_of(e, "range1"),
            range2=_range_of(e, "range2"),
        ),
        joinpath(dir, "curves.png"),
    )
    println("Saved results in ", dir)
    return runs
end

"""
    run_regroup(cfg)

`make explore MODE=regroup`: rebuild sets_by_regime.toml from the newest
samples.csv of this parameter file (or `sample.file`) with the current
`[sample] keep`, without screening again. Writes it next to samples.csv.
"""
function run_regroup(cfg)
    sc = _section(cfg, "sample")
    file = String(get(sc, "file", ""))
    if isempty(file)
        base = splitext(basename(cfg["_source"]))[1]
        root = cfg["_results_root"]
        found = if isdir(root)
            [
                joinpath(root, d, "sample", "samples.csv") for
                d in readdir(root) if (d == base || startswith(d, base * "__")) &&
                    isfile(joinpath(root, d, "sample", "samples.csv"))
            ]
        else
            String[]
        end
        isempty(found) && error(
            "No samples.csv for this parameter file under $root: run make explore MODE=sample first, or give sample.file=path",
        )
        file = first(sort(found; by=mtime, rev=true))
    end
    lines = readlines(file)
    header = split(lines[1], ',')
    li = findfirst(==("label"), header)
    names = String.(header[1:(li - 1)])
    rows = [split(l, ',') for l in lines[2:end] if !isempty(l)]
    X = [parse(Float64, r[j]) for r in rows, j in 1:(li - 1)]
    res = [(; label=String(r[li])) for r in rows]
    keep = String.(get(sc, "keep", String[]))
    groups = group_by_regime(names, X, res; keep)
    out = joinpath(dirname(file), "sets_by_regime.toml")
    # sets that a simulation has shown to be static are not in samples.csv
    known = isfile(out) ? load_regime_sets(out) : groups
    if haskey(known, "static")
        groups["static"] = known["static"]
    end
    save_regime_sets(out, groups)
    println(
        "Regrouped $(length(rows)) sets from $file",
        isempty(keep) ? "" : " keeping $(join(keep, ", "))",
        ":",
    )
    for l in sort(collect(keys(groups)))
        @printf("  %-36s %6d\n", l, length(groups[l]))
    end
    println("Saved ", out)
    return groups
end
