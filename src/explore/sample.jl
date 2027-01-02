# sample.jl
# Latin-hypercube samples of parameter space, labelled by regime (make explore MODE=sample).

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

function _decimals(sc::AbstractDict, fallback=Dict())
    return Int(get(sc, "decimals", get(fallback, "decimals", 3)))
end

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
    p::Parameters,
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

Write / read the parameter sets of [`group_by_regime`](@ref) as a YAML file
with a list of sets for every label (`turing:`, `turing_hopf:`, …).
"""
function save_regime_sets(path::AbstractString, groups)
    header = sprint() do io
        println(
            io,
            "# Parameter sets by regime label (simulate one: simulate_space.set = \"label:n\", n from 1 in file order)",
        )
        for l in sort(collect(keys(groups)))
            remark = if occursin("short_wave", l)
                "   short waves grow too: likely grid-dependent"
            elseif l == "static"
                "   turing sets that stood still when simulated in 2D"
            elseif l == "local"
                "   not wavelength-selected: grid-dependent"
            else
                ""
            end
            @printf(io, "#   %-36s %6d%s\n", l, length(groups[l]), remark)
        end
    end
    return write_data(path, groups; header)
end

"""
    saved_file(folder, name)

The path of `name.yaml` in a folder of results; of `name.toml` if an earlier Forca wrote the
results and only that is there.
"""
function saved_file(folder::AbstractString, name::AbstractString)
    file, old = joinpath(folder, name * ".yaml"), joinpath(folder, name * ".toml")
    return !isfile(file) && isfile(old) ? old : file
end

"The groups of a `sets_by_regime.yaml`: label => list of parameter sets."
function load_regime_sets(path::AbstractString)
    return Dict(
        String(k) => [Dict(String(a) => Float64(b) for (a, b) in d) for d in v] for
        (k, v) in read_data(path)
    )
end

"""
    run_sample(cfg)

`make explore MODE=sample`: sample parameter space with `sample` (`n`,
`method` = "lhs" or "random", `seed`, `decimals` (values are rounded to
this many decimal places, default 3; -1 = no rounding), `level` = "space" or "point", `keep`
= labels to keep, default all) and `sample.ranges` (`name = [lo, hi]` per
sampled parameter). Saves samples.csv, regime_counts.txt and
sets_by_regime.yaml (the parameter sets grouped by label, see
[`group_by_regime`](@ref)) in results/<name>/sample/. With `static = true`
(2D only) the `turing` sets are then simulated and those that end up
standing still are saved as `static` ([`find_static_sets`](@ref)).
"""
function run_sample(cfg::AbstractDict)
    m, p = cfg["_model"], model_params(cfg)
    sc = _section(cfg, "sample")
    level = CLI.new_level(get(sc, "level", isempty(m.inputs) ? "point" : "space"))
    L = level_from_config(cfg, level)
    static = Bool(get(sc, "static", false))
    if static
        require_sheet(cfg)
        level == "space" && keeps_label("turing", get(sc, "keep", String[])) || error(
            "sample.static needs sample.level = \"field\" and \"turing\" in sample.keep"
        )
    end
    ranges = Dict(String(k) => Tuple(Float64.(v)) for (k, v) in sc["ranges"])
    for nm in keys(ranges)
        is_parameter(m, nm) ||
            error("sample.ranges '$nm' is not a parameter of model \"$(m.name)\"")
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
    write_csv(
        joinpath(dir, "samples.csv"),
        [names; "label,n_states,n_stable,growth,omega,k"],
        (
            [sig.(x, 8); r.label; r.n_states; r.n_stable; sig.([r.growth, r.ω, r.k], 6)] for
            (x, r) in zip(eachrow(X), res)
        ),
    )
    open(joinpath(dir, "regime_counts.txt"), "w") do io
        for (l, c) in counts
            @printf(io, "%-24s %5d  (%.1f%%)\n", l, c, 100c / n)
        end
    end
    keep = get(sc, "keep", String[])
    sets_file = save_regime_sets(
        joinpath(dir, "sets_by_regime.yaml"), group_by_regime(names, X, res; keep)
    )
    save_plot(:regimes, (; names, X, labels, counts), joinpath(dir, "regimes.png"))
    static && find_static_sets(cfg, sets_file)
    println("Saved results in ", dir)
    return names, X, res
end

"""
    run_regroup(cfg)

`make explore MODE=regroup`: rebuild sets_by_regime.yaml from the newest
samples.csv of this settings file (or `sample.file`) with the current
`sample.keep`, without screening again. Writes it next to samples.csv.
"""
function run_regroup(cfg::AbstractDict)
    sc = _section(cfg, "sample")
    file = String(get(sc, "file", ""))
    if isempty(file)
        base = CLI.short_name(cfg["_source"])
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
            "No samples.csv for this settings file under $root: run make explore MODE=sample first, or give sample.file=path",
        )
        file = first(sort(found; by=mtime, rev=true))
    end
    lines = readlines(file)
    header = split(lines[1], ',')
    li = findfirst(==("label"), header)
    isnothing(li) && error("$file has no column 'label'")
    names = String.(header[1:(li - 1)])
    rows = [split(l, ',') for l in lines[2:end] if !isempty(l)]
    X = [parse(Float64, r[j]) for r in rows, j in 1:(li - 1)]
    res = [(; label=String(r[li])) for r in rows]
    keep = String.(get(sc, "keep", String[]))
    groups = group_by_regime(names, X, res; keep)
    out = joinpath(dirname(file), "sets_by_regime.yaml")
    # sets that a simulation has shown to be static are not in samples.csv
    before = saved_file(dirname(file), "sets_by_regime")
    known = isfile(before) ? load_regime_sets(before) : groups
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
