# static_sets.jl
# Which `turing` sets really end up static? (`make explore MODE=static`)
#
# The dispersion relation says that a static pattern starts to grow, not that
# it stays: it can start to move, burst, or die once it is large. This step
# simulates each `turing` set of a search on a sheet, from noise, until what
# it does is clear, and saves the ones that stand still as `static` sets.

"""
    StaticCheck

What a `turing` set did when it was simulated: `outcome` is

- `"static"`: a pattern that stands still
- `"moves"`: it oscillates, travels or bursts (`end_state` says which)
- `"uniform"`: it settled into a state without a pattern
- `"unfinished"`: not settled when the run reached its longest length, or not
  simulated because it grows too slowly to settle within that
- `"error"`: no such steady state any more, or the solver failed

with the end state of [`classify_dynamics`](@ref), its `detail`, wavenumber,
`stripes` and size, `change` (how much the pattern's shape changed over the
last window, 0 to 2), the predicted growth rate and the time simulated.
"""
Base.@kwdef struct StaticCheck
    outcome::String
    end_state::String = ""
    detail::String = ""
    k_dom::Float64 = NaN
    stripes::Float64 = NaN
    size::Float64 = NaN
    change::Float64 = NaN
    growth::Float64 = NaN
    t_end::Float64 = NaN
end

"""
    pattern_change(res::SheetRun; window = Inf)

`(shape, size)`: the largest relative difference between the final pattern
and the earlier ones of the last `window` time units, both scaled to the same
size, and how much the size of the pattern changed from the first to the last
third of the window, as a logarithm.
"""
function pattern_change(res::SheetRun; window=Inf)
    idx = findall(>=(res.sol.t[end] - window), res.sol.t)
    P = map(idx) do i
        x = Float64.(view(res.sol.u[i], :, 1))
        return x .- _mean(x)
    end
    sizes = norm.(P)
    all(>(0), sizes) || return (; shape=NaN, size=NaN)
    third = max(1, length(P) ÷ 3)
    shape = maximum(norm(P[i] ./ sizes[i] .- P[end] ./ sizes[end]) for i in eachindex(P))
    return (; shape, size=log(_mean(sizes[(end - third + 1):end]) / _mean(sizes[1:third])))
end

# What the last `window` of a run shows, taken on its own
function window_outcome(res::SheetRun, window)
    c = classify_dynamics(res; window)
    change = pattern_change(res; window)
    outcome = if c.label == "turing"
        # nearly the same size and shape all through the window
        abs(change.size) < 0.1 && change.shape < 0.5 ? "static" : "unfinished"
    elseif c.label == "steady"
        c.detail == "other homogeneous state" ? "uniform" : "unfinished"
    elseif c.label == "developing"
        "unfinished"
    else
        c.label == "diverged" ? "error" : "moves"
    end
    return outcome, c, change
end

"""
    static_run_lengths(growth, t_max)

`(; window, shortest, longest)` of the run that shows what a set with growth
rate `growth` does: judged every `window` = 8/growth (at least 200) time
units. A static pattern needs three windows, one to grow and two that agree.
"""
function static_run_lengths(growth, t_max)
    window = max(8 / growth, 200.0)
    return (; window, shortest=3window, longest=min(8window, max(t_max, 3window)))
end

"""
    check_static(m, p, fs, sc; state, t_max = 10000)

Simulate the field on a sheet from noise around the unstable steady state
`state`, until it is clear whether a static pattern forms, and return
`(check, run)`: a [`StaticCheck`](@ref) and the last frames as a
[`SheetRun`](@ref).

The run length follows the growth rate λ. The state is judged once per
window of 8/λ (at least 200 time units). Two windows in a row have to agree;
a moving state also has to last to 32/λ, as a pattern may move while it
forms. The longest run is 64/λ or `t_max`, whichever is shorter; a set that is
still changing then is `"unfinished"`, not static.

A sheet of 4 wavelengths with 12 points each is used unless `sc` sets
`n_wavelengths` or `domain_length`, and `n_x`. If the pattern turns out too
fine for that grid it is simulated again with twice the points.
"""
function check_static(
    m::Model, p::Parameters, fs::FieldSettings, sc::AbstractDict; state, t_max=10000.0
)
    growth = maximum(real, dispersion(state, m, p, fs))
    growth > 0 ||
        return StaticCheck(; outcome="error", detail="the steady state is stable", growth),
        nothing
    window, _, t_end = static_run_lengths(growth, t_max)
    if !(get(sc, "n_x", "auto") isa Number) && Float64(get(sc, "domain_length", 0.0)) == 0
        waves = get(sc, "n_wavelengths", 4)
        sc = merge(
            sc,
            Dict{String,Any}(
                "n_wavelengths" => waves, "n_x" => max(32, 12 * ceil(Int, waves))
            ),
        )
    end
    seen = String[]
    agree(n) = length(seen) >= n && all(==(seen[end]), seen[(end - n + 1):end])
    function clear(res)
        push!(seen, window_outcome(res, window)[1])
        seen[end] == "error" && return true
        return agree(2) && (
            seen[end] in ("static", "uniform") ||
            (seen[end] == "moves" && length(seen) >= 4)
        )
    end
    frames = 200
    # of the kept frames: a whole number of steps of at most 1
    spacing = window / frames
    settings = merge(
        sc, Dict{String,Any}("t_end" => t_end, "save_every" => spacing / ceil(spacing))
    )
    res = simulate_field(
        m,
        p,
        fs,
        settings;
        state,
        verbose=false,
        monitor=(; every=window, frames, stop=clear),
    )
    if unresolved_power(res; window) > 0.02 && res.g.n < 96
        return check_static(
            m, p, fs, merge(sc, Dict{String,Any}("n_x" => 2res.g.n)); state, t_max
        )
    end
    outcome, c, change = window_outcome(res, window)
    if !(outcome in ("error", "unfinished") || agree(2))
        outcome = "unfinished"
    end
    return StaticCheck(;
        outcome,
        end_state=c.label,
        detail=c.detail,
        k_dom=c.k_dom,
        stripes=c.stripes,
        size=c.pattern_amp,
        change=change.shape,
        growth,
        t_end=res.trace.t[end],
    ),
    res
end

"""
    find_static_sets(cfg, file)

Simulate the first `sample.n_static` `turing` sets of the
sets_by_regime.toml `file` that grow fast enough to settle within
`sample.static_t_max` with [`check_static`](@ref), on all threads. Writes
next to it static.csv (what each set did) and static/ (a figure of every
static one), and adds the static sets to `file` under the label `static`, so
that `simulate_field.set = "static:1"` simulates the first.
"""
function find_static_sets(cfg::AbstractDict, file)
    m, p, sample = cfg["_model"], model_params(cfg), _section(cfg, "sample")
    fs, steady = field_settings(cfg), steady_state_settings(cfg)
    sc = merge(
        field_sim_settings(cfg),
        Dict{String,Any}("perturb" => "random", "amplitude" => 0.01),
    )
    t_max = Float64(get(sample, "static_t_max", 10000.0))
    groups = load_regime_sets(file)
    sets = get(groups, "turing", Dict{String,Float64}[])
    if isempty(sets)
        println("No \"turing\" sets in $file: nothing to simulate.")
        return StaticCheck[]
    end
    wanted = Int(get(sample, "n_static", 20))
    checks, starts, todo = _choose_static_candidates(m, p, fs, sets, wanted, t_max; steady)
    n = length(checks)
    runs = Vector{Any}(nothing, n)
    @printf(
        "\nSimulating %d of %d turing sets on a sheet, from noise, until each settles (at most t = %g) on %d thread(s) …\n",
        length(todo),
        length(sets),
        t_max,
        Threads.nthreads()
    )
    progress = Progress(length(todo), "runs")
    Threads.@threads :dynamic for i in todo
        checks[i] = try
            check, res = check_static(m, starts[i].q, fs, sc; state=starts[i].state, t_max)
            if check.outcome == "static"
                runs[i] = res
            end
            check
        catch err
            StaticCheck(; outcome="error", detail=_short_error(err))
        end
        tick!(progress, checks[i].outcome)
    end

    static = findall(c -> c.outcome == "static", checks)
    dir = dirname(file)
    names = sort(collect(keys(sets[1])))
    write_csv(
        joinpath(dir, "static.csv"),
        [
            "turing,static,outcome,end_state,detail,k_dom,stripes,size,change,growth,t_end"
            names
        ],
        (
            [
                i
                something(findfirst(==(i), static), "")
                c.outcome
                c.end_state
                quoted(c.detail)
                sig.([c.k_dom, c.stripes, c.size, c.change, c.growth, c.t_end], 6)
                [sig(sets[i][name], 8) for name in names]
            ] for (i, c) in enumerate(checks)
        ),
    )
    delete!(groups, "static")
    if !isempty(static)
        groups["static"] = sets[static]
    end
    save_regime_sets(file, groups)

    _print_static_checks(checks)
    for (j, i) in enumerate(static)
        save_plot(
            :sheet,
            (; res=runs[i], title="static:$j (turing:$i)"),
            joinpath(mkpath(joinpath(dir, "static")), "static_$j.png"),
        )
    end
    if !isempty(static)
        println("Static sets are saved as static:1 to static:$(length(static)) in $file")
        # longer than here, because forca sim starts from smaller noise
        @printf(
            "Simulate the first:  forca sim static:1 --2d --gif --t-end %.0f\n",
            1.5 * checks[static[1]].t_end
        )
    end
    println("Saved ", joinpath(dir, "static.csv"))
    return checks
end

# Which of the `turing` sets are simulated: the first `wanted` that grow fast enough to settle
# by `t_max` (a slow set would use the whole run length and still not settle). Returns
# (checks, starts, todo): for every set looked at a StaticCheck and its parameters and
# state, and the numbers of those to simulate
function _choose_static_candidates(m, p::Parameters, fs, sets, wanted, t_max; steady)
    checks, starts, todo = StaticCheck[], [], Int[]
    for (i, set) in enumerate(sets)
        length(todo) == wanted && break
        q = foldl((q, (name, value)) -> set_param(q, name, value), collect(set); init=p)
        state = labelled_state(m, q, fs, "static"; steady)
        push!(starts, (; q, state))
        if isnothing(state)
            none = "no steady state with a Turing mode"
            push!(checks, StaticCheck(; outcome="error", detail=none))
            continue
        end
        growth = maximum(real, dispersion(state, m, q, fs))
        shortest = static_run_lengths(growth, t_max).shortest
        slow = shortest > t_max
        detail = if slow
            @sprintf("not simulated: grows so slowly that it needs t = %.2g", shortest)
        else
            ""
        end
        push!(checks, StaticCheck(; outcome="unfinished", growth, t_end=0.0, detail))
        slow || push!(todo, i)
    end
    return checks, starts, todo
end

# What each set did, and how many did the same
function _print_static_checks(checks)
    println("\n  turing  outcome      k       settled by  end state")
    for (i, c) in enumerate(checks)
        settled = c.outcome in ("static", "moves", "uniform")
        @printf(
            "  %6d  %-11s  %-6s  %-10s  %s\n",
            i,
            c.outcome,
            isnan(c.k_dom) || c.k_dom == 0 ? "-" : @sprintf("%.3g", c.k_dom),
            settled ? @sprintf("t = %.0f", c.t_end) : "-",
            join(filter(!isempty, [c.end_state, c.detail]), ": ")
        )
    end
    println()
    for outcome in ("static", "moves", "uniform", "unfinished", "error")
        k = count(c -> c.outcome == outcome, checks)
        k > 0 && @printf("  %-11s %4d\n", outcome, k)
    end
    any(c -> c.outcome == "unfinished", checks) && println(
        "Unfinished sets had not settled by the longest run, or grow too slowly for it: raise sample.static_t_max to follow them.",
    )
    return nothing
end

"""
    run_static(cfg)

`make explore MODE=static` with `field.dimension = 2`: [`find_static_sets`](@ref)
on the newest sets_by_regime.toml of this parameter file, without searching
again. `make explore MODE=sample` with `sample.static = true` does the same
right after the search.
"""
function run_static(cfg::AbstractDict)
    require_sheet(cfg)
    found = String(get(_section(cfg, "sample"), "file", ""))
    files = if isempty(found)
        find_regime_sets(cfg)
    else
        [joinpath(dirname(found), "sets_by_regime.toml")]
    end
    # the newest search in two dimensions: a line has other turing sets than a sheet
    on_sheet(f) = (
        q=joinpath(dirname(f), "params_used.toml");
        !isfile(q) || get(get(TOML.parsefile(q), "field", Dict()), "dimension", 1) == 2
    )
    i = findfirst(on_sheet, files)
    isnothing(i) && error(
        "No 2D search for this parameter file under $(cfg["_results_root"]): run make explore MODE=sample first, with field.dimension=2",
    )
    println("Sets from ", files[i])
    return find_static_sets(cfg, files[i])
end

function require_sheet(cfg::AbstractDict)
    return field_dimension(cfg["_model"]) == 2 || error(
        "Looking for static patterns simulates a sheet: add --2d (field.dimension = 2). On a line, use make explore MODE=simulate",
    )
end
