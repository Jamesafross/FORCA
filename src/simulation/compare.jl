# compare.jl
# One parameter set simulated at a few values of one parameter, drawn side by
# side on the same colour scale (`forca compare`, `make sim MODE=compare`), for
# one parameter or for several, one at a time.

const COMPARE_KEYS = ("vary", "values", "factors", "values_for", "show")
# used when neither values nor factors are given
const COMPARE_FACTORS = [0.5, 0.75, 1.0, 1.25, 1.5]
const COMPARE_FRAMES = 1000      # frames kept per run when save_every asks for more

"""
    follow_state(m, p, u, name, value; steps = 40)

The steady state `u` of the model at parameters `p`, followed as parameter
`name` moves to `value` in small steps. Returns `(u, true)`, or `(u, false)` if
the state disappears on the way (past a fold, for example).
"""
function follow_state(m::Model, p::Parameters, u::AbstractVector, name, value; steps=40)
    from = Float64(getproperty(p, Symbol(name)))
    # no steps between a finite and an infinite value (a conduction speed): straight to it
    path = if isfinite(from) && isfinite(value)
        range(from, value; length=steps + 1)[2:end]
    else
        [value]
    end
    for v in path
        u, ok = newton(m, set_param(p, name, v), u)
        ok || return u, false
    end
    return u, true
end

"""
    compare_field(m, p, fs, sc, name, values; state = nothing, base = nothing, steady = SteadyStateSettings())

Simulate the field with parameter `name` at each of `values`, several at a
time if Julia has several threads. All runs share the domain, the grid and the
random seed: the ones that the parameters `p` themselves would get. Each
starts from the steady state of `p` followed to the new value; if that state no
longer exists there, from the one `which_state` picks. `base`, a finished run of `p`
itself on the same settings, is used again for the value that `p` already has.
Returns a vector of `(; value, res, followed)`; a value whose simulation fails is
reported and left out.
"""
function compare_field(
    m::Model,
    p::Parameters,
    fs::FieldSettings,
    sc::AbstractDict,
    name,
    values;
    state=nothing,
    base=nothing,
    steady=SteadyStateSettings(),
)
    u0 = isnothing(state) ? choose_homogeneous_state(m, p, fs, sc; steady) : state
    L, n, j = if field_dimension(m) == 2
        choose_sheet(u0, m, p, fs, sc)
    else
        choose_ring(u0, m, p, fs, sc)
    end
    println(
        describe_grid(
            field_dimension(m) == 2 ? "sheet" : "ring", m, p, sc, L, n, 2π * j / L
        ),
    )
    sc = merge(sc, Dict{String,Any}("domain_length" => L, "n_x" => n))
    if !haskey(sc, "save_from")
        # the whole run, so that the GIF shows the patterns form
        t_end, dt = Float64(get(sc, "t_end", 500.0)), Float64(get(sc, "save_every", 0.5))
        sc["save_from"] = 0.0
        sc["save_every"] = max(dt, t_end / COMPARE_FRAMES)
    end
    @printf("t_end = %g\n", Float64(get(sc, "t_end", 500.0)))
    runs = Vector{Any}(nothing, length(values))
    own = Float64(getproperty(p, Symbol(name)))
    lk = ReentrantLock()
    Threads.@threads :dynamic for i in eachindex(values)
        value = values[i]
        if !isnothing(base) && value == own
            runs[i] = (; value, res=base, followed=true)
            continue
        end
        try
            q = set_param(p, name, value)
            u, followed = follow_state(m, p, u0, name, value)
            if !followed
                u = choose_homogeneous_state(m, q, fs, sc; steady, verbose=false)
            end
            seconds = @elapsed res = simulate_space(m, q, fs, sc; state=u, verbose=false)
            runs[i] = (; value, res, followed)
            lock(lk) do
                @printf(
                    "  %s = %g done (%.0f s)%s\n",
                    name,
                    value,
                    seconds,
                    if followed
                        ""
                    else
                        ": the steady state of the set does not exist here, started from another one"
                    end
                )
                flush(stdout)
            end
        catch e
            e isa InterruptException && rethrow()
            lock(lk) do
                @printf(
                    "  %s = %g FAILED, left out: %s\n",
                    name,
                    value,
                    first(split(sprint(showerror, e), '\n'))
                )
                flush(stdout)
            end
        end
    end
    filter!(!isnothing, runs)
    isempty(runs) && error("No simulation finished for $name")
    return runs
end

"""
    compare_window(runs)

The last fifth of the runs, in which their end states are classified; longer if
that holds fewer than six saved frames.
"""
function compare_window(runs)
    t = runs[1].res.sol.t
    return max(
        maximum(r -> r.res.sol.t[end], runs) / 5,
        length(t) > 6 ? 1.001 * (t[end] - t[end - 5]) : t[end],
    )
end

# smallest and largest value of variable number `slot` of m.record over a run, without its
# noisy start
function shown_range(res, slot)
    frames = res.sol.u[min(2, end):end]
    if res isa SheetRun
        return extrema(Iterators.flatten(extrema(view(f, :, slot)) for f in frames))
    end
    i = field_index(res.model, res.model.record[slot])
    return extrema(Iterators.flatten(extrema(_grid_field(res, y, i)) for y in frames))
end

"""
    compared_parameters(m, p, vary)

The parameters named by `vary`: a list, `"a,b"`, or `"all"` for every
parameter of the model that a factor can change (not 0 or infinite in `p`).
"""
function compared_parameters(m::Model, p::Parameters, vary)
    names = String.(strip.(
        if vary isa AbstractVector
            String.(vary)
        else
            split(String(vary), ','; keepempty=false)
        end,
    ))
    isempty(names) &&
        error("Give the parameter to change: compare.vary=NAME (forca compare --vary NAME)")
    if names == ["all"]
        value(n) = Float64(getproperty(p, n))
        skipped = filter(n -> iszero(value(n)) || !isfinite(value(n)), user_parameters(m))
        isempty(skipped) || println(
            "Left out, because no factor changes a value of 0 or Inf: ",
            join(skipped, ", "),
        )
        return String.(setdiff(user_parameters(m), skipped))
    end
    for name in names
        is_parameter(m, name) ||
            error("[compare] vary: '$name' is not a parameter of model \"$(m.name)\"")
    end
    allunique(names) || error("[compare] vary: the same parameter is listed twice")
    return names
end

_numbers(x) = Float64.(x isa AbstractVector ? x : [x])

"""
    compared_values(c, name, own; several = false)

The values of parameter `name`, which is `own` in the set, that the `[compare]`
section `c` asks for: its list in `values_for`, else `values`, else `own` times
each of `factors` (in increasing order). The set's own value is added to a list in
`values_for`, and always with `several` parameters, for which `values` is an error.
"""
function compared_values(c, name, own; several=false)
    # on the command line the table arrives as compare.values_for.NAME=[...]
    listed = get(
        get(c, "values_for", Dict{String,Any}()), name, get(c, "values_for.$name", nothing)
    )
    add_own = several || !isnothing(listed)
    if isnothing(listed) && haskey(c, "values")
        several && error(
            "[compare] values are for one parameter. For several, give factors (forca compare --factors 0.5,1,1.5) " *
            "or a list for each (compare.values_for.$name=[1,2,3])",
        )
        listed = c["values"]
    end
    if isnothing(listed)
        if iszero(own) || !isfinite(own)
            error(
                "$name is $own in this set, which no factor changes. Give its values: " *
                (several ? "compare.values_for.$name=[1,2,3]" : "--values 1,2,3"),
            )
        else
            nothing
        end
        # rounded, so that 0.983 * 1.5 is not shown or saved as 1.4744999999999999
        values = [
            f == 1 ? own : round(own * f; sigdigits=6) for
            f in _numbers(get(c, "factors", COMPARE_FACTORS))
        ]
        sort!(values)
    else
        values = _numbers(listed)
    end
    isempty(values) && error("[compare] no values for $name")
    allunique(values) || error("[compare] values: the same value is listed twice")
    add_own && !(own in values) && sort!(push!(values, own))
    return values
end

# Files of one parameter: compare.csv, compare.png and compare.gif in `dir`. Returns the end
# states.
function save_compare(dir, name, runs, own, spec, sc::AbstractDict)
    m = runs[1].res.model
    window = compare_window(runs)
    ends = [classify_dynamics(r.res; window) for r in runs]
    ranges = join(("$(v)_min,$(v)_max" for v in m.record), ",")
    write_csv(
        joinpath(dir, "compare.csv"),
        [name, "label,detail,k_dom,omega,pattern_amp,bulk_amp,mean", ranges],
        map(zip(runs, ends)) do (r, e)
            numbers = [e.k_dom, e.omega, e.pattern_amp, e.bulk_amp, e.mean]
            foreach(i -> append!(numbers, shown_range(r.res, i)), eachindex(m.record))
            return [sig(r.value, 8); e.label; quoted(e.detail); sig.(numbers, 6)]
        end,
    )
    println("\nEnd states (last $(round(window, sigdigits = 3)) time units):")
    for (r, e) in zip(runs, ends)
        @printf("  %s = %-8g %s (%s)\n", name, r.value, e.label, e.detail)
    end
    data = (; runs, name, own, title=isempty(spec) ? "" : "set $spec", window)
    save_plot(:compare, data, joinpath(dir, "compare.png"))
    if Bool(get(sc, "gif", false))
        file = save_plot(
            :compare_gif,
            (;
                data...,
                frames=Int(get(sc, "gif_frames", 150)),
                fps=Int(get(sc, "gif_fps", 15)),
            ),
            joinpath(dir, "compare.gif"),
        )
        isnothing(file) || println("Animation: ", file)
    end
    return ends
end

# What the overview figure needs of a run, so that the run itself can be dropped:
# the first variable, at the end on a sheet and over the whole run on a ring
function overview_panel(r, own)
    res = r.res
    x = res isa SheetRun ? (0:(res.g.n - 1)) .* (res.g.L / res.g.n) : res.g.x
    F = if res isa SheetRun
        reshape(res.sol.u[end][:, 1], res.g.n, res.g.n)'
    else
        v = variable_index(res.model, res.model.record[1])
        reduce(hcat, [_grid_field(res, y, v) for y in res.sol.u])'
    end
    return (;
        r.value,
        own=r.value == own,
        x,
        y=res isa SheetRun ? x : res.sol.t,
        F=Float32.(F),
        range=shown_range(res, 1),
    )
end

"""
    run_compare(cfg)

`make sim MODE=compare`: simulate one set (`simulate_space.set`, or the
parameter file's own values) at a few values of the parameter `vary` in
`[compare]` with [`compare_field`](@ref). The values are `values`, or the set's
own value times each of `factors`. Saves in results/<name>/compare/:
compare.csv (end state, size of the pattern and range of each variable, by
value), compare.png and, with `gif = true`, compare.gif: one column per value,
one row per variable in `show`, each row on one colour scale. Returns the runs.

If `vary` names several parameters, or `"all"`, they are changed one at a time
while the others keep the set's values. Each gets those files in a folder of its
own, compare/<parameter>/, `values_for` can hold a list of values for any of
them, and compare/ gets overview.csv (all end states) and overview.png (a row
per parameter). The set itself is simulated once. Returns the end states:
a vector of `(; name, value, label, detail)`.
"""
function run_compare(cfg::AbstractDict)
    c = _section(cfg, "compare")
    bad = filter(
        k -> !(k in COMPARE_KEYS) && !startswith(k, "values_for."), collect(keys(c))
    )
    isempty(bad) || error(
        "Unknown [compare] setting(s): $(join(sort(bad), ", ")). Known: $(join(COMPARE_KEYS, ", "))",
    )
    isempty(cfg["_model"].inputs) &&
        error("make sim MODE=compare needs a neural field model (inputs with kernels)")
    sc, steady = field_sim_settings(cfg), steady_state_settings(cfg)
    (; m, p, fs, state, spec) = field_simulation_set!(cfg, sc, steady)
    names = compared_parameters(m, p, get(c, "vary", ""))
    several = length(names) > 1
    own(name) = Float64(getproperty(p, Symbol(name)))
    # all lists before the first simulation, so that a mistake shows at once
    values = [compared_values(c, name, own(name); several) for name in names]
    show = shown_variables(m, get(c, "show", get(sc, "show", String[])))
    if !isempty(show)
        # runs are classified by the first one, which has to be a variable of the model
        first_variable = isnothing(find_quantity(m, show[1])) ? Symbol[] : m.record[1:1]
        kept = union(first_variable, show)
        empty!(m.record)
        append!(m.record, kept)
    end
    dir = results_dir(cfg, "compare")
    run_values(name, vals; options...) =
        compare_field(m, p, fs, sc, name, vals; steady, options...)
    if several
        if isnothing(state)
            state = choose_homogeneous_state(m, p, fs, sc; steady)
        end
        return _compare_several(
            dir,
            m,
            names,
            values,
            own,
            spec,
            sc,
            (x...; base) -> run_values(x...; state, base),
        )
    end
    name, vals = names[1], values[1]
    @printf(
        "%s, %d at a time\n",
        _listed(name, vals, own(name)),
        min(length(vals), Threads.nthreads())
    )
    runs = run_values(name, vals; state)
    save_compare(dir, name, runs, own(name), spec, sc)
    println("Saved results in ", dir)
    return runs
end

function _listed(name, values, own)
    list = join((@sprintf("%g", v) for v in values), ", ")
    return @sprintf("%s = %s (the set has %g)", name, list, own)
end

# Several parameters, one at a time: a folder for each, and one table and figure of them all.
# `simulate(name, values; base)` gives the runs; `base` is a run of the set itself, which is
# simulated once
function _compare_several(
    dir, m::Model, names, values, own, spec, sc::AbstractDict, simulate
)
    @printf(
        "%d parameters, one at a time: %d simulations, %d at a time\n",
        length(names),
        sum(length, values) - length(names) + 1,
        Threads.nthreads()
    )
    base, rows, panels = nothing, NamedTuple[], []
    for (i, (name, vals)) in enumerate(zip(names, values))
        println("\n[$i/$(length(names))] ", _listed(name, vals, own(name)))
        local runs
        try
            runs = simulate(name, vals; base)
        catch e
            e isa InterruptException && rethrow()
            println("  $name left out: ", first(split(sprint(showerror, e), '\n')))
            continue
        end
        k = findfirst(r -> r.value == own(name), runs)
        if !isnothing(k)
            base = runs[k].res
        end
        ends = save_compare(mkpath(joinpath(dir, name)), name, runs, own(name), spec, sc)
        append!(rows, [(; name, r.value, e.label, e.detail) for (r, e) in zip(runs, ends)])
        push!(panels, (; name, runs=[overview_panel(r, own(name)) for r in runs]))
        # written after every parameter: a long job that is stopped keeps what it has
        write_csv(
            joinpath(dir, "overview.csv"),
            ["parameter,value,set_value,label,detail"],
            (
                (r.name, sig(r.value, 8), sig(own(r.name), 8), r.label, quoted(r.detail))
                for r in rows
            ),
        )
    end
    isempty(panels) && error("No simulation finished")
    save_plot(
        :compare_overview,
        (;
            rows=panels,
            variable=m.record[1],
            sheet=base isa SheetRun,
            title=isempty(spec) ? "" : "set $spec",
        ),
        joinpath(dir, "overview.png"),
    )
    println("\nSaved a folder per parameter, overview.csv and overview.png in ", dir)
    return rows
end
