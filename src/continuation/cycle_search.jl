# cycle_search.jl
# Limit cycles that start at no Hopf point found so far, such as an isola: a closed branch of
# cycles, joined to nothing. A simulation that settles on a cycle gives a first one, Newton's
# method the exact cycle next to it, and the branch is then followed both ways, until it
# closes or ends. Used by forca continue all | cycle (branches.jl).

# How close a run has to come back to where it was a period before, as a fraction of the
# swing of each variable, to have settled on a cycle. Newton's method does the rest.
const SETTLED = 1e-3

# The mean of each variable over a cycle and the root mean square of its distance from it.
# Unlike the highest and lowest of a few points these hardly depend on the mesh, and not at
# all on where the cycle starts.
function _shape(c::LimitCycle)
    steps = diff(c.times) ./ cycle_period(c)
    average(x) = (x[:, 1:(end - 1)] .+ x[:, 2:end]) * steps ./ 2
    means = average(c.states)
    return means, sqrt.(average((c.states .- means) .^ 2))
end

# A cycle as a point: the parameter in units of `width`, the logarithm of the period, and the
# shape in units of `swing`
function _as_point(c::LimitCycle, width, swing)
    means, spread = _shape(c)
    return [c.value / width; log(cycle_period(c)); means ./ swing; spread ./ swing]
end

function _swings(x)
    return max.(
        vec(maximum(x; dims=2) .- minimum(x; dims=2)), 1e-9 * maximum(abs, x), 1e-12
    )
end

# Whether two cycles for the same parameter value are the same one
function _same_cycle(a::LimitCycle, b::LimitCycle; tol=5e-3)
    swing = max.(_swings(a.states), _swings(b.states))
    return maximum(abs, _as_point(a, Inf, swing) .- _as_point(b, Inf, swing)) < tol
end

# Whether the branch passes `cycle` between its neighbouring cycles `a` and `b`. If the
# straight line between those comes near, the exact cycle of the branch there decides.
function _passes(m::Model, p::Parameters, name, width, a, b, cycle::LimitCycle; settings)
    swing = _swings(cycle.states)
    x, y, z = (_as_point(c, width, swing) for c in (a, b, cycle))
    long = norm(y .- x)
    long > 0 || return false
    part = clamp(dot(z .- x, y .- x) / long^2, 0, 1)
    off = norm(z .- x .- part .* (y .- x))
    off < long / 2 || return false
    on_branch = try
        _exact_cycle(m, p, name, part < 0.5 ? a : b, cycle.value; settings)
    catch err
        err isa InterruptException && rethrow()
        # next to a fold there may be none of the branch at this value
        return off < long / 20
    end
    return _same_cycle(on_branch, cycle) || off < long / 20
end

# Whether `cycle` is on branch `c`, or on one that branches off it
function _has_cycle(m::Model, p::Parameters, name, width, c::CycleBranch, cycle; settings)
    any(
        j -> _passes(m, p, name, width, c.cycles[j], c.cycles[j + 1], cycle; settings),
        1:(length(c.cycles) - 1),
    ) && return true
    return any(d -> _has_cycle(m, p, name, width, d, cycle; settings), values(c.doubled))
end

# The exact cycle at parameter value `v` close to `c`, by collocation on a mesh of
# `settings.po_mesh` that is even along the cycle
function _exact_cycle(m::Model, p::Parameters, name, c::LimitCycle, v=c.value; settings)
    coll, x = _on_mesh(m, p, name, c; settings)
    x = _cycle_at(coll, m, p, name, x, c.value, v; depth=v == c.value ? 0 : 4)
    return LimitCycle(
        v, x[end] .* BK.get_times(coll), reshape(x[1:(end - 1)], n_variables(m), :)
    )
end

# The collocation problem for a cycle and the cycle as its unknowns
function _on_mesh(m::Model, p::Parameters, name, c::LimitCycle; settings)
    intervals, degree = settings.po_mesh
    part = (c.times .- c.times[1]) ./ cycle_period(c)
    # as far apart in time as along the cycle, each variable in units of its swing
    far = [hypot(d...) for d in eachcol(diff(c.states; dims=2) ./ _swings(c.states))]
    along = [0.0; cumsum(far)]
    along = along ./ along[end] .+ part
    mesh = map(range(0, 2, intervals + 1)) do s
        i = clamp(searchsortedlast(along, s), 1, length(along) - 1)
        return part[i] +
               (s - along[i]) / (along[i + 1] - along[i]) * (part[i + 1] - part[i])
    end
    mesh[1], mesh[end] = 0.0, 1.0
    problem = bifurcation_problem(m, c.states[:, 1], set_param(p, name, c.value), name)
    unknowns = n_variables(m) * (intervals * degree + 1) + 1
    times = BK.get_times(_collocation(problem, mesh, degree, ones(unknowns)))
    states = reduce(hcat, [_state_at(c.times, c.states, s) for s in times])
    x = [vec(states); cycle_period(c)]
    return _collocation(problem, mesh, degree, x), x
end

"""
    settle_on_cycle(m, p, u0; t_end = 2000.0)

Simulate model `m` from `u0` until it settles on a limit cycle, for `t_end` time units and up
to as many again. Returns `(:cycle, times, states)`, one period of it, with the states as
columns, or `(what, [], [])` with `what` `:steady` if it settles on a steady state,
`:unsettled` if it does neither (chaos, a torus, or a slow approach) and `:lost` if the
numbers run away.

A run has settled on a cycle if it comes back, to 1/1000 of the swing of every variable, to
where it was a period before, each time one variable rises through its mean in the last
period. A cycle may pass the mean several times in a period.
"""
function settle_on_cycle(m::Model, p::Parameters, u0::AbstractVector; t_end=2000.0)
    f!(du, u, q, t) = m.rhs_iip(du, u, q)
    nothing_found(what) = (what, Float64[], zeros(n_variables(m), 0))
    function run(u, t; options...)
        problem = ODE.ODEProblem(f!, u, (0.0, t), p)
        # a run that is lost says so in the result
        return with_logger(Logging.NullLogger()) do
            return ODE.solve(
                problem, ODE.Tsit5(); abstol=1e-9, reltol=1e-8, maxiters=10^7, options...
            )
        end
    end
    good(sol, t) = sol.t[end] == t && all(isfinite, sol.u[end])
    sol = run(Vector{Float64}(u0), Float64(t_end); save_everystep=false)
    good(sol, t_end) || return nothing_found(:lost)
    # the longest stretch first would be slow to look through: start with a short one
    what = :unsettled
    for stretch in t_end ./ (64, 32, 16, 8, 4, 2)
        sol = run(sol.u[end], stretch)
        good(sol, stretch) || return nothing_found(:lost)
        states = reduce(hcat, sol.u)
        if all(_swings(states) .<= 1e-6 .* (1 .+ vec(maximum(abs, states; dims=2))))
            what = :steady
            continue
        end
        what = :unsettled
        from, to = _last_period(sol, states)
        from < to || continue
        times = range(from, to, 2001)
        return :cycle, collect(times) .- from, reduce(hcat, [sol(t) for t in times])
    end
    return nothing_found(what)
end

# When the last period of a run starts and ends, (0, 0) if it does not repeat itself
function _last_period(sol, states)
    swing = _swings(states)
    steps = [diff(sol.t); 0.0]
    means = states * (steps ./ sum(steps))
    moving = swing .> 1e-5 .* (1e-3 .+ vec(maximum(abs, states; dims=2)))
    # the variable that rises through its mean least often (but often enough to tell)
    rises(i) =
        findall(j -> states[i, j] < means[i] <= states[i, j + 1], 1:(size(states, 2) - 1))
    options = filter(r -> length(r[2]) >= 3, [(i, rises(i)) for i in findall(moving)])
    isempty(options) && return 0.0, 0.0
    variable, passed = argmin(r -> length(r[2]), options)
    at = map(passed) do j
        a, b = sol.t[j], sol.t[j + 1]
        for _ in 1:50
            t = (a + b) / 2
            if sol(t; idxs=variable) < means[variable]
                a = t
            else
                b = t
            end
        end
        return (a + b) / 2
    end
    there = [sol(t) for t in at]
    n = length(at)
    for k in 1:((n - 1) ÷ 2)
        all(j -> all(abs.(there[j] .- there[j - k]) .< SETTLED .* swing), (n - k + 1):n) &&
            return at[n - k], at[n]
    end
    return 0.0, 0.0
end

"""
    cycles_from_simulation(m, p, name, cycle, range; settings, folds = [])

The [`CycleBranch`](@ref) of point model `m` that `cycle` is on (a [`LimitCycle`](@ref), such
as one that a simulation settled on), over `range` of parameter `name`. It is followed both
ways. If it comes back to the first cycle it is `closed`. Otherwise it goes from one end to
the other, which can be the edge of the range, a Hopf point where the cycles shrink to
nothing, or a cycle with an infinite period ([`cycle_end`](@ref)). `folds` and `settings` are
as for [`cycles_from_hopf`](@ref), and a branch that needs a finer mesh is solved again in the
same way.
"""
function cycles_from_simulation(
    m::Model,
    p::Parameters,
    name,
    cycle::LimitCycle,
    range;
    settings=ContinuationSettings(),
    folds=[],
    refined=0,
)
    first_cycle = _exact_cycle(m, p, name, cycle; settings)
    ahead, closed = _follow_cycles(m, p, name, first_cycle, range, 1; settings)
    shrank, shrank_back = false, false
    cycles = if closed
        _from_a_plain_point(ahead)
    else
        back, _ = _follow_cycles(m, p, name, first_cycle, range, -1; settings)
        (ahead, shrank), (back, shrank_back) = _trimmed(ahead), _trimmed(back)
        # an end at a Hopf point comes first, as on the branches that start at one
        if shrank && !shrank_back
            ahead, back, shrank, shrank_back = back, ahead, false, true
        end
        [reverse(back[2:end]); ahead]
    end
    intervals, degree = settings.po_mesh
    unknowns = n_variables(m) * (2 * intervals * degree + 1) + 1
    can_refine = 2 * intervals <= settings.po_mesh_max && unknowns <= MAX_CYCLE_UNKNOWNS
    found_at = cycle.value
    c = _cycle_branch(
        m,
        p,
        name,
        range,
        cycles;
        settings,
        folds,
        shrank,
        refined,
        can_refine,
        closed,
        found_at,
        shrank_back,
    )
    isnothing(c) || return c
    return cycles_from_simulation(
        m,
        p,
        name,
        cycle,
        range;
        settings=_with_mesh(settings, (2 * intervals, degree)),
        folds,
        refined=2 * intervals,
    )
end

# The cycles from `start` on, with the parameter at first going up (`side` 1) or down (-1),
# and whether they came back to `start`, which is then the last one too
function _follow_cycles(m::Model, p::Parameters, name, start, range, side; settings)
    coll, x = _on_mesh(m, p, name, start; settings)
    width, swing = range[2] - range[1], _swings(start.states)
    shrunk = _until_shrunk()
    cycles, closed, farthest = LimitCycle[], false, 0.0
    begins = _as_point(start, width, swing)
    away(c) = _as_point(c, width, swing) .- begins
    function goes_on(z, tau, step, res; iter, kwargs...)
        o = get_periodic_orbit(BK.getprob(iter), z.u, z.p)
        push!(cycles, LimitCycle(z.p, collect(Float64, o.t), Matrix{Float64}(o.u)))
        n = length(cycles)
        if n > 3
            a, b = cycles[n - 1], cycles[n]
            # the same way as at the start, and after it has been somewhere else
            forward = dot(away(b) .- away(a), away(cycles[2])) > 0
            far = farthest > 3 * norm(away(b) .- away(a))
            closed = forward && far && _passes(m, p, name, width, a, b, start; settings)
            closed && return false
        end
        farthest = max(farthest, norm(away(cycles[n])))
        return shrunk(z, tau, step, res; iter, kwargs...)
    end
    options = opts_po(range, settings, n_variables(m))
    po = continuation(
        coll,
        x,
        PALC(; tangent=Bordered()),
        ContinuationPar(options; ds=side * options.ds);
        linear_algo=BK.COPBLS(),
        normC=norminf,
        verbosity=settings.verbosity,
        callback_newton=NewtonContracts(;
            rate=settings.newton_rate_po, also=_newton_stays_near
        ),
        finalise_solution=goes_on,
    )
    closed && return [cycles[1:(end - 1)]; start], true
    return _limit_cycles(po), false
end

# A closed branch with its first and last cycle, which are the same, as far as possible from
# where the parameter turns round: bifurcations are looked for between neighbours. The
# simulated cycle is left out: it has one close to it, on a mesh adapted like the others.
function _from_a_plain_point(cycles)
    loop = cycles[2:(end - 1)]
    n, v = length(loop), [c.value for c in loop]
    turns = filter(i -> (v[i] - v[mod1(i - 1, n)]) * (v[mod1(i + 1, n)] - v[i]) <= 0, 1:n)
    apart(i) = minimum(j -> min(mod(i - j, n), mod(j - i, n)), turns; init=n)
    i = argmax(apart, 1:n)
    return [loop[i:end]; loop[1:i]]
end

# --------------------------------------------------------------------------
# The search

"""
    CycleSearch

What a search for limit cycles by simulation did ([`search_cycles`](@ref)): the `values` of
the parameter tried, with `n_starts` runs at each, how many of all runs ended on a `cycle`, on
a `steady` state, `unsettled` or `lost` ([`settle_on_cycle`](@ref)), and `notes` on cycles
that could not be followed.
"""
struct CycleSearch
    values::Vector{Float64}
    n_starts::Int
    cycle::Int
    steady::Int
    unsettled::Int
    lost::Int
    notes::Vector{String}
end

"""
    search_cycles(m, p, name, range, known; values, n_starts = 6, starts = nothing,
                  t_end = 2000.0, seed = 1, settings, folds = [])

Look for limit cycles of point model `m` that are on none of the `known` branches
([`CycleBranch`](@ref)): simulate from `n_starts` states at each of the `values` of parameter
`name`, and follow every cycle that a run settles on and that is not on a branch yet
([`cycles_from_simulation`](@ref)). The states are spread over the ranges of the variables in
the model file, or come from `starts(q, n, seed)`, a vector of them for the parameters `q`.
Returns the new branches and a [`CycleSearch`](@ref).

It finds stable cycles only, and only those that a start leads to. That nothing is found does
not show that there is nothing.
"""
function search_cycles(
    m::Model,
    p::Parameters,
    name,
    range,
    known;
    values,
    n_starts=6,
    starts=nothing,
    t_end=2000.0,
    seed=1,
    settings=ContinuationSettings(),
    folds=[],
)
    has_delays(m) &&
        error("limit cycles of a model with delays x(t - tau) are not searched for")
    width, found, notes = range[2] - range[1], CycleBranch[], String[]
    counts = Dict(:cycle => 0, :steady => 0, :unsettled => 0, :lost => 0)
    spread(q, n, seed) = collect.(eachrow(_starting_points(m, n, seed)))
    from = something(starts, spread)
    for (i, v) in enumerate(values)
        q = set_param(p, name, v)
        states = from(q, n_starts, seed + i - 1)
        runs = Vector{Tuple{Symbol,Vector{Float64},Matrix{Float64}}}(undef, length(states))
        Threads.@threads :dynamic for j in eachindex(states)
            runs[j] = settle_on_cycle(m, q, states[j]; t_end)
        end
        seen = LimitCycle[]
        for (what, times, x) in runs
            counts[what] += 1
            what == :cycle || continue
            rough = LimitCycle(v, times, x)
            any(c -> _same_cycle(c, rough; tol=1e-2), seen) && continue
            push!(seen, rough)
            try
                cycle = _exact_cycle(m, p, name, rough; settings)
                # a run that spirals slowly into a steady state also seems to repeat itself
                if _swing(cycle.states) < _swing(x) / 2
                    counts[:cycle] -= 1
                    counts[:steady] += 1
                    continue
                end
                any(
                    c -> _has_cycle(m, p, name, width, c, cycle; settings),
                    Iterators.flatten((known, found)),
                ) && continue
                push!(
                    found, cycles_from_simulation(m, p, name, cycle, range; settings, folds)
                )
            catch err
                err isa InterruptException && rethrow()
                push!(
                    notes,
                    @sprintf(
                        "a run at %s = %.6g settled on a limit cycle of period %.4g that could not be followed: %s",
                        name,
                        v,
                        times[end],
                        first(sprint(showerror, err), 100)
                    ),
                )
            end
        end
    end
    search = CycleSearch(
        collect(Float64, values),
        n_starts,
        counts[:cycle],
        counts[:steady],
        counts[:unsettled],
        counts[:lost],
        notes,
    )
    return found, search
end
