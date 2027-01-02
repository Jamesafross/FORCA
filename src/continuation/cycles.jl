# cycles.jl
# Limit cycles from a Hopf point: BifurcationKit follows them (collocation), and their
# stability comes from Floquet multipliers computed here. At each period doubling the cycles
# of twice the period are followed too, and those that branch off them in turn. Used by
# explore (continuation.jl) and by forca continue cycle | all (branches.jl).

"What is said of the bifurcations of limit cycles."
const PO_LABELS = Dict(
    :fold => "fold of cycles",
    :pd => "period doubling",
    :ns => "Neimark–Sacker",
    :bp => "branch point",
    :snic => "SNIC (saddle-node on the cycle)",
    :homoclinic => "homoclinic orbit",
)

"""
A bifurcation on a branch of limit cycles: `type` (a key of `PO_LABELS`), parameter `value`,
and the `low` and `high` of every recorded variable there.
"""
struct CycleEvent
    type::Symbol
    value::Float64
    low::Vector{Float64}
    high::Vector{Float64}
end

"""
A stretch of a branch of limit cycles where they grow (or shrink) a lot while the parameter
hardly changes: `value` of the parameter, and `from` and `to`, the numbers of the first and
last of these cycles along the branch. `canard` says whether it is a canard explosion: the
period stays finite, and for part of it small perturbations grow by more than
`CANARD_GROWTH`, because the cycle follows states that repel it.
"""
struct AbruptGrowth
    value::Float64
    from::Int
    to::Int
    canard::Bool
end

"A limit cycle: `value` of the parameter, and its `states` (columns) at `times`, over one period."
struct LimitCycle
    value::Float64
    times::Vector{Float64}
    states::Matrix{Float64}
end
cycle_period(c::LimitCycle) = c.times[end] - c.times[1]

"""
    CycleBranch

Limit cycles in order along their branch: parameter `values`, `period`, the lowest and
highest value of every recorded variable (`low`, `high`: a row for each cycle), the size of
the largest Floquet `multiplier` apart from the one that is always 1 (below 1: stable; 0 for
cycles found by simulation), and the `events` where the branch turns round or a multiplier
crosses the unit circle ([`CycleEvent`](@ref)), the last of them `:snic` or `:homoclinic` if
the branch ends there with an infinite period ([`cycle_end`](@ref)).

`doubled[i]` is the branch of cycles of twice the period that starts at `events[i]`, a period
doubling, and `notes[i]` says why there is none ([`cycles_from_doubling`](@ref)).
[`named_cycles`](@ref) lists a branch with all that branch off it.

`abrupt` lists where the cycles grow abruptly ([`AbruptGrowth`](@ref)). `refined` is the
number of mesh intervals if the branch was solved again on more than `po_mesh` has, otherwise
0, and `coarse` says whether the mesh is still too coarse for some of the cycles
([`cycles_from_hopf`](@ref)).

`found_at` is NaN for a branch that starts at a bifurcation. For one that was entered at a
cycle found by simulation ([`cycles_from_simulation`](@ref)) it is the value of the parameter
there. Such a branch has two ends, or none if it is `closed`: then it comes back to where it
began, and its last cycle is its first. `shrank` is about the last cycle and `shrank_back` about the
first: whether the cycles shrink to nothing there, at a Hopf point. `cycles` are the cycles
themselves (none if the whole branch comes from simulation).
"""
struct CycleBranch
    values::Vector{Float64}
    period::Vector{Float64}
    low::Matrix{Float64}
    high::Matrix{Float64}
    multiplier::Vector{Float64}
    events::Vector{CycleEvent}
    # ends where the cycles shrink to nothing, at another Hopf point, or where cycles of twice
    # the period join the ones they come from
    shrank::Bool
    doubled::Dict{Int,CycleBranch}
    notes::Dict{Int,String}
    abrupt::Vector{AbruptGrowth}
    refined::Int
    coarse::Bool
    closed::Bool
    found_at::Float64
    shrank_back::Bool
    cycles::Vector{LimitCycle}
end
function CycleBranch(
    values,
    period,
    low,
    high,
    multiplier,
    events,
    shrank=false;
    refined=0,
    coarse=false,
    closed=false,
    found_at=NaN,
    shrank_back=false,
    cycles=LimitCycle[],
)
    return CycleBranch(
        values,
        period,
        low,
        high,
        multiplier,
        events,
        shrank,
        Dict{Int,CycleBranch}(),
        Dict{Int,String}(),
        AbruptGrowth[],
        refined,
        coarse,
        closed,
        found_at,
        shrank_back,
        cycles,
    )
end

"""
    named_cycles(starts)

Every branch of limit cycles by name. `starts` are pairs `name => cycles`
([`CycleBranch`](@ref)), such as `"H1" => cycles` for those that start at Hopf point H1. They
come first, then the cycles of twice the period, named after the period doubling where they
start, then those of four times the period, and so on. Each is a named tuple with its `name`,
the `cycle`, the `points`, a name for each of its events (`PD1`, `LPC1`, …, counted in this
order), and `parent`, the name of the branch it starts from (empty for the first ones).
"""
function named_cycles(starts)
    out = NamedTuple{
        (:name, :cycle, :points, :parent),Tuple{String,CycleBranch,Vector{String},String}
    }[]
    counts = Dict{Symbol,Int}()
    todo = Tuple{String,CycleBranch,String}[(String(n), c, "") for (n, c) in starts]
    while !isempty(todo)
        name, c, parent = popfirst!(todo)
        points = map(c.events) do e
            counts[e.type] = get(counts, e.type, 0) + 1
            return string(CYCLE_POINTS[e.type][1], counts[e.type])
        end
        push!(out, (; name, cycle=c, points, parent))
        for i in sort!(collect(keys(c.doubled)))
            push!(todo, (points[i], c.doubled[i], name))
        end
    end
    return out
end

# A multiplier counts as unstable above this: the numerical error of one that is exactly 1
# is far smaller
const MULTIPLIER_LIMIT = 1 + 1e-4

"""
    is_stable(c::CycleBranch)

Whether each cycle of a branch is stable. The smallest cycles, at the Hopf point where the
branch starts, have a multiplier too close to 1 to tell: they are like the first one that is
clear. The same goes for the last ones of a branch that ends in another bifurcation.
"""
function is_stable(c::CycleBranch)
    stable = c.multiplier .< MULTIPLIER_LIMIT
    clear = findall(x -> abs(x - 1) > MULTIPLIER_LIMIT - 1, c.multiplier)
    isempty(clear) && return stable
    stable[1:(clear[1] - 1)] .= stable[clear[1]]
    if c.shrank
        stable[(clear[end] + 1):end] .= stable[clear[end]]
    end
    return stable
end

# Radau IIA with 3 stages: implicit, so the fast decaying delay variables do not force tiny
# steps
const RADAU_C = [(4 - √6) / 10, (4 + √6) / 10, 1.0]
const RADAU_A = [
    (88 - 7√6) / 360 (296 - 169√6) / 1800 (-2 + 3√6) / 225
    (296 + 169√6) / 1800 (88 + 7√6) / 360 (-2 - 3√6) / 225
    (16 - √6) / 36 (16 + √6) / 36 1 / 9
]

"""
    floquet_multipliers(m, p, times, states; substeps = 2)

Floquet multipliers of the periodic orbit of `m` that passes through the columns of `states`
at `times` (the last is the first again), largest first and without the one that belongs to
a shift in time, which is always 1. The linearised equations are integrated along the orbit
(cubic between the given points), with `substeps` Radau steps from each point to the next.

Perturbations can grow by many orders of magnitude on one part of an orbit and shrink again
on another, as on the cycles of a canard explosion. The product of all steps then has lost
its multipliers in rounding error, the 1 included. So the perturbations are taken across the
orbit only, which leaves the 1 out from the start, and the product is kept as an orthogonal
matrix times a triangular one.
"""
function floquet_multipliers(m::Model, p::Parameters, times, states; substeps=2)
    return _multipliers(_steps_across(m, p, times, states; substeps))
end

# The Floquet multipliers from the `steps` of `_steps_across`
function _multipliers(steps)
    n = size(steps[1], 1) + 1
    # Each time round, the directions Q come closer to those that grow most, second most and
    # so on, and Q'PQ to a triangular matrix, which keeps small multipliers exact too
    one_ = Matrix{Float64}(I, n - 1, n - 1)
    Q, product = one_, one_
    for _ in 1:3
        before, R = Q, one_
        for A in steps
            F = qr(A * Q)
            Q, R = Matrix(F.Q), F.R * R
        end
        product = before' * Q * R
    end
    all(isfinite, product) || return fill(ComplexF64(Inf), n - 1)
    return sort(ComplexF64.(eigvals(product)); by=abs, rev=true)
end

# What becomes of small perturbations across an orbit from each of the times to the next: a
# matrix for each step, in directions at right angles to the orbit
function _steps_across(m::Model, p::Parameters, times, states; substeps=2)
    # the directions at each point, the same at the last as at the first
    across = [_across(rhs(x, m, p)) for x in eachcol(states[:, 1:(end - 1)])]
    push!(across, across[1])
    return map(1:(length(times) - 1)) do i
        now = i:(i + 1)
        P = _along_orbit(m, p, times[now], states[:, now], across[i]; substeps)[end]
        return across[i + 1]' * P
    end
end

# The most that a small perturbation across an orbit grows within a period, from any of 20
# points of it to any later one, from the `steps` of `_steps_across`
function _largest_growth(steps)
    n, largest = length(steps), 0.0
    for start in unique(round.(Int, range(1, n, 20)))
        P, size_ = Matrix{Float64}(I, size(steps[1])...), 0.0        # size_ is a logarithm
        for i in start:(start + n - 1)
            P = steps[mod1(i, n)] * P
            now = opnorm(P)
            0 < now < Inf || break
            P, size_ = P ./ now, size_ + log(now)
            largest = max(largest, size_)
        end
    end
    return exp(largest)
end

# Orthonormal directions at right angles to the vector f, as columns
function _across(f)
    n = length(f)
    return (qr(reshape(f, :, 1)).Q * Matrix{Float64}(I, n, n))[:, 2:end]
end

# Small perturbations of an orbit, the columns of P, carried along it by the linearised
# equations: what they are at each of the times
function _along_orbit(m::Model, p::Parameters, times, states, P; substeps=2)
    n, w = size(P)
    out = [P]
    F = [rhs(states[:, i], m, p) for i in eachindex(times)]
    M, R = zeros(3n, 3n), zeros(3n, w)
    for i in 1:(length(times) - 1), l in 0:(substeps - 1)
        h = times[i + 1] - times[i]
        dt = h / substeps
        M .= 0.0
        for (b, c) in enumerate(RADAU_C)
            s = (l + c) / substeps
            x =
                (1 + 2s) * (1 - s)^2 .* states[:, i] .+ s^2 * (3 - 2s) .* states[:, i + 1] .+
                h * s * (1 - s) .* ((1 - s) .* F[i] .- s .* F[i + 1])
            J = jacobian(x, m, p)
            for a in 1:3
                M[((a - 1) * n + 1):(a * n), ((b - 1) * n + 1):(b * n)] .=
                    (-dt * RADAU_A[a, b]) .* J
            end
            R[((b - 1) * n + 1):(b * n), :] .= P
        end
        for d in 1:3n
            M[d, d] += 1
        end
        P = (M \ R)[(2n + 1):3n, :]        # the last stage is the end of the step
        l == substeps - 1 && push!(out, P)
    end
    return out
end

"""
    cycles_from_hopf(m, p, name, br, i, range; settings, folds = [])

The [`CycleBranch`](@ref) of point model `m` that starts at Hopf point number `i` of the
BifurcationKit branch `br` of steady states, over `range` of parameter `name`.
BifurcationKit follows the cycles by collocation (`po_mesh`); their stability is from
[`floquet_multipliers`](@ref). `folds` are the folds of the steady states, `(value, state)`,
where the cycles may end ([`cycle_end`](@ref)). With `settings.period_doublings` above 0 the
cycles of twice the period are followed from each period doubling
([`cycles_from_doubling`](@ref)).

Where small perturbations of a cycle grow a millionfold or more before they shrink again, as
next to a canard explosion, a small error of the mesh is enough for the solver to turn back
or to find bifurcations that are not there. If the error there is above `MESH_ERROR`, the
whole branch is solved again on twice as many intervals, up to `settings.po_mesh_max`. If
that is not enough the branch is marked `coarse`.
"""
function cycles_from_hopf(
    m::Model,
    p::Parameters,
    name,
    br,
    i,
    range;
    settings=ContinuationSettings(),
    folds=[],
    refined=0,
)
    # COPBLS eliminates each mesh interval first: ten times faster than the default dense
    # solve
    options = opts_po(range, settings, n_variables(m))
    intervals, degree = settings.po_mesh
    unknowns = n_variables(m) * (2 * intervals * degree + 1) + 1
    can_refine = 2 * intervals <= settings.po_mesh_max && unknowns <= MAX_CYCLE_UNKNOWNS
    po = with_logger(WithoutStiffWarning(current_logger())) do
        return continuation(
            br,
            i,
            ContinuationPar(options; ds=_side_of_cycles(br, i) * options.ds),
            Collocation(settings.po_mesh...; meshadapt=true);
            # the direction along the branch from the equations. By default it is the
            # difference of the last two cycles, which are on different meshes: with long
            # steps the solver could turn round and come back
            alg=PALC(; tangent=Bordered()),
            linear_algo=BK.COPBLS(),
            normC=norminf,
            verbosity=settings.verbosity,
            callback_newton=NewtonContracts(;
                rate=settings.newton_rate_po, also=_newton_stays_near
            ),
            finalise_solution=_until_shrunk(),
        )
    end
    cycles, shrank = _trimmed(_limit_cycles(po))
    c = _cycle_branch(
        m, p, name, range, cycles; settings, folds, shrank, refined, can_refine
    )
    isnothing(c) || return c
    finer = _with_mesh(settings, (2 * intervals, degree))
    return cycles_from_hopf(
        m, p, name, br, i, range; settings=finer, folds, refined=2 * intervals
    )
end

# The same settings with another `po_mesh`
function _with_mesh(s, po_mesh)
    same = (k => getfield(s, k) for k in fieldnames(ContinuationSettings))
    return ContinuationSettings(; same..., po_mesh)
end

# Passes on all messages but BifurcationKit's "Very stiff bifurcation" at a Hopf point. That
# compares the change of the frequency over the first step with the length of the step, and
# one is proportional to the other: it says nothing about whether the cycles are found.
struct WithoutStiffWarning{L<:AbstractLogger} <: AbstractLogger
    logger::L
end
Logging.min_enabled_level(l::WithoutStiffWarning) = Logging.min_enabled_level(l.logger)
Logging.catch_exceptions(l::WithoutStiffWarning) = Logging.catch_exceptions(l.logger)
Logging.shouldlog(l::WithoutStiffWarning, args...) = Logging.shouldlog(l.logger, args...)
function Logging.handle_message(
    l::WithoutStiffWarning, level, message, mod, args...; kwargs...
)
    mod === BK && startswith(string(message), "Very stiff bifurcation") && return nothing
    return Logging.handle_message(l.logger, level, message, mod, args...; kwargs...)
end

# A callback for `continuation` that stops a branch of cycles once they have shrunk to
# nothing at another Hopf point. What would follow is the steady state, or the same branch
# over again.
function _until_shrunk()
    swings, cycles = Float64[], Any[]
    turned(j) = _opposite(cycles[j], cycles[j + 1])
    return function (z, tau, step, res; iter, kwargs...)
        o = get_periodic_orbit(BK.getprob(iter), z.u, z.p)
        push!(cycles, (collect(o.t), Matrix(o.u)))
        push!(swings, _swing(cycles[end][2]))
        return _before_shrinking(swings, turned) == length(swings)
    end
end

# The size of a cycle: the largest swing of any variable
_swing(x) = maximum(maximum(x; dims=2) .- minimum(x; dims=2))

# The cycles of a BifurcationKit branch `po`. A failed last step can be NaN: that is left out.
function _limit_cycles(po)
    cycles = map(eachindex(po.sol)) do j
        o = get_periodic_orbit(po, j)
        return LimitCycle(po.sol[j].p, collect(Float64, o.t), Matrix{Float64}(o.u))
    end
    return filter(c -> all(isfinite, c.states), cycles)
end

# Those of the `cycles`, in order from where the branch starts, that count, and whether they
# end because they shrink to nothing (or, for those of a period doubling, `level` above 0,
# because they join the ones they come from)
function _trimmed(cycles; level=0)
    kept = cycles[1:_steps_that_count([c.value for c in cycles], cycle_period.(cycles))]
    times(j) = (kept[j].times, kept[j].states)
    last_cycle = _before_shrinking(
        [_swing(c.states) for c in kept], j -> _opposite(times(j), times(j + 1))
    )
    if level > 0
        last_cycle = min(
            last_cycle, _before_joining([_gap(c.times, c.states) for c in kept])
        )
    end
    return kept[1:last_cycle], last_cycle < length(kept)
end

# The CycleBranch of the `cycles`, in order along it, with those that branch off it at period
# doublings. `level` counts the doublings so far: above 0 its cycles have twice the period of
# others. `closed` and `found_at` as in CycleBranch; a branch with a `found_at` has two ends.
# `nothing` if the mesh is too coarse for some of them and the caller `can_refine` it.
function _cycle_branch(
    m::Model,
    p::Parameters,
    name,
    range,
    cycles::Vector{LimitCycle};
    settings,
    folds,
    level=0,
    shrank=false,
    refined=0,
    can_refine=false,
    closed=false,
    found_at=NaN,
    shrank_back=false,
)
    idx = [variable_index(m, r) for r in m.record]
    values, states = [c.value for c in cycles], [c.states for c in cycles]
    steps = [
        _steps_across(m, set_param(p, name, c.value), c.times, c.states) for c in cycles
    ]
    μ = _multipliers.(steps)
    extreme(f) = [f(x[j, :]) for x in states, j in idx]
    low, high, period = extreme(minimum), extreme(maximum), cycle_period.(cycles)
    coarse =
        level == 0 && any(eachindex(values)) do j
            # towards an infinite period perturbations grow along the saddle, which is harmless
            return period[j] < 3 * minimum(period) &&
                   _largest_growth(steps[j]) > DELICATE_GROWTH &&
                   _mesh_error(
                       m, set_param(p, name, values[j]), cycles[j].times, states[j]
                   ) > MESH_ERROR
        end
    coarse && can_refine && return nothing
    # where the period grows without bound: at the last cycle and, if the branch was entered
    # in the middle, maybe at the first
    endings = Tuple{Int,Symbol,Float64,Float64}[]
    for order in (
        isnan(found_at) ? (1:1:length(values),) : (length(values):-1:1, 1:1:length(values))
    )
        (closed || length(values) <= 5) && continue
        last_ = cycles[order[end]]
        ending = cycle_end(
            m, p, name, values[order], period[order], last_.times, last_.states, folds
        )
        isnothing(ending) && continue
        push!(endings, (order[end], ending...))
        # so close to an infinite period rounding swamps the multipliers, which only go on
        # to 0 or infinity: keep the last good ones
        far = findlast(
            j -> abs(values[j] - last_.value) > 1e-3 * (maximum(values) - minimum(values)),
            order,
        )
        if !isnothing(far)
            μ[order[(far + 1):end]] .= Ref(μ[order[far]])
        end
    end
    small = if closed
        falses(length(values))            # no Hopf point on it
    elseif level == 0
        nothing
    else
        # next to the point where the branch starts or ends a multiplier is close to 1, and
        # there is nothing to find
        apart = [maximum(abs, _gap(c.times, c.states)) for c in cycles]
        apart .< min(2 * apart[1], maximum(apart) / 4)
    end
    at, events = _cycle_events(values, period, low, high, μ, small)
    uncertain = Dict{Int,String}()
    for (j, type, value, error_) in endings
        push!(events, CycleEvent(type, value, low[j, :], high[j, :]))
        # say so if not all of the six digits that are printed are certain
        if error_ > 5e-6 * max(abs(value), maximum(values) - minimum(values))
            uncertain[length(events)] = @sprintf(
                "warning: %s is uncertain by about %.1g, because the last cycle is still at %.6g. More steps (max_steps_po) may get closer.",
                name,
                error_,
                values[j]
            )
        end
    end
    size_ = [abs(x[1]) for x in μ]
    c = CycleBranch(
        values,
        period,
        low,
        high,
        size_,
        events,
        shrank;
        refined,
        coarse,
        closed,
        found_at,
        shrank_back,
        cycles,
    )
    merge!(c.notes, uncertain)
    # the cycle nearest to a period doubling
    near(k) = argmin(j -> abs(values[j] - events[k].value), floor(Int, at[k]) .+ (0:1))
    swing = vec(maximum(high .- low; dims=2))
    for growing in _abrupt_stretches(values, swing)
        j = (first(growing) + last(growing)) ÷ 2
        canard =
            maximum(period[growing]) < 3 * minimum(period[growing]) &&
            any(k -> _largest_growth(steps[k]) > CANARD_GROWTH, growing)
        push!(c.abrupt, AbruptGrowth(values[j], first(growing), last(growing), canard))
    end
    for i in eachindex(at)
        events[i].type == :fold || continue
        j = near(i)
        growing = _abrupt_growth(values, swing, j)
        if !isempty(growing)
            canard = any(a -> a.canard && a.from <= j <= a.to, c.abrupt)
            c.notes[i] = _not_a_sure_size(name, canard)
            continue
        end
        try
            k = j == length(values) ? j - 1 : j + 1
            v, _, x = fold_of_cycles(
                m,
                p,
                name,
                (cycles[j].times, states[j], values[j]),
                (cycles[k].times, states[k], values[k]);
                settings,
            )
            events[i] = CycleEvent(
                :fold, v, [minimum(x[l, :]) for l in idx], [maximum(x[l, :]) for l in idx]
            )
        catch err
            err isa InterruptException && rethrow()
            c.notes[i] =
                "warning: this is an estimate from the cycles next to it: " *
                first(sprint(showerror, err), 100)
        end
    end
    pds = [i for i in eachindex(at) if events[i].type == :pd]
    # the exact cycles there: (value, times, states)
    exact = Dict{Int,Tuple{Float64,Vector{Float64},Matrix{Float64}}}()
    for i in pds
        j = near(i)
        try
            exact[i] = period_doubling(
                m, p, name, cycles[j].times, states[j], values[j], events[i].value; settings
            )
            v, _, x = exact[i]
            events[i] = CycleEvent(
                :pd, v, [minimum(x[l, :]) for l in idx], [maximum(x[l, :]) for l in idx]
            )
        catch err
            err isa InterruptException && rethrow()
            c.notes[i] = _not_doubled(err)
        end
    end
    for i in pds
        haskey(c.notes, i) && continue
        if level >= settings.period_doublings
            c.notes[i] = "not followed: period_doublings is $(settings.period_doublings)"
            continue
        end
        v, times, x = exact[i]
        try
            d = cycles_from_doubling(
                m, p, name, times, x, v, range; settings, folds, level=level + 1
            )
            d = _with_doubling(d, events[i], times[end] - times[1], μ[near(i)]; first=true)
            if d.shrank
                # the period doubling where it ends
                others = filter(!=(i), pds)
                gap(k) = abs(events[k].value - d.values[end])
                k = isempty(others) ? 0 : argmin(gap, others)
                if k > 0 && gap(k) < 1e-2 * (range[2] - range[1])
                    d = _with_doubling(
                        d, events[k], period[near(k)], μ[near(k)]; first=false
                    )
                    c.notes[k] = @sprintf(
                        "the other end of the cycles from %s = %.6g", name, events[i].value
                    )
                end
            end
            c.doubled[i] = d
        catch err
            err isa InterruptException && rethrow()
            c.notes[i] = _not_doubled(err)
        end
    end
    return c
end

# What is said of a fold where the cycles grow abruptly
function _not_a_sure_size(name, canard)
    canard &&
        return "warning: it is in the canard explosion, so $name is well defined there but the size of the cycle is not"
    return "warning: the size of the cycle at this fold is uncertain, because the cycles grow abruptly there. " *
           "$name at the fold is well defined, but the size depends on the mesh: compare it with that on a finer po_mesh."
end

"""
    describe_abrupt(a::AbruptGrowth, c::CycleBranch, name, record)

One line on a stretch `a` of the cycles `c` where they grow abruptly, such as `canard
explosion at I = 0.324179: max v from -0.1 to 1.6`. `name` is the parameter and `record` the
recorded variables; of the first of them, the maximum or the minimum is given, whichever
changes most.
"""
function describe_abrupt(a::AbruptGrowth, c::CycleBranch, name, record)
    change(y) = abs(y[a.to, 1] - y[a.from, 1])
    what, y = change(c.high) >= change(c.low) ? ("max", c.high) : ("min", c.low)
    lowest, highest = extrema(c.values[(a.from):(a.to)])
    return @sprintf(
        "%s at %s = %.6g: %s %s from %.3g to %.3g while %s changes by %.1g, period from %.3g to %.3g",
        a.canard ? "canard explosion" : "the cycles change size abruptly",
        name,
        a.value,
        what,
        record[1],
        y[a.from, 1],
        y[a.to, 1],
        name,
        highest - lowest,
        c.period[a.from],
        c.period[a.to]
    )
end

# What is said of the mesh of the cycles `c` if it was made finer or is too coarse, else ""
function _describe_mesh(c::CycleBranch)
    c.coarse && return "warning: the mesh " *
           (c.refined > 0 ? "of $(c.refined) intervals, already refined, " : "") *
           "is too coarse for some of these cycles, where small perturbations grow a millionfold or more. " *
           "The branch may turn back, miss a canard explosion or have bifurcations that are not there: " *
           "compare it with a finer one (po_mesh, po_mesh_max)."
    c.refined > 0 &&
        return "solved again on $(c.refined) mesh intervals, because small perturbations of some of these cycles grow a millionfold or more"
    return ""
end

function _not_doubled(err)
    return "the cycles of twice the period could not be followed: " *
           first(sprint(showerror, err), 100)
end

# The branch `d` of cycles of twice the period with the period doubling where it starts or
# ends added: `period` and multipliers `μ` are of the cycle that doubles there
function _with_doubling(d::CycleBranch, e::CycleEvent, period, μ; first)
    others = deleteat!(abs2.(μ), argmin(abs.(μ .+ 1)))
    join_(new, old) = first ? vcat(new, old) : vcat(old, new)
    return CycleBranch(
        join_(e.value, d.values),
        join_(2 * period, d.period),
        join_(e.low', d.low),
        join_(e.high', d.high),
        join_(maximum(others; init=1.0), d.multiplier),
        d.events,
        d.shrank,
        d.doubled,
        d.notes,
        # the numbers of the cycles are one higher if one is put in front
        [AbruptGrowth(a.value, a.from + first, a.to + first, a.canard) for a in d.abrupt],
        d.refined,
        d.coarse,
        d.closed,
        d.found_at,
        d.shrank_back,
        d.cycles,
    )
end

# The side of a Hopf point its cycles are on: 1 for larger parameter values, -1 for smaller.
# The branch has to be started that way: started towards the Hopf point the cycles shrink,
# and can end up on the steady state.
function _side_of_cycles(br, i)
    nf = BK.get_normal_form(br, i).nf
    return real(nf.a) * real(nf.b) > 0 ? -1 : 1
end

# Stop a Newton iteration that runs away, before the equations overflow: the step is then
# tried again, shorter
function _newton_stays_near(s; kwargs...)
    return all(isfinite, s.x) && s.residual <= 100 * max(first(s.residuals), 1.0)
end

# How many cycles of a branch to keep. Where the period grows without bound the parameter
# settles: once its steps are below 1e-5 of the branch and it stays there, the rest is the
# same end again, with multipliers that are ever harder to compute.
function _steps_that_count(values, period)
    size, shortest = maximum(values) - minimum(values), Inf
    for i in 2:length(values)
        shortest = min(shortest, period[i - 1])
        period[i] > 3 * shortest && abs(values[i] - values[i - 1]) < 1e-5 * size || continue
        all(
            j -> abs(values[j] - values[i]) < 0.02 * size && period[j] >= period[i],
            i:length(values),
        ) && return i
    end
    return length(values)
end

# How many cycles of a branch come before they shrink to nothing at another Hopf point, from
# the size of each. What follows is the steady state itself, or the same cycles over again:
# the solver can come back from the steady state along the branch. It can also step over the
# Hopf point, from a small cycle to one of the other side, which is the same cycle half a
# period on: `turned(j)` says if cycles j and j + 1 go opposite ways round their means.
function _before_shrinking(swings, turned=j -> false)
    largest = maximum(swings; init=0.0)
    nothing_left = <=(1e-6 * largest)
    first_cycle = findfirst(!nothing_left, swings)
    isnothing(first_cycle) && return 0
    last_cycle =
        something(findnext(nothing_left, swings, first_cycle), length(swings) + 1) - 1
    over = findfirst(
        j -> min(swings[j], swings[j + 1]) < largest / 2 && turned(j),
        first_cycle:(last_cycle - 1),
    )
    return isnothing(over) ? last_cycle : first_cycle + over - 1
end

# Whether two cycles, each given by its times and states (columns), move in opposite
# directions round their means at the same part of the period
function _opposite((t1, x1), (t2, x2); n=100)
    around(t, x) = begin
        y = reduce(hcat, [_state_at(t, x, k / n) for k in 0:(n - 1)])
        y .- sum(y; dims=2) ./ n
    end
    return dot(around(t1, x1), around(t2, x2)) < 0
end

"""
    cycle_end(m, p, name, values, period, times, states, folds)

How a branch of limit cycles of `m` ends, if its period grows without bound: `(:snic,
value, error)`, `(:homoclinic, value, error)`, or `nothing` if it does not grow (less than
three times the shortest) or fits neither. `value` is the parameter at the end, where the
period is infinite, and `error` about how uncertain that is. `values` and `period` are those along the branch, `times` and
`states` (columns) the last cycle, and `folds` the folds of the steady states, `(value,
state)`.

- SNIC: where the last cycle is slowest it passes a fold of the steady states, and the
  period grows like
  1/√distance to the fold.
- Homoclinic: where it is slowest it passes a saddle, and the period grows like
  −log(distance)/λ, with λ the rate of the saddle that
  sets it (the slower of leaving and coming back). The last cycle is a little before the
  end, which is worked out from this law.
"""
function cycle_end(m::Model, p::Parameters, name, values, period, times, states, folds)
    T, at = period[end], values[end]
    T > 3 * minimum(period) || return nothing
    swing = max.(vec(maximum(states; dims=2) .- minimum(states; dims=2)), 1e-12)
    q = set_param(p, name, at)
    slow = states[
        :, argmin([maximum(abs.(rhs(x, m, q)) ./ swing) for x in eachcol(states)])
    ]
    near(u) = maximum(abs.(slow[1:length(u)] .- u) ./ swing[1:length(u)]) < 0.1
    # the last stretch over which the period doubles
    n = length(values)
    start = findlast(j -> period[j] < T / 2 || period[j] >= period[j + 1], 1:(n - 1))
    i = (something(start, 0) + 1):n
    for (v, u) in sort(collect(folds); by=f -> abs(f[1] - at))
        near(u) && length(i) >= 4 || continue
        all(j -> (values[j] - v) * (at - v) > 0, i) || continue
        d = abs.(values[i] .- v)
        A, wrong = _straight(1 ./ sqrt.(d), period[i])
        A > 0 &&
            wrong < 0.03 &&
            wrong < _straight(log.(d), period[i])[2] &&
            return :snic, Float64(v), 0.0
    end
    # with long steps the period can double within two or three cycles: take at least four
    i = min(first(i), n - 3):n
    all(>(0), diff(period[i])) || return nothing
    rate = _saddle_rate(m, q, slow, near)
    isnothing(rate) && return nothing
    # value = end + C exp(-rate * period), so its slope falls off at the same rate. That is
    # the slope between two cycles at the middle of their periods, apart from the factor
    # `wide`, which is not 1 if the periods are far apart.
    j = i[2:end]
    step = period[j] .- period[j .- 1]
    change = abs.(values[j] .- values[j .- 1])
    sure = change .> 1e-9 * (maximum(values) - minimum(values))         # not rounding
    count(sure) >= 2 || return nothing
    wide = sinh.(rate .* step ./ 2) ./ (rate .* step ./ 2)
    slope, wrong = _straight(
        ((period[j] .+ period[j .- 1]) ./ 2)[sure], log.(change ./ step ./ wide)[sure]
    )
    wrong < 0.1 && 0.7 < -slope / rate < 1.4 || return nothing
    limit, error_ = _limit_of_values(values[i], period[i], rate)
    # the saddle may have another rate there
    rate = something(_saddle_rate(m, set_param(p, name, limit), slow, near), rate)
    limit, error_ = _limit_of_values(values[i], period[i], rate)
    abs(limit - at) < 0.1 * (maximum(values) - minimum(values)) || return nothing
    return :homoclinic, limit, error_
end

# The rate at which cycles come close to a homoclinic orbit of the saddle next to state
# `slow`: the slower of leaving the saddle and coming back to it. `nothing` if there is no
# saddle `near` it.
function _saddle_rate(m::Model, p::Parameters, slow, near)
    u, ok = newton(m, p, slow)
    ok && near(u) || return nothing
    λ = real.(eigvals(jacobian(u, m, p)))
    any(>(0), λ) && any(<(0), λ) || return nothing
    return min(minimum(filter(>(0), λ)), -maximum(filter(<(0), λ)))
end

# Where `values` of the parameter go as the period grows without bound, if they are
# end + C exp(-rate * period), from the last two cycles; and how uncertain that is: the
# larger of the differences from what the two pairs of cycles before those give. That of the
# earlier pair counts for less the further the period has grown since.
function _limit_of_values(values, period, rate)
    function from_two(j)
        r = exp(-rate * (period[j] - period[j - 1]))
        return (values[j] - r * values[j - 1]) / (1 - r)
    end
    n = length(values)
    limit, since = from_two(n), exp(-rate * (period[n] - period[n - 2]))
    return limit, max(abs(limit - from_two(n - 1)), since * abs(limit - from_two(n - 2)))
end

# The slope of the straight line through (x, y), and its largest error as a fraction of the
# spread of y
function _straight(x, y)
    A = [x ones(length(x))]
    c = A \ y
    return c[1], maximum(abs.(A * c .- y)) / max(maximum(y) - minimum(y), eps())
end

# Value at x of the polynomial through the points (xs, ys)
function _lagrange(xs, ys, x)
    return sum(
        ys[i] * prod((x - xs[j]) / (xs[i] - xs[j]) for j in eachindex(xs) if j != i) for
        i in eachindex(xs)
    )
end

# :pd, :ns or :bp, by where the multiplier z crosses the unit circle
_crossing_type(z) =
    if abs(imag(z)) > 1e-6 * abs(z)
        :ns
    elseif real(z) < 0
        :pd
    else
        :bp
    end

# Whether a multiplier, near 1 at the first of the cycles `js`, is clearly below 1 further on,
# before it is clearly above. `size(j)` is the logarithm of its size at cycle j.
function _comes_from_below(size, js)
    margin = log(MULTIPLIER_LIMIT)
    j = findfirst(j -> !(abs(size(j)) <= margin), js)
    return !isnothing(j) && size(js[j]) < 0
end

# Where the branch turns round, as indices. Two turns closer together in the parameter than
# 1/1000 of what the branch spans are noise of the mesh (it is adapted from step to step).
function _turns(values, skip)
    turns = [
        i for i in 2:(length(values) - 1) if
        !skip[i] && (values[i] - values[i - 1]) * (values[i + 1] - values[i]) < 0
    ]
    small = 1e-3 * (maximum(values) - minimum(values))
    while (
        j = findfirst(
            j -> abs(values[turns[j + 1]] - values[turns[j]]) < small, 1:(length(turns) - 1)
        )
    ) !== nothing
        deleteat!(turns, [j, j + 1])
    end
    return turns
end

# Where `values` turn round next to point `i`, as a distance `s` along the branch, on the
# polynomial through the five points around it (three if one of them is to be skipped or
# missing). Returns those points too.
function _turning_point(s, values, i, skip)
    near = (i - 2):(i + 2)
    if first(near) < 1 || last(near) > length(s) || any(skip[near])
        near = (i - 1):(i + 1)
    end
    up = values[i] > values[i - 1] ? 1 : -1
    height(x) = up * _lagrange(s[near], values[near], x)
    left, right = s[i - 1], s[i + 1]
    for _ in 1:60
        a, b = left + (right - left) / 3, right - (right - left) / 3
        if height(a) < height(b)
            left = a
        else
            right = b
        end
    end
    return near, (left + right) / 2
end

# From how large a growth of small perturbations within a period on the mesh of a cycle is
# checked, and the largest error that is then accepted (see `_mesh_error`). Measured on
# Morris–Lecar and FitzHugh–Nagumo with canard explosions: below this error the branches come
# out the same on finer meshes, above it they can turn back or have false bifurcations.
const DELICATE_GROWTH = 1e6
const MESH_ERROR = 3e-8

# The error of the mesh of a cycle: how far the equations, solved from each of the times to
# the next, end from the state there, as a fraction of the swing of each variable. The
# largest of all.
function _mesh_error(m::Model, p::Parameters, times, states)
    swing = max.(vec(maximum(states; dims=2) .- minimum(states; dims=2)), 1e-12)
    f(x) = rhs(x, m, p)
    return maximum(1:(length(times) - 1)) do i
        x, h = states[:, i], times[i + 1] - times[i]
        # Runge–Kutta steps short enough for the fastest decay
        n = clamp(ceil(Int, 2 * h * opnorm(jacobian(x, m, p), 1)), 4, 200)
        dt = h / n
        for _ in 1:n
            a = f(x)
            b = f(x .+ dt / 2 .* a)
            c = f(x .+ dt / 2 .* b)
            d = f(x .+ dt .* c)
            x = x .+ dt / 6 .* (a .+ 2 .* b .+ 2 .* c .+ d)
        end
        return maximum(abs.(x .- states[:, i + 1]) ./ swing)
    end
end

# From how large a growth of small perturbations within a period on abrupt growth of the
# cycles is called a canard explosion
const CANARD_GROWTH = 1e3

# Where the cycles grow abruptly along a branch, as ranges that do not overlap: those of
# `_abrupt_growth`, the largest change of size first
function _abrupt_stretches(values, swing)
    growth(r) = -(extrema(swing[r])...)
    found = unique(_abrupt_growth(values, swing, i) for i in eachindex(values))
    stretches = typeof(1:2)[]
    for r in sort(filter(!isempty, found); by=growth)
        all(q -> isempty(intersect(q, r)), stretches) && push!(stretches, r)
    end
    return sort(stretches; by=first)
end

# Where the cycles grow abruptly: the cycles next to number `i` with the
# same parameter value, to 1e-6 of what the branch spans, if their `swing` differs by more
# than a quarter of the largest. Otherwise empty.
function _abrupt_growth(values, swing, i)
    small = 1e-6 * (maximum(values) - minimum(values))
    same(j) = abs(values[j] - values[i]) < small
    from = something(findprev(!same, eachindex(values), i), 0) + 1
    to = something(findnext(!same, eachindex(values), i), length(values) + 1) - 1
    lowest, highest = extrema(swing[from:to])
    return highest - lowest > maximum(swing) / 4 ? (from:to) : (i:(i - 1))
end

# A fold of cycles is where the parameter turns round and also where a multiplier goes
# through 1. Where the cycles grow abruptly the two are found at different places: there the
# parameter hardly changes over many cycles, less than the error of the mesh, and seems to
# turn round elsewhere. The multiplier is then the better guide, so each of the `folds` moves to the
# closest of the `crossings` of 1 among those cycles (`abrupt(i)` at cycle i), which is no
# branch point of its own. Both are `(index, event)`; returns the two together.
function _join_folds(folds, crossings, abrupt)
    joined = copy(crossings)
    for fold in folds
        growing = abrupt(Int(fold[1]))
        same = filter(eachindex(joined)) do i
            at, e = joined[i]
            return e.type == :bp && floor(Int, at) in growing && ceil(Int, at) in growing
        end
        if isempty(same)
            push!(joined, fold)
        else
            i = argmin(i -> abs(joined[i][1] - fold[1]), same)
            at, e = joined[i]
            joined[i] = (at, CycleEvent(:fold, e.value, e.low, e.high))
        end
    end
    return joined
end

# Folds and crossings of the unit circle along a branch of cycles, in order along it: where
# they are, as indices with a fraction, and what. Nothing is looked for at the cycles that are
# `tiny` (by default those of little swing).
function _cycle_events(values, period, low, high, μ, tiny=nothing)
    n = length(values)
    n < 2 && return Float64[], CycleEvent[]
    swing = vec(maximum(high .- low; dims=2))
    # next to the Hopf point the parameter wobbles and a multiplier is close to 1
    if isnothing(tiny)
        tiny = swing .< 0.02 * maximum(swing)
    end
    # distance along the branch, by numbers that hardly depend on the mesh. The size of the
    # cycle is one of them: with a constant period the parameter alone turns back on itself
    # at a fold. A number that only changes by rounding does not count.
    relative(x) = x ./ max(maximum(x) - minimum(x), 1e-6 * maximum(abs, x), eps())
    s = [
        0.0;
        cumsum(
            hypot.(
                diff(relative(values)), diff(relative(period)), diff(relative(swing)), 1e-9
            ),
        )
    ]
    folds, crossings = Tuple{Float64,CycleEvent}[], Tuple{Float64,CycleEvent}[]
    turns = _turns(values, tiny)
    abrupt(i) = _abrupt_growth(values, swing, i)
    for i in turns
        near, top = _turning_point(s, values, i, tiny)
        # the cycle there: next to a fold its size changes fast with the parameter
        at_top(size) = [_lagrange(s[near], y, top) for y in eachcol(size[near, :])]
        v = _lagrange(s[near], values[near], top)
        push!(folds, (i, CycleEvent(:fold, v, at_top(low), at_top(high))))
    end
    for i in 2:n
        tiny[i - 1] && continue
        n1, n2 = (count(>(MULTIPLIER_LIMIT) ∘ abs, μ[j]) for j in (i - 1, i))
        n1 == n2 && continue
        # the multiplier that crosses, sorted by size
        k = max(n1, n2)
        size(j) = log(abs(μ[j][k]))
        a, b = size(i - 1), size(i)
        type = _crossing_type(abs(a) < abs(b) ? μ[i - 1][k] : μ[i][k])
        # the fold itself (_join_folds sees to those where the cycles grow abruptly)
        type == :bp &&
            any(j -> i - 2 <= j <= i + 1 && isempty(abrupt(j)), turns) &&
            continue
        # a multiplier that only leaves 1, as next to a Hopf point, does not cross it
        type == :bp &&
            !_comes_from_below(j -> size(j), n1 > n2 ? (i:n) : ((i - 1):-1:1)) &&
            continue
        t = clamp(-a / (b - a), 0, 1)
        v = values[i - 1] + t * (values[i] - values[i - 1])
        four = (i - 2):(i + 1)
        if first(four) >= 1 &&
            last(four) <= n &&
            all(j -> _crossing_type(μ[j][k]) == type && isfinite(size(j)), four)
            # the cubic through four points, by bisection between the middle two
            left, right = s[i - 1], s[i]
            for _ in 1:50
                x = (left + right) / 2
                if (_lagrange(s[four], size.(four), x) > 0) == (a > 0)
                    (left = x)
                else
                    (right = x)
                end
            end
            v = _lagrange(s[four], values[four], (left + right) / 2)
        end
        push!(
            crossings,
            (
                i - 0.5,
                CycleEvent(
                    type,
                    v,
                    (1 - t) .* low[i - 1, :] .+ t .* low[i, :],
                    (1 - t) .* high[i - 1, :] .+ t .* high[i, :],
                ),
            ),
        )
    end
    found = sort!(_join_folds(folds, crossings, abrupt); by=first)
    return first.(found), last.(found)
end

"""
    fold_of_cycles(m, p, name, cycle, next; settings)

The fold of cycles close to `cycle`, where parameter `name` turns round along the branch.
`cycle` and `next`, the one beside it on the branch, are each `(times, states, value)`, with
the states as columns. Returns the parameter value and the times and states of the cycle at
the fold.

Every cycle on the way is the exact one, on the mesh of `cycle`: Newton's method finds it at
a set distance along the branch, with the parameter free. The distance is changed, by the
secant method, until the direction of the branch has no part along the parameter.
"""
function fold_of_cycles(
    m::Model, p::Parameters, name, cycle, next; settings=ContinuationSettings()
)
    times, states, value = cycle
    n, degree = n_variables(m), settings.po_mesh[2]
    T = times[end] - times[1]
    mesh = (times .- times[1]) ./ T
    z = [vec(states); T; value]           # the cycle, its period and the parameter
    coll = _collocation(
        bifurcation_problem(m, states[:, 1], set_param(p, name, value), name),
        mesh[1:degree:end],
        degree,
        z[1:(end - 1)],
    )
    residual(z) = BK.po_residual(coll, z[1:(end - 1)], set_param(p, name, z[end]))
    function slope(z)
        h = 1e-6 * max(abs(z[end]), 1e-2)
        δ = [zeros(length(z) - 1); h]
        ∂v = (residual(z .+ δ) .- residual(z .- δ)) ./ 2h
        q = set_param(p, name, z[end])
        return [sparse(BK.po_analytical_jacobian(coll, z[1:(end - 1)], q)) sparse(∂v)]
    end
    # distances with the mean square of the states, as BifurcationKit has them
    weights = [fill(1 / length(states), length(states)); 1.0; 1.0]
    distance(a) = sqrt(sum(weights .* a .^ 2))
    along(A, direction) = qr([A; sparse((weights .* direction)')])
    function tangent(z, direction)
        t = along(slope(z), direction) \ [zeros(length(z) - 1); 1.0]
        return t ./ distance(t)
    end

    other_times, other_states, other_value = next
    other = reduce(hcat, [_state_at(other_times, other_states, s) for s in mesh])
    chord = [vec(other); other_times[end] - other_times[1]; other_value] .- z
    far = distance(chord)
    direction = tangent(z, chord)
    # the cycle one step on, or nothing if Newton's method goes far from the prediction: then
    # it is on its way to another solution, such as the steady state
    function cycle_after(step)
        y = z .+ step .* direction
        for _ in 1:10
            r = residual(y)
            maximum(abs, r) < 1e-10 && return y
            y = y .- along(slope(y), direction) \ [r; 0.0]
            distance(y .- z .- step .* direction) < abs(step) / 4 || return nothing
        end
        return nothing
    end
    step, moved = far / 10, 0.0
    for _ in 1:40
        z_next = cycle_after(step)
        if isnothing(z_next)
            step /= 2
            abs(step) > 1e-6 * far || error("Newton's method lost the cycle")
            continue
        end
        before, moved = direction[end], moved + step
        z, direction = z_next, tangent(z_next, direction)
        abs(moved) < 3 * far || error("the parameter does not turn round close by")
        now = direction[end]
        step = now == before ? 0.0 : clamp(-now * step / (now - before), -far, far)
        abs(step) < 1e-6 * far &&
            return z[end], z[end - 1] .* mesh, reshape(z[1:(end - 2)], n, :)
    end
    return error("the search for where the parameter turns round did not settle")
end

# --------------------------------------------------------------------------
# Period doubling

# Cycles of twice the period are followed on twice as many mesh intervals, which takes four
# times the memory: not beyond this many unknowns
const MAX_CYCLE_UNKNOWNS = 8000

# How far the first cycle of twice the period is from the one it branches off, as a fraction
# of the swing: the largest is tried first, and halved until the multiplier that is 1 at the
# period doubling is still close to it. Further on the next period doubling could be missed.
const DOUBLED_STARTS = 0.05 ./ 2 .^ (0:6)

"""
    period_doubling(m, p, name, times, states, value, guess; settings)

The period doubling near `guess`, a value of parameter `name`, of the cycles that include the
one with `states` (columns) at `times` for `value`: where a Floquet multiplier is -1.
Returns the parameter value and the times and states of the cycle there. Each cycle on the
way is the exact one (collocation, on the mesh of `times`).
"""
function period_doubling(
    m::Model,
    p::Parameters,
    name,
    times,
    states,
    value,
    guess;
    settings=ContinuationSettings(),
)
    n, degree = n_variables(m), settings.po_mesh[2]
    T = times[end] - times[1]
    τ = (times .- times[1]) ./ T
    x = [vec(states); T]
    coll = _collocation(
        bifurcation_problem(m, states[:, 1], set_param(p, name, value), name),
        τ[1:degree:end],
        degree,
        x,
    )
    unpack(x) = (x[end] .* τ, reshape(x[1:(end - 1)], n, :))
    # zero at the period doubling
    function beyond(x, v)
        μ = floquet_multipliers(m, set_param(p, name, v), unpack(x)...)
        return real(argmin(z -> abs(z + 1), μ)) + 1
    end
    v, last_v, last_g = Float64(guess), Float64(value), beyond(x, value)
    for _ in 1:12
        x = _cycle_at(coll, m, p, name, x, last_v, v)
        g = beyond(x, v)
        abs(g) < 1e-8 && break
        next = v == last_v || g == last_g ? v : v - g * (v - last_v) / (g - last_g)
        last_v, last_g = v, g
        abs(next - v) < 1e-10 * max(1, abs(v)) && break
        v = next
    end
    abs(beyond(x, v)) < 1e-4 || error("no period doubling at $name = $guess")
    return (v, unpack(x)...)
end

"""
    cycles_from_doubling(m, p, name, times, states, value, range;
                         settings, folds = [], level = 1)

The [`CycleBranch`](@ref) of cycles with twice the period that starts at a period doubling
([`period_doubling`](@ref)): the cycle there has the `states` (columns) at `times`, and
`value` of parameter `name`. A small perturbation of it comes back after one period with the
opposite sign, so the cycle run through twice, plus and then minus that perturbation, is
close to one of twice the period. Newton's method finds the exact one at a fixed small
distance from the cycle, with the parameter free, which also gives the side the new branch is
on; BifurcationKit then follows it as in [`cycles_from_hopf`](@ref), on a mesh of twice as
many intervals.

The branch ends (`shrank`) where the two halves of its cycles become the same again, at
another period doubling of the first cycles. `level` counts the doublings since the Hopf
point: up to `settings.period_doublings` of them are followed.
"""
function cycles_from_doubling(
    m::Model,
    p::Parameters,
    name,
    times,
    states,
    value,
    range;
    settings=ContinuationSettings(),
    folds=[],
    level=1,
)
    n, degree = n_variables(m), settings.po_mesh[2]
    intervals = 2 * ((length(times) - 1) ÷ degree)
    size_ = n * (intervals * degree + 1) + 1
    size_ > MAX_CYCLE_UNKNOWNS && error(
        "they need $size_ unknowns, more than $MAX_CYCLE_UNKNOWNS (try a coarser po_mesh)",
    )
    T, τ = times[end] - times[1], (times .- times[1]) ./ (times[end] - times[1])
    ζ = _doubling_mode(m, set_param(p, name, value), times, states)
    swing = maximum(maximum(states; dims=2) .- minimum(states; dims=2))
    ζ .*= swing / maximum(abs, ζ)
    twice = hcat(states, states[:, 2:end])
    mode = hcat(ζ, .-ζ[:, 2:end])

    coll = _collocation(
        bifurcation_problem(m, states[:, 1], set_param(p, name, value), name),
        [τ[1:degree:end] ./ 2; 0.5 .+ τ[(1 + degree):degree:end] ./ 2],
        degree,
        [vec(twice); 2T],
    )
    x, v = zeros(0), value
    for distance in DOUBLED_STARTS
        x, v = _at_distance(
            coll, m, p, name, [vec(twice); 2T], value, distance .* vec(mode)
        )
        μ = floquet_multipliers(
            m,
            set_param(p, name, v),
            x[end] .* BK.get_times(coll),
            reshape(x[1:(end - 1)], n, :),
        )
        minimum(abs, μ .- 1) < 0.1 && break
    end
    side = v < value ? -1 : 1
    coll = BK.setproperties(
        coll; prob_vf=bifurcation_problem(m, x[1:n], set_param(p, name, v), name)
    )

    # stop when the halves are the same again, or change places: the branch is then run through
    # a second time
    gaps = Matrix{Float64}[]
    function goes_on(z, tau, step, res; kwargs...)
        push!(gaps, _gap(BK.get_times(coll), reshape(z.u[1:(end - 1)], n, :)))
        return _before_joining(gaps) == length(gaps)
    end
    options = opts_po(range, settings, n)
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
    cycles, shrank = _trimmed(_limit_cycles(po); level)
    return _cycle_branch(m, p, name, range, cycles; settings, folds, level, shrank)
end

# Collocation problem for cycles of `bifprob` on a mesh (from 0 to 1), with the phase fixed by
# the cycle `guess` (states one after the other, then the period)
function _collocation(bifprob, mesh, degree, guess)
    n, intervals = length(bifprob.u0), length(mesh) - 1
    unknowns = length(guess) - 1
    coll = BK.setproperties(
        Collocation(intervals, degree; meshadapt=true);
        N=n,
        prob_vf=bifprob,
        ϕ=zeros(unknowns),
        xπ=zeros(unknowns),
        ∂ϕ=zeros(n, intervals * degree),
        cache=BK.POCollCache(Float64, intervals, n, degree),
    )
    BK.update_mesh!(coll, mesh)
    BK.updatesection!(coll, guess, nothing)
    return coll
end

# The perturbation of a cycle that changes sign in a period, at each of the times
function _doubling_mode(m::Model, p::Parameters, times, states)
    n = n_variables(m)
    λ, V = eigen(_along_orbit(m, p, times, states, Matrix{Float64}(I, n, n))[end])
    ζ = real.(V[:, argmin(abs.(λ .+ 1))])
    return reduce(hcat, _along_orbit(m, p, times, states, reshape(ζ, :, 1)))
end

# (Newton's method below solves with QR: the sparse LU of these matrices can be wrong by
# orders of magnitude, because of the fast decay towards the cycle.)
#
# The cycle at parameter value `v`, from the cycle x at `from`: in one go, or by way of the
# value halfway
function _cycle_at(coll, m::Model, p::Parameters, name, x, from, v; tol=1e-10, depth=4)
    y, q = copy(x), set_param(p, name, v)
    for _ in 1:10
        r = BK.po_residual(coll, y, q)
        maximum(abs, r) < tol && return y
        all(isfinite, r) || break
        y = y .- qr(sparse(BK.po_analytical_jacobian(coll, y, q))) \ r
    end
    depth == 0 && error("Newton's method lost the cycle at $name = $v")
    half = (from + v) / 2
    y = _cycle_at(coll, m, p, name, x, from, half; tol, depth=depth - 1)
    return _cycle_at(coll, m, p, name, y, half, v; tol, depth=depth - 1)
end

# The cycle, and its parameter value, whose distance from `guess` along `mode` is that of
# guess + mode, by Newton's method in the states, the period and the parameter
function _at_distance(
    coll, m::Model, p::Parameters, name, guess, value, mode; tol=1e-9, max_iter=20
)
    x, v = guess .+ [mode; 0.0], Float64(value)
    direction = [mode; 0.0] ./ dot(mode, mode)
    residual(x, v) = BK.po_residual(coll, x, set_param(p, name, v))
    for _ in 1:max_iter
        r = [residual(x, v); dot(direction, x .- guess) - 1]
        maximum(abs, r) < tol && return x, v
        h = 1e-6 * max(abs(v), 1e-2)
        ∂v = (residual(x, v + h) .- residual(x, v - h)) ./ 2h
        J = sparse(BK.po_analytical_jacobian(coll, x, set_param(p, name, v)))
        δ = qr([J sparse(∂v); sparse(direction') spzeros(1, 1)]) \ r
        all(isfinite, δ) || break
        x, v = x .- δ[1:(end - 1)], v - δ[end]
    end
    return error("Newton's method found no first cycle")
end

# The state of a cycle after `part` of its period (0 to 1), between the saved times
function _state_at(times, states, part)
    t = times[1] + part * (times[end] - times[1])
    i = clamp(searchsortedlast(times, t), 1, length(times) - 1)
    s = (t - times[i]) / (times[i + 1] - times[i])
    return (1 - s) .* states[:, i] .+ s .* states[:, i + 1]
end

# The first half of a cycle minus the second, at evenly spaced times (a column each)
function _gap(times, states; n=100)
    at(part) = _state_at(times, states, part)
    return reduce(hcat, [at(s) .- at(s + 0.5) for s in (0:(n - 1)) ./ 2n])
end

# How many of these gaps are before the two halves are the same again: there the gap goes
# through zero and changes sign
function _before_joining(gaps)
    small = maximum(abs, gaps[1]) / 4
    i = findfirst(
        i -> maximum(abs, gaps[i]) < small || (i > 1 && dot(gaps[i], gaps[i - 1]) <= 0),
        eachindex(gaps),
    )
    return isnothing(i) ? length(gaps) : i - 1
end
