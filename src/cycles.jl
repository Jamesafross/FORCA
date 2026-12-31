# cycles.jl
# Limit cycles from a Hopf point: BifurcationKit follows them (collocation), and their
# stability comes from Floquet multipliers computed here. Used by explore (continuation.jl)
# and by forca continue cycle | all (branches.jl).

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
    CycleBranch

Limit cycles in order along their branch: parameter `values`, `period`, the lowest and
highest value of every recorded variable (`low`, `high`: a row for each cycle), the size of
the largest Floquet `multiplier` apart from the one that is always 1 (below 1: stable; 0 for
cycles found by simulation), and the `events` where the branch turns round or a multiplier
crosses the unit circle ([`CycleEvent`](@ref)), the last of them `:snic` or `:homoclinic` if
the branch ends there with an infinite period ([`cycle_end`](@ref)).
"""
struct CycleBranch
    values::Vector{Float64}
    period::Vector{Float64}
    low::Matrix{Float64}
    high::Matrix{Float64}
    multiplier::Vector{Float64}
    events::Vector{CycleEvent}
    # ends where the cycles shrink to nothing, at another Hopf point
    shrank::Bool
end
function CycleBranch(values, period, low, high, multiplier, events)
    return CycleBranch(values, period, low, high, multiplier, events, false)
end

# A multiplier counts as unstable above this: the numerical error of one that is exactly 1
# is far smaller
const MULTIPLIER_LIMIT = 1 + 1e-4

"""
    is_stable(c::CycleBranch)

Whether each cycle of a branch is stable. The smallest cycles, at the Hopf point where the
branch starts, have a multiplier too close to 1 to tell: they are like the first one that is
clear.
"""
function is_stable(c::CycleBranch)
    stable = c.multiplier .< MULTIPLIER_LIMIT
    i = findfirst(x -> abs(x - 1) > MULTIPLIER_LIMIT - 1, c.multiplier)
    if !isnothing(i)
        stable[1:(i - 1)] .= stable[i]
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
a shift in time. The linearised equations are integrated along the orbit (cubic between the
given points), with `substeps` Radau steps from each point to the next.
"""
function floquet_multipliers(m::Model, p, times, states; substeps=2)
    n = n_variables(m)
    F = [rhs(states[:, i], m, p) for i in eachindex(times)]
    P = Matrix{Float64}(I, n, n)
    M, R = zeros(3n, 3n), zeros(3n, n)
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
    end
    all(isfinite, P) || return fill(ComplexF64(Inf), n - 1)
    μ = eigvals(P)
    deleteat!(μ, argmin(abs.(μ .- 1)))
    return sort(ComplexF64.(μ); by=abs, rev=true)
end

"""
    cycles_from_hopf(m, p, name, br, i, range; settings, folds = [])

The [`CycleBranch`](@ref) of point model `m` that starts at Hopf point number `i` of the
BifurcationKit branch `br` of steady states, over `range` of parameter `name`.
BifurcationKit follows the cycles by collocation (`po_mesh`); their stability is from
[`floquet_multipliers`](@ref). `folds` are the folds of the steady states, `(value, state)`,
where the cycles may end ([`cycle_end`](@ref)).
"""
function cycles_from_hopf(
    m::Model, p, name, br, i, range; settings=ContinuationSettings(), folds=[]
)
    # COPBLS eliminates each mesh interval first: ten times faster than the default dense
    # solve
    options = opts_po(range, settings, n_variables(m))
    po = continuation(
        br,
        i,
        ContinuationPar(options; ds=_side_of_cycles(br, i) * options.ds),
        Collocation(settings.po_mesh...; meshadapt=true);
        linear_algo=BK.COPBLS(),
        normC=norminf,
        verbosity=settings.verbosity,
        callback_newton=_newton_stays_near,
    )
    values, idx = Float64[s.p for s in po.sol], [variable_index(m, r) for r in m.record]
    orbits = [get_periodic_orbit(po, j) for j in eachindex(values)]
    states = [Matrix(o.u) for o in orbits]
    good = findall(x -> all(isfinite, x), states)       # a failed last step can be NaN
    good = good[1:_steps_that_count(
        values[good], [orbits[j].t[end] - orbits[j].t[1] for j in good]
    )]
    # where the cycles shrink to nothing at another Hopf point, the last steps can be the
    # steady state itself: not cycles
    swing(x) = maximum(maximum(x; dims=2) .- minimum(x; dims=2))
    swings = swing.(states[good])
    last_cycle = something(findlast(>(1e-6 * maximum(swings; init=0.0)), swings), 0)
    shrank = last_cycle < length(good)
    good = good[1:last_cycle]
    values, orbits, states = values[good], orbits[good], states[good]
    μ = [
        floquet_multipliers(m, set_param(p, name, v), o.t, x) for
        (v, o, x) in zip(values, orbits, states)
    ]
    extreme(f) = [f(x[j, :]) for x in states, j in idx]
    low, high, period = extreme(minimum),
    extreme(maximum),
    [o.t[end] - o.t[1] for o in orbits]
    ending = if length(values) > 5
        cycle_end(m, p, name, values, period, orbits[end].t, states[end], folds)
    else
        nothing
    end
    if !isnothing(ending)
        # so close to an infinite period rounding swamps the multipliers, which only go on
        # to 0 or infinity: keep the last good ones
        far = findlast(
            v -> abs(v - values[end]) > 1e-3 * (maximum(values) - minimum(values)), values
        )
        if !isnothing(far)
            μ[(far + 1):end] .= Ref(μ[far])
        end
    end
    events = _cycle_events(values, period, low, high, μ)
    isnothing(ending) || push!(events, CycleEvent(ending..., low[end, :], high[end, :]))
    return CycleBranch(values, period, low, high, [abs(x[1]) for x in μ], events, shrank)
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

"""
    cycle_end(m, p, name, values, period, times, states, folds)

How a branch of limit cycles of `m` ends, if its period grows without bound: `(:snic,
value)`, `(:homoclinic, value)`, or `nothing` if it does not grow (less than three times the
shortest) or fits neither. `values` and `period` are those along the branch, `times` and
`states` (columns) the last cycle, and `folds` the folds of the steady states, `(value,
state)`.

- SNIC: where the last cycle is slowest it passes a fold of the steady states, and the
  period grows like
  1/√distance to the fold.
- Homoclinic: where it is slowest it passes a saddle, and the period grows like
  −log(distance)/λ, with λ the rate of the saddle that
  sets it (the slower of leaving and coming back).
"""
function cycle_end(m::Model, p, name, values, period, times, states, folds)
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
    length(i) >= 4 || return nothing
    for (v, u) in sort(collect(folds); by=f -> abs(f[1] - at))
        near(u) || continue
        all(j -> (values[j] - v) * (at - v) > 0, i) || continue
        d = abs.(values[i] .- v)
        A, wrong = _straight(1 ./ sqrt.(d), period[i])
        A > 0 &&
            wrong < 0.03 &&
            wrong < _straight(log.(d), period[i])[2] &&
            return (:snic, Float64(v))
    end
    u, ok = newton(m, q, slow)
    ok && near(u) || return nothing
    λ = real.(eigvals(jacobian(u, m, q)))
    any(>(0), λ) && any(<(0), λ) || return nothing
    rate = min(minimum(filter(>(0), λ)), -maximum(filter(<(0), λ)))
    # value = end + C exp(-rate * period), so its slope falls off at the same rate
    j = i[2:end]
    slope, wrong = _straight(
        (period[j] .+ period[j .- 1]) ./ 2,
        log.(abs.((values[j] .- values[j .- 1]) ./ (period[j] .- period[j .- 1]))),
    )
    return wrong < 0.1 && 0.7 < -slope / rate < 1.4 ? (:homoclinic, Float64(at)) : nothing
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

# Folds and crossings of the unit circle along a branch of cycles, in order along it
function _cycle_events(values, period, low, high, μ)
    n = length(values)
    n < 2 && return CycleEvent[]
    swing = vec(maximum(high .- low; dims=2))
    # next to the Hopf point the parameter wobbles and a multiplier is close to 1
    tiny = swing .< 0.02 * maximum(swing)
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
    found = Tuple{Float64,CycleEvent}[]
    turns = _turns(values, tiny)
    for i in turns
        near, top = _turning_point(s, values, i, tiny)
        # the cycle there: next to a fold its size changes fast with the parameter
        at_top(size) = [_lagrange(s[near], y, top) for y in eachcol(size[near, :])]
        v = _lagrange(s[near], values[near], top)
        push!(found, (i, CycleEvent(:fold, v, at_top(low), at_top(high))))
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
        # the fold itself
        type == :bp && any(j -> i - 2 <= j <= i + 1, turns) && continue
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
            found,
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
    return last.(sort(found; by=first))
end
