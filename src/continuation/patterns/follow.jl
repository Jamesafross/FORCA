# follow.jl
# A branch of static patterns followed from its onset, round its folds.

const SHRANK = "the pattern shrank back to the uniform state"
const NOT_STARTED = "the pattern could not be followed: "

"""
    PatternBranch

The static patterns of wavenumber `k` that start at a Turing onset
([`follow_pattern`](@ref)): the `onset` value of parameter `name`, the uniform
state there, `points` in order along the branch, `folds` (parameter values
where the branch turns round), `edges` (every value where the uniform state
changes stability, at any wavenumber), `subcritical` (it starts towards the side where
the uniform state is stable), `unstable_above` as in [`Onset`](@ref),
`ended`, why the branch stops, and `warning`, what may be missing because it stopped there
("" if nothing is).
"""
struct PatternBranch
    name::String
    onset::Float64
    k::Float64
    uniform::Vector{Float64}
    unstable_above::Bool
    subcritical::Bool
    edges::Vector{Float64}
    points::Vector{PatternPoint}
    folds::Vector{Float64}
    ended::String
    warning::String
end

"""
    follow_pattern(m, p, name, onset, k, u, range; unstable_above, scale, edges = [onset],
                   n_harmonics = 16, max_steps = 400, max_step = 0.06)

Follow the static patterns of wavenumber `k` that branch off the uniform
state `u` at the Turing onset `name` = `onset`, stepping along the tangent of the branch,
through folds, until `name` leaves `range`, the pattern shrinks back to the uniform state,
or `max_steps`. A branch that leaves `range` is followed up to half its width further, and
kept if it turns round there and comes back: a fold just outside does not hide the patterns
inside. `edges` are the values where the uniform state changes stability (with any mode).
`scale` is a typical distance in `name` (it sets the step size, with `max_step` the longest
step). The number of cosines is doubled until the highest ones are negligible. Growth rates
are not computed here. Returns a [`PatternBranch`](@ref).
"""
function follow_pattern(
    m::Model,
    p::Parameters,
    name,
    onset,
    k::Real,
    u::AbstractVector,
    range;
    unstable_above,
    scale,
    edges=[onset],
    n_harmonics=16,
    max_steps=400,
    max_step=0.06,
)
    H = n_harmonics
    while true
        br, tail = _follow_pattern(
            m,
            p,
            name,
            onset,
            k,
            u,
            minmax(range...),
            H;
            unstable_above,
            scale,
            edges,
            max_steps,
            max_step,
            max_tail=H < 64 ? 1e-6 : Inf,
        )
        if !((tail < 1e-6 || H >= 64))
            H *= 2
            continue
        end
        tail < 1e-6 ||
            @warn "The pattern is not fully resolved with $H harmonics (relative tail $(round(tail, sigdigits = 2)))"
        return br
    end
end

function _follow_pattern(
    m,
    p::Parameters,
    name,
    onset,
    k::Real,
    u::AbstractVector,
    (lo, hi),
    H;
    unstable_above,
    scale,
    edges,
    max_steps,
    max_step=0.06,
    max_tail=Inf,
)
    g = HalfWave(k, H)
    M, n = H + 1, length(u)
    N = M * n
    r = variable_index(m, m.record[1])
    φ = _critical_mode(m, set_param(p, name, onset), u, k)
    abs(φ[r]) > 1e-10 * maximum(abs, φ) ||
        error("The critical mode does not involve $(m.record[1])")
    φ ./= φ[r]                              # record variable has unit amplitude
    var = m.variables[r]                    # and a pattern of size `base` is a large one
    base = var.positive ? abs(u[r]) : max(abs(u[r]), 0.1 * (var.range[2] - var.range[1]))

    # first two points: fix the size of the first cosine of the record variable
    c = zeros(N + 1)
    c[((r - 1) * M + 1):(r * M)] .= g.T[2, :]
    pts = PatternPoint[]
    # tangent at the last point, towards larger patterns
    ż = zeros(N + 1)
    ε = 0.01 * base
    for a in (ε, 2ε)
        U0 = [u[i] + a * φ[i] * g.C[x, 2] for x in 1:M, i in 1:n]
        s = _pattern_newton(m, p, name, g, U0, onset, c, a)
        isnothing(s) && error("No pattern found next to the onset $name = $onset at k = $k")
        push!(pts, PatternPoint(s[2], s[1]))
        ż = s[4]
    end
    subcritical = (pts[2].param < pts[1].param) == unstable_above

    # what each variable counts in a distance along the branch
    swing = max.(abs.(φ), 1e-6) .* base
    w = vcat(repeat(1 ./ swing; inner=M) ./ sqrt(N), 1 / scale)
    folds, ended, t = _walk_patterns!(
        pts,
        m,
        p,
        name,
        g,
        r,
        w,
        normalize(w .* ż),
        (lo, hi);
        smallest=ε / 2,
        max_steps,
        max_step,
        max_tail,
    )
    ended, warning = _how_it_ended(
        name, pts[end].param, sign(t[end]), folds, subcritical, ended, (lo, hi), max_steps
    )
    if !(lo <= pts[end].param <= hi) && ended != SHRANK
        # it did not come back: keep one point outside, so that the branch reaches the edge
        inside = findlast(x -> lo <= x.param <= hi, pts)
        isnothing(inside) || resize!(pts, min(inside + 1, length(pts)))
        filter!(f -> any(x -> x.param == f, pts), folds)
    end
    tail = if ended == "more cosines are needed"
        Inf
    else
        _tail(g, pts[argmax([_amplitude(q.U, r) for q in pts])].U)
    end
    return PatternBranch(
        String(name),
        onset,
        k,
        u,
        unstable_above,
        subcritical,
        collect(Float64, edges),
        pts,
        folds,
        ended,
        warning,
    ),
    tail
end

# Steps along a branch of patterns (pseudo-arclength in coordinates scaled by `w`), from the
# last of `pts` in the unit direction `t`; the new points are added to `pts`. `r` is the
# record variable, and a pattern under `smallest` in it has shrunk to nothing. Returns the
# folds, why it stopped, and the last direction.
function _walk_patterns!(
    pts,
    m,
    p::Parameters,
    name,
    g,
    r,
    w,
    t,
    (lo, hi);
    smallest,
    max_steps,
    max_step,
    max_tail,
)
    M, n = size(pts[1].U)
    N = M * n
    pack(q) = vcat(vec(q.U), q.param)
    # predict the point at distance h from q along its unit tangent t, and correct it with
    # Newton on the plane across t; the new tangent then points the same way along the
    # branch as t
    function arc(q, t, h)
        z = pack(q) .+ h .* t ./ w
        cn = t .* w
        s = if_kernel() do
            return _pattern_newton(
                m, p, name, g, reshape(z[1:N], M, n), z[N + 1], cn, dot(cn, z)
            )
        end
        isnothing(s) && return nothing
        return PatternPoint(s[2], s[1]), s[3], normalize(w .* s[4])
    end
    folds, ended = Float64[], "the step limit"
    far_lo, far_hi = _wider_range(lo, hi)
    h = norm(w .* (pack(pts[2]) .- pack(pts[1])))
    for _ in 1:max_steps
        s = arc(pts[end], t, h)
        # refuse a jump: the new point must continue roughly along t
        if !isnothing(s)
            Δ = w .* (pack(s[1]) .- pack(pts[end]))
            if dot(Δ, t) < 0.8 * norm(Δ)
                s = nothing
            end
        end
        if isnothing(s)
            h /= 2
            if h < 1e-7
                ended = "no further solution"
                break
            end
            continue
        end
        q, its, tq = s
        if t[end] * tq[end] < 0
            # a fold in this step: the parameter stands still along the branch there
            f = _find_fold(x -> arc(pts[end], t, x), t[end], h, tq[end])
            # not located exactly: the farther of the two points around it
            isnothing(f) && _warn_rough_fold(name, pts[end].param, q.param)
            if isnothing(f)
                far = t[end] * (q.param - pts[end].param) > 0 ? q : pts[end]
                f = PatternPoint(far.param, far.U)
            end
            push!(folds, f.param)
            push!(pts, f)
        end
        if g.T[2, :]' * q.U[:, r] < smallest
            ended = SHRANK
            # the parameter stands still at zero size too: the end of the branch, not a fold
            !isempty(folds) &&
                pts[end].param == folds[end] &&
                _amplitude(pts[end].U, r) < 0.02 * maximum(x -> _amplitude(x.U, r), pts) &&
                pop!(folds)
            break
        end
        push!(pts, q)
        t = tq
        if lo <= q.param <= hi && _tail(g, q.U) > max_tail
            ended = "more cosines are needed"
            break
        end
        if !(far_lo <= q.param <= far_hi)
            ended = "the edge"
            break
        end
        if its <= 5
            h = min(1.4h, max_step)
        end
    end
    return folds, ended, t
end

# The null vector of the static k-matrix: the variables of the mode that starts to grow at a
# Turing onset
function _critical_mode(m::Model, p::Parameters, u::AbstractVector, k::Real)
    ψ = homogeneous_inputs(m, u, p)
    A = Matrix{Float64}(m.local_jac_oop(u, ψ, p))
    for (j, inp) in enumerate(m.inputs)
        coupling = m.input_jac_oop(u, ψ, p)[:, j] * m.source_jac_oop(u, p)[j, :]'
        A .+= _static_transfer(inp, p, k) .* coupling
    end
    A .-= Diagonal(Float64.(diffusion_coefficients(m, p)) .* k^2)
    return svd(A).V[:, end]
end

# Half as much again on each side of a range: a branch that leaves it may turn round there and
# come back. A parameter that has a sign keeps it
function _wider_range(lo, hi)
    far_lo, far_hi = lo - (hi - lo) / 2, hi + (hi - lo) / 2
    return (lo >= 0 ? max(far_lo, 0.0) : far_lo), (hi <= 0 ? min(far_hi, 0.0) : far_hi)
end

# Why a branch stopped at parameter value `at`, moving in direction `dir`, in words, and a
# warning if a turn (fold), and with it the stable patterns, may have been missed. A
# subcritical branch is unstable until it turns.
function _how_it_ended(
    name, at, dir, folds, subcritical, stop, (lo, hi), max_steps; what="pattern"
)
    stop in (SHRANK, WAVE_SHRANK, "more cosines are needed") && return stop, ""
    value = @sprintf("%s = %.6g", name, at)
    why = if stop == "the edge"
        ""
    elseif stop == "the step limit"
        "the step limit ($max_steps, --max-steps-pattern) was reached at $value"
    else
        "the solver stopped converging at $value"
    end
    turned = isodd(length(folds)) == subcritical
    if lo <= at <= hi && !isempty(why)
        before = turned ? "" : " before the $what turned round to become stable"
        advice = if stop == "the step limit"
            "Raise --max-steps-pattern."
        else
            "A variable may have reached the edge of its allowed values; try more cosines (--n-harmonics 32) or another range."
        end
        return why, "$why$before, so stable $(what)s beyond it may be missing. $advice"
    end
    ended = "left the range of $name" * (isempty(why) ? "" : "; outside it, $why")
    turned && return ended, ""
    edge = @sprintf("%s = %.6g", name, dir > 0 ? hi : lo)
    beyond = if !isempty(why)
        "Outside the range, $why."
    elseif (dir > 0 ? at > hi + 0.4 * (hi - lo) : at < lo - 0.4 * (hi - lo))
        "No turn was found up to $value either."
    else
        "It was not followed beyond."
    end
    return ended,
    "the $what was still unstable at the edge of the range, $edge, and had not turned round. $beyond Stable $(what)s may be missing: try a wider --range."
end

# The fold in a step of length h: where the tangent's parameter part, `a` at the start and
# `b` at the end, is zero, by false position (Illinois variant). `solve(x)` gives the point
# at distance x and its tangent. Nothing if the fold was not reached (`tol`: the parameter
# part of the unit tangent there).
function _find_fold(solve, a, h, b; tol=1e-6)
    lo, hi, best, left, moved = 0.0, h, nothing, Inf, 0
    for _ in 1:60
        x = (lo * b - hi * a) / (b - a)
        s = solve(x)
        if isnothing(s)
            # no solution just there: try the middle of the stretch once
            x = (lo + hi) / 2
            s = solve(x)
            isnothing(s) && break
        end
        d = s[3][end]
        if abs(d) < left
            best, left = s[1], abs(d)
        end
        (abs(d) < 1e-9 || hi - lo < 1e-9 * h) && break
        if d * a > 0
            lo, a = x, d
            if moved == 1
                b /= 2
            end
            moved = 1
        else
            hi, b = x, d
            if moved == -1
                a /= 2
            end
            moved = -1
        end
    end
    return left < tol ? best : nothing
end

function _warn_rough_fold(name, a, b)
    lo, hi = minmax(a, b)
    @warn @sprintf(
        "A fold between %s = %.8g and %.8g could not be solved for: it is put at one of these values",
        name,
        lo,
        hi
    )
end

# Size of the two highest cosines of a pattern against its largest one: small if it is
# resolved
function _tail(g::HalfWave, U::AbstractMatrix)
    coef = maximum(abs.(g.T * U); dims=2)
    return maximum(coef[(end - 1):end]) / maximum(coef[2:end])
end

# Growth rate of point q of a branch and the error of the grid in it
function _branch_growth(m::Model, p::Parameters, br::PatternBranch, q)
    pq = set_param(p, br.name, q.param)
    field_dimension(m) == 2 && return _stripe_growth(m, pq, br.k, q.U; quick=true)
    r = _pattern_growth_and_error(m, pq, br.k, q.U, 0.0; slide=true)
    return (; r.growth, breaking=r.growth, bending=NaN, r.error)
end

"""
    pattern_stability!(branch, level, p; n_points = 60)

Fill in the growth rates of the patterns on `branch` (at `n_points` of them,
spread along it, and at both sides of every fold) and of the uniform state,
over all wavenumbers of `level`, at the same parameter values.
"""
function pattern_stability!(br::PatternBranch, L::Level, p::Parameters; n_points=60)
    pts = br.points
    v, u = br.onset, br.uniform
    for q in pts                              # uniform state, followed along the branch
        for v2 in Base.range(v, q.param; length=5)[2:end]
            if !isnothing(u)
                u = _follow_state(L, set_param(p, br.name, v2), u)
            end
        end
        v = q.param
        isnothing(u) && break
        q.uniform = u
        q.uniform_growth = maximum(
            pr.growth for pr in values(mode_peaks(L, u, set_param(p, br.name, v)))
        )
    end
    # evenly spread along the parameter and the size of the pattern, whatever the steps were
    r = variable_index(L.model, L.model.record[1])
    spread(x) = max(maximum(x) - minimum(x), 1e-12)
    vs, as = [q.param for q in pts], [_amplitude(q.U, r) for q in pts]
    s = cumsum([0.0; hypot.(diff(vs) ./ spread(vs), diff(as) ./ spread(as))])
    idx = [
        argmin(abs.(s .- x)) for
        x in Base.range(0, s[end]; length=min(n_points, length(pts)))
    ]
    # the points next to each fold too
    for f in br.folds, i in eachindex(pts)
        pts[i].param == f && append!(idx, filter(in(eachindex(pts)), (i - 2):(i + 2)))
    end
    blas = BLAS.get_num_threads()
    BLAS.set_num_threads(1)              # one eigenvalue problem per thread
    Threads.@threads :dynamic for i in unique(idx)
        q = pts[i]
        rates = _branch_growth(L.model, p, br, q)
        q.growth, q.bending = rates.breaking, rates.bending
    end
    BLAS.set_num_threads(blas)
    return br
end

"""
    bistable_ranges(branch)

Intervals `(low, high)` of the parameter where a stable static pattern and
the stable uniform state coexist, after [`pattern_stability!`](@ref). An end at
one of the branch's `edges` or folds is solved for (a warning says where a fold could not
be); any other is accurate to one step along the branch. On a ring, "stable" is for
perturbations of the pattern's own period: longer waves are tested by
[`pattern_growths`](@ref) with `n_wavelengths` > 1.
"""
function bistable_ranges(br::PatternBranch)
    pts = filter(q -> !isnan(q.growth) && !isnan(q.uniform_growth), br.points)
    # a fold is the edge of a stable stretch
    stable(q) = q.growth < 0 || q.param in br.folds
    out = Tuple{Float64,Float64}[]
    for (a, b) in zip(pts[1:(end - 1)], pts[2:end])
        stable(a) && stable(b) && (a.growth < 0 || b.growth < 0) || continue
        ua, ub = a.uniform_growth < 0, b.uniform_growth < 0
        ua || ub || continue
        x, y = a.param, b.param
        if ua != ub       # the uniform state changes stability in between
            i = findfirst(e -> min(x, y) <= e <= max(x, y), br.edges)
            edge = isnothing(i) ? (ua ? x : y) : br.edges[i]
            ua ? (y = edge) : (x = edge)
        end
        x == y || push!(out, minmax(x, y))
    end
    sort!(out)
    merged = Tuple{Float64,Float64}[]
    for r in out
        if !isempty(merged) && r[1] <= merged[end][2]
            merged[end] = (merged[end][1], max(merged[end][2], r[2]))
        else
            push!(merged, r)
        end
    end
    return merged
end

"""
    follow_patterns(m, p, name, onsets, range; edges = Float64[], n_harmonics = 16, max_steps = 400)

Follow the static patterns from every Turing onset in `onsets` ([`Onset`](@ref)s in
parameter `name`) with [`follow_pattern`](@ref). Returns one `(; onset, branch, ends_at,
note)` for each: a branch that shrinks back to the uniform state ends at another of the
onsets, `ends_at`, whose own `branch` is then `nothing`, since it is the same one; `note`
says why there is no branch. In 2D the conduction delays are left out
([`without_delays`](@ref)).
"""
function follow_patterns(
    m::Model,
    p::Parameters,
    name,
    onsets,
    range;
    edges=Float64[],
    n_harmonics=16,
    max_steps=400,
)
    lo, hi = minmax(range...)
    if field_dimension(m) == 2
        p = without_delays(m, p)
    end
    # onset where a branch ended => onset where it started
    covered = Dict{Float64,Float64}()
    return map(onsets) do o
        haskey(covered, o.param) && return (;
            onset=o,
            branch=nothing,
            ends_at=covered[o.param],
            note="the other end of the pattern from $name = $(round(covered[o.param], sigdigits = 6))",
        )
        br = try
            follow_pattern(
                m,
                p,
                name,
                o.param,
                o.k,
                o.state,
                (lo, hi);
                unstable_above=o.unstable_above,
                scale=0.15 * (hi - lo),
                max_step=0.15,
                edges,
                n_harmonics,
                max_steps,
            )
        catch err
            err isa ErrorException || rethrow()
            return (; onset=o, branch=nothing, ends_at=NaN, note=NOT_STARTED * err.msg)
        end
        ends_at = NaN
        others = [q.param for q in onsets if q !== o && isapprox(q.k, o.k; rtol=0.2)]
        if br.ended == SHRANK && !isempty(others)
            ends_at = argmin(v -> abs(v - br.points[end].param), others)
            if abs(ends_at - br.points[end].param) < 0.02 * (hi - lo)
                (covered[ends_at] = o.param)
            else
                (ends_at = NaN)
            end
        end
        return (; onset=o, branch=br, ends_at, note="")
    end
end
