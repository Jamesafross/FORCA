# follow.jl
# One wave found with Newton's method, then followed along a parameter round its folds.

"""
    WavePoint

One travelling wave on a branch: parameter value `param`, `speed` (positive: to the right),
`U`, its core variables over one wavelength (point × variable), `growth`, the largest growth
rate of a perturbation that fits the ring, sliding excluded, and `lock`, that of the
difference between two neighbouring points that feel the same input
([`local_growth`](@ref)). The last two are NaN until worked out.
"""
mutable struct WavePoint
    param::Float64
    speed::Float64
    U::Matrix{Float64}
    growth::Float64
    lock::Float64
end
WavePoint(param, speed, U::AbstractMatrix) = WavePoint(param, speed, U, NaN, NaN)

# Newton for z = [vec(Uc); speed; parameter] with two extra linear conditions:
# `slide`·vec(Uc - U0) = 0 (the wave may not slide along) and c·z = d. Returns (Uc, speed,
# value, iterations, tangent) or nothing; the tangent is scaled to c·ż = 1.
function _wave_newton(
    m::Model,
    p::Parameters,
    name,
    g::WaveGrid,
    sp::WaveSplit,
    U0::AbstractMatrix,
    s,
    v,
    c,
    d;
    max_iter=12,
    tol=1e-10,
)
    M = length(U0)
    slide = vec(_wave_slope(g, U0))
    slide ./= norm(slide)
    Uc = copy(U0)
    F(U, s, v) = vec(_core_residual(m, set_param(p, name, v), g, sp, U, s))
    A = zeros(M + 2, M + 2)
    for it in 1:max_iter
        f = F(Uc, s, v)
        all(isfinite, f) || return nothing
        hs, hv = 1e-6 * (1 + abs(s)), 1e-6 * (1 + abs(v))
        _core_matrix!(view(A, 1:M, 1:M), WaveLinear(m, set_param(p, name, v), g, sp, Uc, s))
        A[1:M, M + 1] .= (F(Uc, s + hs, v) .- F(Uc, s - hs, v)) ./ 2hs
        A[1:M, M + 2] .= (F(Uc, s, v + hv) .- F(Uc, s, v - hv)) ./ 2hv
        A[M + 1, :] .= [slide; 0.0; 0.0]
        A[M + 2, :] .= c
        LU = lu!(A; check=false)
        issuccess(LU) || return nothing
        δ = LU \ [f; dot(slide, vec(Uc) .- vec(U0)); dot(c, [vec(Uc); s; v]) - d]
        all(isfinite, δ) || return nothing
        Uc .-= reshape(view(δ, 1:M), size(Uc))
        s -= δ[M + 1]
        v -= δ[M + 2]
        if maximum(abs, view(δ, 1:M)) <= tol * (1 + maximum(abs, Uc)) &&
            abs(δ[M + 1]) <= tol * (1 + abs(s)) &&
            abs(δ[M + 2]) <= tol * (1 + abs(v))
            all(
                !m.variables[i].positive || minimum(view(Uc, :, a)) > 0 for
                (a, i) in enumerate(sp.core)
            ) || return nothing
            return Uc, s, v, it, LU \ [zeros(M + 1); 1.0]
        end
    end
    return nothing
end

"""
    WaveChange

A change of stability along a branch of waves: at parameter value `param` and `speed`,
`kind` `:unlock` (neighbouring points stop or start to fall into step,
[`local_growth`](@ref)) or `:growth` (a perturbation of the wave's own period starts or
stops growing, with frequency `ω` in the moving frame).
"""
struct WaveChange
    kind::Symbol
    param::Float64
    speed::Float64
    ω::Float64
end

"""
    WaveBranch

Travelling waves of wavenumber `k` along parameter `name` ([`follow_wave`](@ref)): `onset`,
the value where they branch off the uniform state, with frequency `ω` (both NaN for a branch
that was entered in the middle, from a wave), `points` in order along the branch, `folds`
(parameter values where it turns round), `split`, which variables the points hold
([`WaveSplit`](@ref)), `subcritical`, `ended` and `warning` as in [`PatternBranch`](@ref),
and the `changes` of stability ([`WaveChange`](@ref)), found by [`wave_stability!`](@ref) at
the `variables` that unlock.
"""
struct WaveBranch
    name::String
    onset::Float64
    k::Float64
    ω::Float64
    subcritical::Bool
    points::Vector{WavePoint}
    folds::Vector{Float64}
    split::WaveSplit
    ended::String
    warning::String
    changes::Vector{WaveChange}
    variables::Vector{Symbol}
end

"""
All variables (point × variable) over one wavelength of point `q` of a branch of waves, for
the set's parameters `p`.
"""
function wave_profile(m::Model, p::Parameters, br::WaveBranch, q::WavePoint)
    return _wave_fields(
        m,
        set_param(p, br.name, q.param),
        WaveGrid(br.k, size(q.U, 1) ÷ 2),
        br.split,
        q.U,
        q.speed,
    )[1]
end

# The same periodic functions on 2H + 1 points
function _resample(U::AbstractMatrix, H)
    N, c = size(U, 1), FFTW.rfft(U, 1)
    out = zeros(ComplexF64, H + 1, size(U, 2))
    n = min(H + 1, (N + 1) ÷ 2)
    out[1:n, :] .= c[1:n, :] .* ((2H + 1) / N)
    return FFTW.irfft(out, 2H + 1, 1)
end

# Size of the two highest harmonics of a wave against the largest one, for the worst
# variable
function _wave_tail(U::AbstractMatrix)
    c = abs.(FFTW.rfft(U, 1))
    return maximum(
        maximum(c[(end - 1):end, i]) / max(maximum(c[2:end, i]), 1e-3 * c[1, i]) for
        i in axes(U, 2)
    )
end
# Complex size of the first harmonic
_harmonic(y) = 2FFTW.rfft(y)[2] / length(y)

const WAVE_SHRANK = "the wave shrank back to the uniform state"
const WAVE_TAIL = 1e-5       # a wave is resolved when its highest harmonics are this small

# What every step along a branch needs: `size`, a typical swing of each core variable,
# `speed` a typical speed and `scale` a typical distance in the parameter, for measuring
# distances along the branch; `rec`, the core variable that is recorded
struct WaveWalk{P}
    m::Model
    p::P
    name::String
    k::Float64
    sp::WaveSplit
    size::Vector{Float64}
    speed::Float64
    scale::Float64
    rec::Int
end
_pack(q::WavePoint) = vcat(vec(q.U), q.speed, q.param)
function _weights(W::WaveWalk, N)
    n = N * length(W.size)
    return vcat(repeat(1 ./ W.size; inner=N) ./ sqrt(n), 1 / W.speed, 1 / W.scale)
end
_grid_of(W::WaveWalk, U::AbstractMatrix) = WaveGrid(W.k, size(U, 1) ÷ 2)

# The wave at a given parameter value from a guess, or nothing; with its unit tangent
# towards larger values
function _wave_at(W::WaveWalk, U::AbstractMatrix, speed, value)
    c = [zeros(length(U) + 1); 1.0]
    s = _wave_newton(W.m, W.p, W.name, _grid_of(W, U), W.sp, U, speed, value, c, value)
    return if isnothing(s)
        nothing
    else
        (WavePoint(s[3], s[2], s[1]), normalize(_weights(W, size(U, 1)) .* s[5]))
    end
end

# The point at distance h from q along its unit tangent t, corrected on the plane across t,
# the number of Newton steps and the new tangent
function _wave_arc(W::WaveWalk, q::WavePoint, t, h)
    w, n = _weights(W, size(q.U, 1)), length(q.U)
    z = _pack(q) .+ h .* t ./ w
    c = t .* w
    s = if_kernel() do
        return _wave_newton(
            W.m,
            W.p,
            W.name,
            _grid_of(W, q.U),
            W.sp,
            reshape(z[1:n], size(q.U)),
            z[n + 1],
            z[n + 2],
            c,
            dot(c, z),
        )
    end
    return if isnothing(s)
        nothing
    else
        (WavePoint(s[3], s[2], s[1]), s[4], normalize(w .* s[5]))
    end
end

# The wave q on more points, and the direction t of the branch there
function _finer(W::WaveWalk, q::WavePoint, t, H)
    n, nc = length(q.U), size(q.U, 2)
    U = _resample(q.U, H)
    # fails right at a fold, where the interpolated wave has to do
    exact = _wave_at(W, U, q.speed, q.param)
    r = isnothing(exact) ? WavePoint(q.param, q.speed, U) : exact[1]
    ż = t ./ _weights(W, size(q.U, 1))
    return r,
    normalize(
        _weights(W, 2H + 1) .*
        vcat(vec(_resample(reshape(ż[1:n], :, nc), H)), ż[(n + 1):(n + 2)]),
    )
end

# Steps along the branch from q in direction t. Returns the points after q, the folds, why
# it stopped, the last direction in the parameter and the value where the harmonics ran out
# (NaN if never).
function _walk_waves(
    W::WaveWalk, q::WavePoint, t, h, (lo, hi); smallest, max_harmonics, max_steps, max_step
)
    pts, folds, ended, unresolved = [q], Float64[], "the step limit", NaN
    largest = abs(_harmonic(q.U[:, W.rec]))
    far_lo, far_hi = _wider_range(lo, hi)
    for _ in 1:max_steps
        H = size(pts[end].U, 1) ÷ 2
        if _wave_tail(pts[end].U) > WAVE_TAIL
            if H < max_harmonics
                pts[end], t = _finer(W, pts[end], t, min(max_harmonics, ceil(Int, 1.5H)))
                continue
            end
            if isnan(unresolved)
                unresolved = pts[end].param
            end
        end
        s = _wave_arc(W, pts[end], t, h)
        # refuse a jump: the new point must continue roughly along t
        if !isnothing(s)
            Δ = _weights(W, 2H + 1) .* (_pack(s[1]) .- _pack(pts[end]))
            if dot(Δ, t) < 0.8 * norm(Δ)
                s = nothing
            end
        end
        if !isnothing(s) && ((lo > 0 && s[1].param <= 0) || (hi < 0 && s[1].param >= 0))
            if !(lo <= pts[end].param <= hi)
                ended = "the edge"
                break
            end
            # reach the edge of the range first, in smaller steps
            s = nothing
        end
        if isnothing(s)
            h /= 2
            if h < 1e-6
                ended = "no further solution"
                break
            end
            continue
        end
        next, its, tn = s
        before, after = _harmonic(pts[end].U[:, W.rec]), _harmonic(next.U[:, W.rec])
        if t[end] * tn[end] < 0
            from = (pts[end], t)
            f = _find_fold(x -> _wave_arc(W, from..., x), t[end], h, tn[end])
            if isnothing(f)
                _warn_rough_fold(W.name, pts[end].param, next.param)
                f = t[end] * (next.param - pts[end].param) > 0 ? next : pts[end]
            end
            push!(folds, f.param)
            push!(pts, WavePoint(f.param, f.speed, f.U))
        end
        # shrunk to nothing, or through nothing to the same wave half a wavelength further
        # on
        if abs(after) < smallest || real(conj(before) * after) < 0
            ended = WAVE_SHRANK
            # the parameter stands still at zero size too: the end of the branch, not a fold
            !isempty(folds) &&
                pts[end].param == folds[end] &&
                abs(before) < 0.1largest &&
                pop!(folds)
            break
        end
        push!(pts, next)
        largest = max(largest, abs(after))
        t = tn
        if !(far_lo <= next.param <= far_hi)
            ended = "the edge"
            break
        end
        if its <= 5
            h = min(1.4h, max_step)
        end
    end
    return pts[2:end], folds, ended, sign(t[end]), unresolved
end

# Leave out what lies outside the range at the end of a walk, apart from one point, so that
# the branch reaches the edge
function _trim_walk!(W::WaveWalk, pts, folds, (lo, hi), ended)
    (isempty(pts) || lo <= pts[end].param <= hi || ended == WAVE_SHRANK) && return nothing
    inside = findlast(x -> lo <= x.param <= hi, pts)
    resize!(pts, min(something(inside, 0) + 1, length(pts)))
    filter!(f -> any(x -> x.param == f, pts), folds)
    # in a PDE that point is put on the edge itself: beyond it a diffusion coefficient can
    # be close to 0, where growth rates need very many harmonics
    if isempty(W.m.inputs) && !isempty(pts) && !(lo <= pts[end].param <= hi)
        exact = _wave_at(W, pts[end].U, pts[end].speed, clamp(pts[end].param, lo, hi))
        if !isnothing(exact)
            pts[end] = exact[1]
        end
    end
    return nothing
end

function _unresolved_text(name, value, H)
    return if isnan(value)
        ""
    else
        @sprintf(
            "from %s = %.6g on the wave has peaks too sharp for %d harmonics, so it is approximate there (--max-harmonics)",
            name,
            value,
            H
        )
    end
end

function _check_wave_model(m::Model)
    is_spatial(m) || error(
        "Travelling waves need a model in space: a neural field (field.inputs) or a PDE (diffusion, laplacian, dx)",
    )
    m.advection[2] && error("Travelling waves are followed in 1D only: the model uses dy")
    field_dimension(m) == 1 ||
        error("Travelling waves are followed on a ring (1D) only: leave out --2d")
    return has_delays(m) &&
           error("Travelling waves of a model with delays x(t - tau) are not supported")
end
function _recorded_core(m::Model, sp::WaveSplit)
    r = variable_index(m, m.record[1])
    a = findfirst(==(r), sp.core)
    isnothing(a) && error(
        "$(m.record[1]) only filters other variables: put another variable first in the model's `record`",
    )
    return r, a
end

"""
    follow_wave(m, p, name, onset, k, ω, u, range; unstable_above, scale, n_harmonics = 16, max_harmonics = 200,
                max_steps = 400, max_step = 0.15)

Follow the travelling waves of wavenumber `k` that branch off the uniform state `u` at the
Turing–Hopf onset `name` = `onset`, where the mode of that wavenumber has frequency `ω`:
shape and speed along the branch, round folds, until `name` leaves `range`, the wave shrinks
back to the uniform state or `max_steps`. As in [`follow_pattern`](@ref), a branch that
leaves `range` is followed a little further in case it comes back. The number of harmonics
is raised along the way, up to `max_harmonics`, when the highest ones are no longer
negligible. The waves run to the right; those that run to the left are their mirror images.
With advection the two differ, and the one that starts at the onset is followed, with
speed < 0 if it runs to the left.
Stability: [`wave_stability!`](@ref). Returns a [`WaveBranch`](@ref).
"""
function follow_wave(
    m::Model,
    p::Parameters,
    name,
    onset,
    k::Real,
    ω,
    u::AbstractVector,
    range;
    unstable_above,
    scale,
    n_harmonics=16,
    max_harmonics=200,
    max_steps=400,
    max_step=0.15,
)
    _check_wave_model(m)
    lo, hi = Float64.(minmax(range...))
    sp = WaveSplit(m, p)
    r, rec = _recorded_core(m, sp)
    λ, φ = _onset_mode(u, m, set_param(p, name, onset), k, ω)
    # Re φ e^{i(kx - ωt)}: to the right
    speed = ω / k
    if has_advection(m)
        speed = -imag(λ) / k
    elseif imag(λ) > 0
        φ = conj.(φ)
    end
    abs(φ[r]) > 1e-10 * maximum(abs, φ) ||
        error("the critical mode does not involve $(m.record[1])")
    φ = φ[sp.core] ./ φ[r]
    var = m.variables[r]
    base = var.positive ? abs(u[r]) : max(abs(u[r]), 0.1 * (var.range[2] - var.range[1]))
    W = WaveWalk(
        m,
        p,
        String(name),
        Float64(k),
        sp,
        max.(abs.(φ), 1e-6) .* base,
        abs(speed),
        Float64(scale),
        rec,
    )

    # first two points: the size of the first harmonic of the recorded variable is given
    g = WaveGrid(k, n_harmonics)
    N, nc = n_points(g), length(sp.core)
    pts, ż = WavePoint[], Float64[]
    ε = 0.01 * base
    for a in (ε, 2ε)
        c = zeros(N * nc + 2)
        c[((rec - 1) * N + 1):(rec * N)] .= cos.(k .* g.ξ) .* 2 ./ N
        U0 = [u[i] + a * real(φ[b] * cis(k * ξ)) for ξ in g.ξ, (b, i) in enumerate(sp.core)]
        s = _wave_newton(m, p, name, g, sp, U0, speed, onset, c, a)
        isnothing(s) && error("no wave found next to the onset $name = $onset at k = $k")
        push!(pts, WavePoint(s[3], s[2], s[1]))
        ż = s[5]
    end
    subcritical = (pts[2].param < pts[1].param) == unstable_above
    w = _weights(W, N)
    more, folds, stop, dir, unresolved = _walk_waves(
        W,
        pts[2],
        normalize(w .* ż),
        norm(w .* (_pack(pts[2]) .- _pack(pts[1]))),
        (lo, hi);
        smallest=ε / 2,
        max_harmonics,
        max_steps,
        max_step,
    )
    append!(pts, more)
    ended, warning = _how_it_ended(
        name,
        pts[end].param,
        dir,
        folds,
        subcritical,
        stop,
        (lo, hi),
        max_steps;
        what="wave",
    )
    _trim_walk!(W, pts, folds, (lo, hi), stop)
    warning = join(
        filter(!isempty, [_unresolved_text(name, unresolved, max_harmonics), warning]), ". "
    )
    return WaveBranch(
        String(name),
        onset,
        k,
        ω,
        subcritical,
        pts,
        folds,
        sp,
        ended,
        warning,
        WaveChange[],
        Symbol[],
    )
end

"""
    follow_wave(m, p, name, k, U, speed, range; scale, ...)

The same from a wave that is known roughly, such as the end of a simulation
([`simulated_wave`](@ref)): `U` (point × variable, over one wavelength) running to the right
at `speed`, at the parameters `p`. The branch is followed both ways from there.
"""
function follow_wave(
    m::Model,
    p::Parameters,
    name,
    k::Real,
    U::AbstractMatrix,
    speed,
    range;
    scale,
    n_harmonics=32,
    max_harmonics=200,
    max_steps=400,
    max_step=0.15,
)
    _check_wave_model(m)
    lo, hi = Float64.(minmax(range...))
    sp = WaveSplit(m, p)
    _, rec = _recorded_core(m, sp)
    Uc = U[:, sp.core]
    swing = [(maximum(y) - minimum(y)) / 2 for y in eachcol(Uc)]
    W = WaveWalk(
        m,
        p,
        String(name),
        Float64(k),
        sp,
        max.(swing, 1e-6 * maximum(swing)),
        abs(Float64(speed)),
        Float64(scale),
        rec,
    )
    v = Float64(getproperty(p, Symbol(name)))
    start, H = nothing, n_harmonics
    while isnothing(start)
        start = _wave_at(W, _resample(Uc, H), speed, v)
        isnothing(start) || break
        H >= max_harmonics &&
            error("Newton's method does not find a wave of fixed shape near the given one")
        H = min(max_harmonics, 2H)
    end
    q, t = start
    q, t = if _wave_tail(q.U) > WAVE_TAIL && H < max_harmonics
        _finer(W, q, t, min(max_harmonics, 2H))
    else
        (q, t)
    end
    smallest = 0.01 * abs(_harmonic(q.U[:, rec]))
    walks = [
        _walk_waves(
            W, q, dir .* t, 0.02, (lo, hi); smallest, max_harmonics, max_steps, max_step
        ) for dir in (-1, 1)
    ]
    texts, warnings = String[], String[]
    for (pts, folds, stop, dir, unresolved) in walks
        # which side is stable is not known here, so no missed turn is reported: `isodd`
        # says that it has turned
        ended, warning = _how_it_ended(
            name,
            isempty(pts) ? v : pts[end].param,
            dir,
            folds,
            isodd(length(folds)),
            stop,
            (lo, hi),
            max_steps;
            what="wave",
        )
        _trim_walk!(W, pts, folds, (lo, hi), stop)
        push!(texts, ended)
        append!(
            warnings,
            filter(!isempty, [_unresolved_text(name, unresolved, max_harmonics), warning]),
        )
    end
    pts = [reverse(walks[1][1]); q; walks[2][1]]
    return WaveBranch(
        String(name),
        NaN,
        k,
        NaN,
        false,
        pts,
        [reverse(walks[1][2]); walks[2][2]],
        sp,
        join(unique(texts), "; the other way, "),
        join(unique(warnings), ". "),
        WaveChange[],
        Symbol[],
    )
end

# Add the waves at exactly the parameter value v to a branch, wherever it passes that value
function _add_waves_at!(br::WaveBranch, m::Model, p::Parameters, v)
    for i in (length(br.points) - 1):-1:1
        a, b = br.points[i], br.points[i + 1]
        (a.param - v) * (b.param - v) < 0 || continue
        H = max(size(a.U, 1), size(b.U, 1)) ÷ 2
        x = (v - a.param) / (b.param - a.param)
        U = (1 - x) .* _resample(a.U, H) .+ x .* _resample(b.U, H)
        speed = (1 - x) * a.speed + x * b.speed
        s = _branch_wave_at(br, m, p, U, speed, v)
        # close to a fold Newton may find the other wave of the pair
        isnothing(s) ||
            abs(s[2] - speed) > abs(a.speed - b.speed) + 1e-6abs(speed) ||
            insert!(br.points, i + 1, WavePoint(s[3], s[2], s[1]))
    end
    return br
end

# The wave of a branch at exactly the parameter value v, from a guess (U, speed) near it: as
# _wave_newton, or nothing
function _branch_wave_at(
    br::WaveBranch, m::Model, p::Parameters, U::AbstractMatrix, speed, v
)
    g = WaveGrid(br.k, size(U, 1) ÷ 2)
    return _wave_newton(
        m, p, br.name, g, br.split, U, speed, v, [zeros(length(U) + 1); 1.0], v
    )
end

# Eigenvalue nearest to iω of the uniform state at wavenumber k, and its variables
function _onset_mode(u::AbstractVector, m::Model, p::Parameters, k::Real, ω)
    E = eigen(field_matrix(u, m, p, k))
    # with advection the mode at e^{ikx} may turn either way
    off(λ) = abs(λ - im * ω)
    i = argmin(
        has_advection(m) ? min.(off.(E.values), off.(conj.(E.values))) : off.(E.values)
    )
    return E.values[i], E.vectors[1:n_variables(m), i]
end
