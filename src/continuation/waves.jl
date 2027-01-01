# waves.jl
# Travelling waves of fixed shape and speed, followed along a parameter round
# their folds, and their stability (forca continue wave).
#
# A wave u(x, t) = U(x - st) of wavenumber k is a steady state in the frame
# that moves with it, so nothing is simulated: shape and speed are solved for
# together with Newton's method,
#
#   0 = s U'(ξ) + f(U(ξ), ψ(ξ)),   ψ_j = w_j ⊗ s_j(U)   (delays included).
#
# Harmonic e^{ihkξ} of the wave is e^{ihk(x - st)} in the laboratory, a
# perturbation with growth rate λ = -ihks, so the input it gives is exactly
# Ŵ_j(hk, -ihks) times that of the source: conduction delays cost nothing and
# are not approximated. Sliding the wave along is a freedom, removed by one
# condition (the phase condition), which is what fixes the speed.
#
# Many equations of a field model are linear with constant coefficients (the
# synaptic filters). They are solved harmonic by harmonic beforehand, so
# Newton only has the other variables, the `core`, left: 4 of the 12 of the model gap-ii.

"""
    WaveGrid(k, H)

One wavelength of a wave of wavenumber `k`, resolved with harmonics up to `H`: 2H + 1 points
`ξ`.
"""
struct WaveGrid
    k::Float64
    H::Int
    ξ::Vector{Float64}
end
WaveGrid(k, H) = WaveGrid(Float64(k), H, collect(0:2H) .* (2π / k / (2H + 1)))
n_points(g::WaveGrid) = 2g.H + 1

# Derivative along ξ of every column
function _wave_slope(g::WaveGrid, U)
    return FFTW.irfft(im * g.k .* (0:g.H) .* FFTW.rfft(U, 1), n_points(g), 1)
end

"""
    WaveSplit(m, p)

Which variables of `m` have linear equations with constant coefficients and are no source of
a field input (`linear`), and which have not (`core`).
"""
struct WaveSplit
    core::Vector{Int}
    linear::Vector{Int}
end
function WaveSplit(m::Model, p)
    n, ni = n_variables(m), length(m.inputs)
    # a PDE: its stability is an ordinary eigenvalue problem in all variables
    ni == 0 && return WaveSplit(collect(1:n), Int[])
    rng = Random.MersenneTwister(1)
    # the Jacobian at a few random points: a row that never changes is a linear equation
    looks = map(1:16) do _
        u = [v.range[1] + rand(rng) * (v.range[2] - v.range[1]) for v in m.variables]
        ψ = 10 .* (2 .* rand(rng, ni) .- 1)
        return hcat(m.local_jac_oop(u, ψ, p), m.input_jac_oop(u, ψ, p)[:, 1:ni]),
        m.source_jac_oop(u, p)
    end
    same(i) =
        all(J -> isapprox(J[1][i, :], looks[1][1][i, :]; rtol=1e-12, atol=1e-12), looks)
    source(i) = any(J -> any(!iszero, J[2][1:ni, i]), looks)
    linear = [i for i in 1:n if same(i) && !source(i)]
    A = Matrix{Float64}(looks[1][1][linear, linear])
    # they must have one steady state of their own
    if !(isempty(linear) || cond(A) < 1e10)
        linear = Int[]
    end
    return WaveSplit(setdiff(1:n, linear), linear)
end

# Transfer of input j for something that grows like e^{λt}
function _wave_transfer(inp::FieldInput, p, k, λ)
    return evaluate_transfer(
        kernel_transfer(inp.kernel, getproperty(p, inp.scale), input_speed(inp, p), k), λ
    )
end

# For each harmonic h of `hs`, the matrix from [core variables; sources] to [linear
# variables; inputs] in the frame of a wave of speed s, for something that grows like e^{μt
# + iqξ} there (the wave itself: μ = q = 0). `coupled = false` leaves the inputs out.
function _wave_response(
    m::Model, p, g::WaveGrid, sp::WaveSplit, s, hs; μ=0.0, q=0.0, coupled=true
)
    ni, nl, nc = length(m.inputs), length(sp.linear), length(sp.core)
    zero_u, zero_ψ = zeros(n_variables(m)), zeros(max(ni, 1))
    J, B = m.local_jac_oop(zero_u, zero_ψ, p), m.input_jac_oop(zero_u, zero_ψ, p)
    A, C, Bl = J[sp.linear, sp.linear], J[sp.linear, sp.core], B[sp.linear, 1:ni]
    D = Float64.(diffusion_coefficients(m, p))[sp.linear]
    G = zeros(ComplexF64, nl + ni, nc + ni, length(hs))
    for (i, h) in enumerate(hs)
        κ = h * g.k + q
        λ = μ - im * κ * s                             # in the laboratory
        W = if coupled
            ComplexF64[_wave_transfer(inp, p, abs(κ), λ) for inp in m.inputs]
        else
            zeros(ComplexF64, ni)
        end
        if nl > 0
            R = inv(λ * I - A + Diagonal(D .* κ^2))
            G[1:nl, 1:nc, i] .= R * C
            G[1:nl, (nc + 1):end, i] .= R * (Bl .* transpose(W))
        end
        for j in 1:ni
            G[nl + j, nc + j, i] = W[j]
        end
    end
    return G
end

# The constant part of the linear variables: their steady state without input
function _wave_constant(m::Model, p, sp::WaveSplit)
    isempty(sp.linear) && return Float64[]
    u, ψ, f = zeros(n_variables(m)), zeros(max(length(m.inputs), 1)), zeros(n_variables(m))
    m.local_rhs_iip(f, u, ψ, p)
    return -(m.local_jac_oop(u, ψ, p)[sp.linear, sp.linear] \ f[sp.linear])
end

# All variables (point × variable) and inputs of a wave from its core variables
function _wave_fields(m::Model, p, g::WaveGrid, sp::WaveSplit, Uc, s)
    N, ni, nl = n_points(g), length(m.inputs), length(sp.linear)
    ni == 0 && return Uc, zeros(N, 1)
    G = _wave_response(m, p, g, sp, s, 0:g.H)
    U = zeros(N, n_variables(m))
    U[:, sp.core] .= Uc
    X = hcat(Uc, _wave_sources(m, p, U))
    X̂ = FFTW.rfft(X, 1)
    Ŷ = zeros(ComplexF64, g.H + 1, nl + ni)
    for h in 1:(g.H + 1)
        Ŷ[h, :] .= view(G, :, :, h) * view(X̂, h, :)
    end
    Y = FFTW.irfft(Ŷ, N, 1)
    U[:, sp.linear] .= Y[:, 1:nl] .+ _wave_constant(m, p, sp)'
    return U, Y[:, (nl + 1):end]
end
function _wave_sources(m::Model, p, U)
    return reduce(
        vcat,
        (permutedims(m.source_oop(U[x, :], p)[1:length(m.inputs)]) for x in axes(U, 1)),
    )
end

"""
    wave_residual(m, p, g::WaveGrid, U, s)

How far `U` (point × variable) moving at speed `s` is from a wave of model `m`: s U' + f(U,
ψ), the same shape as `U`.
"""
function wave_residual(m::Model, p, g::WaveGrid, U, s)
    isempty(m.inputs) && return _wave_local(m, p, g, U, zeros(size(U, 1), 1), s)
    Ŝ = FFTW.rfft(_wave_sources(m, p, U), 1)
    for (j, inp) in enumerate(m.inputs), h in 0:g.H
        Ŝ[h + 1, j] *= _wave_transfer(inp, p, h * g.k, -im * h * g.k * s)
    end
    return _wave_local(m, p, g, U, FFTW.irfft(Ŝ, n_points(g), 1), s)
end
function _wave_local(m::Model, p, g::WaveGrid, U, P, s)
    F = s .* _wave_slope(g, U)
    du = zeros(size(U, 2))
    for x in axes(U, 1)
        m.local_rhs_iip(du, U[x, :], P[x, :], p)
        F[x, :] .+= du
    end
    for (i, D) in enumerate(diffusion_coefficients(m, p))
        if !iszero(D)
            F[:, i] .+= D .* _wave_slope(g, _wave_slope(g, U[:, i:i]))[:, 1]
        end
    end
    return F
end

# Residual of the core variables alone, the linear ones being solved for exactly
function _core_residual(m::Model, p, g::WaveGrid, sp::WaveSplit, Uc, s)
    U, P = _wave_fields(m, p, g, sp, Uc, s)
    return _wave_local(m, p, g, U, P, s)[:, sp.core]
end

# Matrix of a convolution on the grid, from its coefficients at the harmonics 0…H, -H…-1
# (their order in an FFT)
function _circulant!(K::Matrix{T}, c) where {T}
    N = length(c)
    w = FFTW.ifft(c)
    @inbounds for y in 1:N, x in 1:N
        K[x, y] = T <: Real ? real(w[mod(x - y, N) + 1]) : w[mod(x - y, N) + 1]
    end
    return K
end
_wave_harmonics(g::WaveGrid) = [0:g.H; (-g.H):-1]

"""
    WaveLinear(m, p, g, sp, Uc, s)

The wave with core variables `Uc` and speed `s`, and the matrices of the model's functions
at each of its points.
"""
struct WaveLinear{P}
    m::Model
    p::P
    g::WaveGrid
    sp::WaveSplit
    s::Float64
    Js::Vector{Matrix{Float64}}
    Bs::Vector{Matrix{Float64}}
    Ss::Vector{Matrix{Float64}}
end
function WaveLinear(m::Model, p, g::WaveGrid, sp::WaveSplit, Uc, s)
    U, P = _wave_fields(m, p, g, sp, Uc, s)
    pts = 1:n_points(g)
    Js = _matrices(x -> m.local_jac_oop(U[x, :], P[x, :], p), pts)
    isempty(m.inputs) &&
        return WaveLinear(m, p, g, sp, Float64(s), Js, Matrix{Float64}[], Matrix{Float64}[])
    return WaveLinear(
        m,
        p,
        g,
        sp,
        Float64(s),
        Js,
        _matrices(x -> m.input_jac_oop(U[x, :], P[x, :], p), pts),
        _matrices(x -> m.source_jac_oop(U[x, :], p), pts),
    )
end

# The linearised equations of the core variables for perturbations e^{μt + iqξ} w(ξ), w of
# the wave's period, written into J: a matrix M(μ, q) with M w = 0 for an eigenvalue μ. With
# μ = q = 0 it is the Jacobian of `_core_residual`.
function _core_matrix!(
    J::AbstractMatrix{T}, L::WaveLinear; μ=0.0, q=0.0, coupled=true
) where {T}
    g, sp, m = L.g, L.sp, L.m
    N, ni, nl, nc = n_points(g), length(m.inputs), length(sp.linear), length(sp.core)
    hs = _wave_harmonics(g)
    rows(a) = ((a - 1) * N + 1):(a * N)
    fill!(J, 0)
    D = Float64.(diffusion_coefficients(m, L.p))
    slopes = im .* (g.k .* hs .+ q)
    K = zeros(T, N, N)
    for (a, i) in enumerate(sp.core)
        J[rows(a), rows(a)] .+= _circulant!(K, L.s .* slopes .+ D[i] .* slopes .^ 2 .- μ)
        for (b, l) in enumerate(sp.core), x in 1:N
            J[(a - 1) * N + x, (b - 1) * N + x] += L.Js[x][i, l]
        end
    end
    nl + ni == 0 && return J
    # through the linear variables and the inputs: out(x) · convolution · in(y)
    G = _wave_response(m, L.p, g, sp, L.s, hs; μ, q, coupled)
    out(i, e) = e <= nl ? [A[i, sp.linear[e]] for A in L.Js] : [B[i, e - nl] for B in L.Bs]
    for e in 1:(nl + ni)
        outs = [out(i, e) for i in sp.core]
        any(o -> any(!iszero, o), outs) || continue
        for r in 1:(nc + ni)
            any(!iszero, view(G, e, r, :)) || continue
            _circulant!(K, view(G, e, r, :))
            for (b, l) in enumerate(sp.core)
                into = r <= nc ? fill(Float64(r == b), N) : [S[r - nc, l] for S in L.Ss]
                any(!iszero, into) || continue
                for (a, o) in enumerate(outs)
                    any(!iszero, o) && _add_product!(view(J, rows(a), rows(b)), o, K, into)
                end
            end
        end
    end
    return J
end
function _add_product!(J, o::Vector{Float64}, K::Matrix, into::Vector{Float64})
    @inbounds for y in eachindex(into)
        iszero(into[y]) && continue
        for x in eachindex(o)
            J[x, y] += o[x] * K[x, y] * into[y]
        end
    end
end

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
WavePoint(param, speed, U) = WavePoint(param, speed, U, NaN, NaN)

# Newton for z = [vec(Uc); speed; parameter] with two extra linear conditions:
# `slide`·vec(Uc - U0) = 0 (the wave may not slide along) and c·z = d. Returns (Uc, speed,
# value, iterations, tangent) or nothing; the tangent is scaled to c·ż = 1.
function _wave_newton(
    m::Model, p, name, g::WaveGrid, sp::WaveSplit, U0, s, v, c, d; max_iter=12, tol=1e-10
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
function wave_profile(m::Model, p, br::WaveBranch, q::WavePoint)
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
function _resample(U, H)
    N, c = size(U, 1), FFTW.rfft(U, 1)
    out = zeros(ComplexF64, H + 1, size(U, 2))
    n = min(H + 1, (N + 1) ÷ 2)
    out[1:n, :] .= c[1:n, :] .* ((2H + 1) / N)
    return FFTW.irfft(out, 2H + 1, 1)
end

# Size of the two highest harmonics of a wave against the largest one, for the worst
# variable
function _wave_tail(U)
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
_grid_of(W::WaveWalk, U) = WaveGrid(W.k, size(U, 1) ÷ 2)

# The wave at a given parameter value from a guess, or nothing; with its unit tangent
# towards larger values
function _wave_at(W::WaveWalk, U, speed, value)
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
    s = _wave_newton(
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
    far_lo, far_hi = lo - (hi - lo) / 2, hi + (hi - lo) / 2
    # a parameter that has a sign keeps it
    if lo >= 0
        far_lo = max(far_lo, 0.0)
    end
    if hi <= 0
        far_hi = min(far_hi, 0.0)
    end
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
            f = _find_fold(
                x -> (
                    a=_wave_arc(W, pts[end], t, x);
                    isnothing(a) ? nothing : (a[1], a[2], a[3])
                ),
                t[end],
                h,
                tn[end],
            )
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
    isempty(m.inputs) &&
        isempty(m.diffusion) &&
        error(
            "Travelling waves need a model in space: a neural field (field.inputs) or a PDE (diffusion)",
        )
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
Stability: [`wave_stability!`](@ref). Returns a [`WaveBranch`](@ref).
"""
function follow_wave(
    m::Model,
    p,
    name,
    onset,
    k,
    ω,
    u,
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
    if imag(λ) > 0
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
        ω / k,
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
        s = _wave_newton(m, p, name, g, sp, U0, ω / k, onset, c, a)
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
    p,
    name,
    k,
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
        Float64(speed),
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
function _add_waves_at!(br::WaveBranch, m::Model, p, v)
    for i in (length(br.points) - 1):-1:1
        a, b = br.points[i], br.points[i + 1]
        (a.param - v) * (b.param - v) < 0 || continue
        H = max(size(a.U, 1), size(b.U, 1)) ÷ 2
        x = (v - a.param) / (b.param - a.param)
        U = (1 - x) .* _resample(a.U, H) .+ x .* _resample(b.U, H)
        speed = (1 - x) * a.speed + x * b.speed
        s = _wave_newton(
            m,
            p,
            br.name,
            WaveGrid(br.k, H),
            br.split,
            U,
            speed,
            v,
            [zeros(length(U) + 1); 1.0],
            v,
        )
        # close to a fold Newton may find the other wave of the pair
        isnothing(s) ||
            abs(s[2] - speed) > abs(a.speed - b.speed) + 1e-6abs(speed) ||
            insert!(br.points, i + 1, WavePoint(s[3], s[2], s[1]))
    end
    return br
end

# Eigenvalue nearest to iω of the uniform state at wavenumber k, and its variables
function _onset_mode(u, m::Model, p, k, ω)
    E = eigen(field_matrix(u, m, p, k))
    i = argmin(abs.(E.values .- im * ω))
    return E.values[i], E.vectors[1:n_variables(m), i]
end

# --------------------------------------------------------------------------
# Stability

"""
    local_growth(L::WaveLinear)

`(growth, variables)`: growth rate of a small difference at a single point while its inputs
stay those of the wave. Two neighbouring points feel almost the same inputs, so below 0 they
fall into step (they are locked to the wave), and above 0 they drift apart: the wave stops
being smooth, whatever the other growth rates say. It is the Floquet exponent of the local
equations driven by the wave that passes, and the growth rate of perturbations of very short
wavelength. `variables` names the core variables of that difference. In a PDE neighbours
feel each other through diffusion, not through inputs, so there is no such rate: `(-Inf,
[])`.
"""
function local_growth(m::Model, p, g::WaveGrid, sp::WaveSplit, Uc, s; n_steps=2048)
    isempty(m.inputs) && return -Inf, Symbol[]
    U, P = _wave_fields(m, p, g, sp, Uc, s)
    # twice as many points as steps: the middles of the steps
    fine(X) = (
        c=FFTW.rfft(X, 1);
        d=zeros(ComplexF64, n_steps + 1, size(X, 2));
        d[1:size(c, 1), :].=c .* (2n_steps / size(X, 1));
        FFTW.irfft(d, 2n_steps, 1)
    )
    n_steps > 2g.H || return local_growth(m, p, g, sp, Uc, s; n_steps=4g.H)
    U, P = fine(U), fine(P)
    keep = if all(iszero, m.local_jac_oop(U[1, :], P[1, :], p)[sp.linear, sp.core])
        sp.core
    else
        (1:n_variables(m))
    end
    # a point sees the wave pass from its front to its back: ξ = -st
    J(i) = (
        x=mod(-i, 2n_steps) + 1;
        Matrix{Float64}(m.local_jac_oop(U[x, :], P[x, :], p)[keep, keep])
    )
    T = 2π / g.k / s
    h, X = T / n_steps, Matrix{Float64}(I, length(keep), length(keep))
    A = J(0)
    for i in 1:n_steps
        B, C = J(2i - 1), J(2i)
        k1 = A * X
        k2 = B * (X .+ h / 2 .* k1)
        k3 = B * (X .+ h / 2 .* k2)
        k4 = C * (X .+ h .* k3)
        X .+= h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
        A = C
    end
    E = eigen(X)
    i = argmax(abs.(E.values))
    v = abs.(E.vectors[:, i])
    return log(abs(E.values[i])) / T,
    [m.variables[keep[j]].name for j in eachindex(keep) if v[j] > 1e-6 * maximum(v)]
end

# D(μ) = det M(μ, q) / det M₀(μ, q), M₀ without the inputs. Its zeros are the growth rates μ
# of perturbations; it has no poles right of the local growth rate, and goes to 1 far up and
# down, because the inputs do not follow fast changes.
struct WaveEvans{P}
    L::WaveLinear{P}
    q::Float64
    # eigenvalues of M₀ where M₀(μ) = M₀(0) - μ
    alone::Union{Nothing,Vector{ComplexF64}}
end
function WaveEvans(L::WaveLinear, q)
    n = length(L.sp.core) * n_points(L.g)
    zero_u, zero_ψ = zeros(n_variables(L.m)), zeros(max(length(L.m.inputs), 1))
    simple = all(iszero, L.m.local_jac_oop(zero_u, zero_ψ, L.p)[L.sp.linear, L.sp.core])
    simple || return WaveEvans(L, Float64(q), nothing)
    M₀ = if q == 0
        _core_matrix!(zeros(n, n), L; coupled=false)
    else
        _core_matrix!(zeros(ComplexF64, n, n), L; q, coupled=false)
    end
    return WaveEvans(L, Float64(q), ComplexF64.(eigvals!(M₀)))
end
function (D::WaveEvans)(μ)
    n = length(D.L.sp.core) * n_points(D.L.g)
    A = _core_matrix!(zeros(ComplexF64, n, n), D.L; μ, q=D.q)
    a, pa = _log_det!(A)
    b, pb = if isnothing(D.alone)
        _log_det!(_core_matrix!(A, D.L; μ, q=D.q, coupled=false))
    else
        (sum(ν -> log(abs(ν - μ)), D.alone), prod(ν -> (ν - μ) / abs(ν - μ), D.alone))
    end
    return exp(a - b) * pa / pb
end
function _log_det!(A)
    F = lu!(A; check=false)
    d, phase = 0.0, complex(1.0)
    for i in axes(A, 1)
        z = F.factors[i, i]
        d += log(abs(z))
        phase *= z / abs(z)
        if F.ipiv[i] != i
            phase = -phase
        end
    end
    return d, phase
end
function _threaded(f, xs)
    out = Vector{ComplexF64}(undef, length(xs))
    blas = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    Threads.@threads :dynamic for i in eachindex(xs)
        out[i] = f(xs[i])
    end
    BLAS.set_num_threads(blas)
    return out
end

"""
    wave_growth(L::WaveLinear, lock; q = 0, δ = 1e-3)

`(growth, ω, unstable)` of the perturbations e^{μt + iqξ} w(ξ) of a wave, w of its own
period: the largest growth rate Re μ found, sliding excluded, with its frequency in the
moving frame, and the number of growth rates above `δ`. `lock` is the wave's
[`local_growth`](@ref); where it is positive that is the answer.

The number is how often D(μ), the determinant of the linearised equations divided by that
without inputs, winds round 0 as μ goes along the line Re μ = δ, which finds them all if the
line is followed closely enough. It is followed in steps, halved where D turns quickly, and
out to where D is close to 1; a warning says if either could not be reached. A growth rate
that is counted but not found is given as `δ`, a lower bound, with ω = NaN. The conduction
delays are exact in D, as in the wave itself.

In a PDE the growth rates are simply the eigenvalues of the linearised equations
([`wave_eigenvalues`](@ref)).
"""
function wave_growth(L::WaveLinear, lock; q=0.0, δ=1e-3)
    if isempty(L.m.inputs)
        μ = wave_eigenvalues(L; q)
        q == 0 && deleteat!(μ, argmin(abs.(μ)))        # sliding
        return (; growth=real(μ[1]), ω=abs(imag(μ[1])), unstable=count(z -> real(z) > δ, μ))
    end
    lock > 0 && return (; growth=lock, ω=NaN, unstable=typemax(Int))
    D = WaveEvans(L, q)
    step = L.s * L.g.k / 4
    line(w) = _threaded(x -> D(complex(δ, x)), w)
    # out to where the inputs no longer follow; the line for q = 0 is its own mirror image
    top = 12step
    ws, ds = Float64[], ComplexF64[]
    side(range) = (append!(ws, range); append!(ds, line(range)))
    side(collect(0.0:step:top))
    while top < 400step && maximum(abs.(ds[(end - 7):end] .- 1)) > 0.05
        side(collect((top + step):step:(top + 16step)))
        top += 16step
    end
    if q != 0
        below = collect((-top):step:(-step))
        ds = [line(below); ds]
        ws = [below; ws]
    end
    far = maximum(abs.(ds[(end - 7):end] .- 1))
    # more points where D turns quickly
    too_wide() = [
        i for i in 1:(length(ws) - 1) if
        abs(angle(ds[i + 1] / ds[i])) > 0.7 || !(1 / 3 < abs(ds[i + 1] / ds[i]) < 3)
    ]
    for _ in 1:20
        wide = too_wide()
        isempty(wide) && break
        mid = [(ws[i] + ws[i + 1]) / 2 for i in wide]
        ws, ds = [ws; mid], [ds; line(mid)]
        order = sortperm(ws)
        ws, ds = ws[order], ds[order]
    end
    turn = sum(angle(ds[i + 1] / ds[i]) for i in 1:(length(ws) - 1)) * (q == 0 ? 2 : 1)
    unstable = round(Int, -turn / 2π)
    if !isempty(too_wide()) || far > 0.5
        @warn "The number of growing perturbations of a wave ($unstable, at q = $q) is not certain: the line on which they are counted could not be followed closely enough" maxlog =
            3
    end
    # the zeros themselves: Newton from the smallest |D| on the line, each one found divided
    # out
    found = q == 0 ? ComplexF64[0] : ComplexF64[]
    low = [
        i for i in eachindex(ws) if (i == 1 || abs(ds[i]) <= abs(ds[i - 1])) &&
            (i == length(ws) || abs(ds[i]) <= abs(ds[i + 1]))
    ]
    starts = [complex(δ, ws[i]) for i in first(sort(low; by=i -> abs(ds[i])), 6)]
    unstable > 0 && append!(
        starts,
        [
            complex(a, w) for a in (0.03, 0.1, 0.3) for
            w in ws[first(sort(low; by=i -> abs(ds[i])), 3)]
        ],
    )
    for μ in starts
        count(z -> real(z) > δ, found) >= unstable > 0 && break
        z = _evans_zero(D, μ, found, step)
        isnothing(z) && continue
        push!(found, z)
        q == 0 && abs(imag(z)) > 1e-7 && push!(found, conj(z))
    end
    q == 0 && popfirst!(found)
    filter!(z -> real(z) > lock, found)
    best = isempty(found) ? complex(lock, NaN) : argmax(real, found)
    # counted, but not found
    if unstable > 0 && real(best) <= δ
        best = complex(δ, NaN)
    end
    return (; growth=real(best), ω=abs(imag(best)), unstable)
end

"""
    wave_eigenvalues(L::WaveLinear; q = 0, ripple = 0)

Growth rates μ of the perturbations e^{μt + iqξ + i ripple y} w(ξ) of a wave of a PDE,
fastest first: all of them, for the grid of `L`. With `ripple` > 0 they also vary along the
crests, in the second direction y of a sheet, where the wave is a row of straight crests:
each variable then loses D ripple² to diffusion along y. Sliding, μ = 0, is one of those
with q = ripple = 0.
"""
function wave_eigenvalues(L::WaveLinear; q=0.0, ripple=0.0)
    isempty(L.m.inputs) ||
        error("wave_eigenvalues is for PDE models; for a neural field see wave_growth")
    N = n_points(L.g)
    n = N * length(L.sp.core)
    M = if q == 0
        _core_matrix!(zeros(n, n), L)
    else
        _core_matrix!(zeros(ComplexF64, n, n), L; q)
    end
    D = Float64.(diffusion_coefficients(L.m, L.p))[L.sp.core]
    for i in 1:n
        M[i, i] -= D[cld(i, N)] * ripple^2
    end
    return sort!(ComplexF64.(eigvals!(M)); by=real, rev=true)
end

function _evans_zero(D, μ, found, step)
    f(z) = D(z) / prod(z - y for y in found; init=complex(1.0))
    h = 1e-5
    for _ in 1:15
        a, b = _threaded(f, [μ + h, μ - h])
        d = (a + b) / 2 / ((a - b) / 2h)
        isfinite(d) || return nothing
        if abs(d) > step
            d *= step / abs(d)
        end
        μ -= d
        abs(d) < 1e-7 && return any(y -> abs(y - μ) < 1e-6, found) ? nothing : μ
    end
    return nothing
end

# Harmonics that the growth rates of a wave of a PDE need: up to where diffusion damps a
# ripple faster than it can grow at any point. With fewer, short ripples that the true wave
# leaves behind go round the grid for ever and look unstable, however well the wave itself
# is resolved.
function _diffusive_harmonics(m::Model, p, br::WaveBranch, U)
    D = filter(>(0), Float64.(diffusion_coefficients(m, p)))
    isempty(D) && return 0
    fastest = maximum(
        maximum(real, eigvals(Matrix{Float64}(m.local_jac_oop(u, [0.0], p)))) for
        u in eachrow(U)
    )
    return ceil(Int, sqrt(max(fastest, 0.0) / minimum(D)) / br.k)
end

# The linearised equations at wave `q` of a branch on as few points as its growth rates
# need: those that hold every harmonic above 3e-4 of the largest one. The wave is solved for
# again on them, so that sliding stays exactly neutral.
function _coarse_linear(m::Model, p, br::WaveBranch, U, speed, value)
    c = abs.(FFTW.rfft(U, 1))
    H =
        maximum(
            something(findlast(>(3e-4 * maximum(c[2:end, i])), c[2:end, i]), 1) for
            i in axes(U, 2)
        ) + 2
    if isempty(m.inputs)
        H = max(H, _diffusive_harmonics(m, set_param(p, br.name, value), br, U))
    end
    if 2H + 1 < size(U, 1) || isempty(m.inputs)
        V, g = _resample(U, H), WaveGrid(br.k, H)
        s = _wave_newton(
            m, p, br.name, g, br.split, V, speed, value, [zeros(length(V) + 1); 1.0], value
        )
        isnothing(s) ||
            return WaveLinear(m, set_param(p, br.name, value), g, br.split, s[1], s[2])
    end
    return WaveLinear(
        m, set_param(p, br.name, value), WaveGrid(br.k, size(U, 1) ÷ 2), br.split, U, speed
    )
end

# The stability of the wave (U, speed) at parameter value v: growth, frequency, local growth
# and the variables of the last
function _wave_rates(m::Model, p, br::WaveBranch, U, speed, v; q=0.0)
    lock, variables = local_growth(
        m, set_param(p, br.name, v), WaveGrid(br.k, size(U, 1) ÷ 2), br.split, U, speed
    )
    r = wave_growth(_coarse_linear(m, p, br, U, speed, v), lock; q)
    return (; r.growth, r.ω, r.unstable, lock, variables)
end

"""
    wave_stability!(branch, m, p; n_points = 40, at = [])

Work out the stability of the waves on `branch`: the local growth rate
([`local_growth`](@ref)) at every point, the growth rate of perturbations of the wave's own
period ([`wave_growth`](@ref)) at `n_points` spread along it, beside every fold and at the
parameter values `at`, and the places where either changes sign (`branch.changes`).
"""
function wave_stability!(br::WaveBranch, m::Model, p; n_points=40, at=Float64[])
    pts = br.points
    isempty(pts) && return br
    params(q) = set_param(p, br.name, q.param)
    locks = Vector{Tuple{Float64,Vector{Symbol}}}(undef, length(pts))
    Threads.@threads :dynamic for i in eachindex(pts)
        locks[i] = local_growth(
            m,
            params(pts[i]),
            WaveGrid(br.k, size(pts[i].U, 1) ÷ 2),
            br.split,
            pts[i].U,
            pts[i].speed,
        )
    end
    foreach((q, l) -> q.lock = l[1], pts, locks)
    rec = findfirst(==(variable_index(m, m.record[1])), br.split.core)
    spread(x) = max(maximum(x) - minimum(x), 1e-12)
    vs, as = [q.param for q in pts], [_amplitude(q.U, rec) for q in pts]
    s = cumsum([0.0; hypot.(diff(vs) ./ spread(vs), diff(as) ./ spread(as))])
    idx = [
        argmin(abs.(s .- x)) for
        x in Base.range(0, s[end]; length=min(n_points, length(pts)))
    ]
    append!(
        idx,
        [i for i in eachindex(pts) if any(v -> isapprox(pts[i].param, v; rtol=1e-9), at)],
    )
    for f in br.folds, i in eachindex(pts)
        pts[i].param == f && append!(idx, filter(in(eachindex(pts)), [i - 1, i + 1]))
    end
    for i in sort(unique(idx))
        q = pts[i]
        q.param in br.folds && continue                # the growth rate is 0 there
        q.growth =
            wave_growth(_coarse_linear(m, p, br, q.U, q.speed, q.param), q.lock).growth
    end
    empty!(br.changes)
    empty!(br.variables)
    # where neighbouring points unlock
    for i in 1:(length(pts) - 1)
        (pts[i].lock > 0) == (pts[i + 1].lock > 0) && continue
        c = _wave_change(
            m,
            p,
            br,
            pts[i],
            pts[i + 1],
            (U, speed, v) -> local_growth(
                m,
                set_param(p, br.name, v),
                WaveGrid(br.k, size(U, 1) ÷ 2),
                br.split,
                U,
                speed,
            )[1],
            pts[i].lock,
            pts[i + 1].lock,
        )
        push!(br.changes, WaveChange(:unlock, c..., NaN))
        union!(br.variables, locks[pts[i].lock > pts[i + 1].lock ? i : i + 1][2])
    end
    # where a smooth perturbation starts to grow, other than at a fold
    known = [i for i in eachindex(pts) if !isnan(pts[i].growth)]
    for (i, j) in zip(known[1:(end - 1)], known[2:end])
        a, b = pts[i], pts[j]
        (a.growth > 0) == (b.growth > 0) && continue
        any(q -> q.param in br.folds, pts[i:j]) && continue
        max(a.lock, b.lock) > 0 && continue            # already unlocked
        ω = NaN
        # the growth rate at a point between the two; keeps the frequency that goes with it
        function growth_at(U, speed, v)
            r = _wave_rates(m, p, br, U, speed, v)
            if !isnan(r.ω)
                ω = r.ω
            end
            return r.growth
        end
        c = _wave_change(m, p, br, a, b, growth_at, a.growth, b.growth)
        push!(br.changes, WaveChange(:growth, c..., ω))
    end
    return br
end

# (parameter value, speed) between the points a and b of a branch where `rate(U, speed,
# value)` is zero, by false position (Illinois variant); by interpolation where Newton does
# not find the waves in between
function _wave_change(m::Model, p, br::WaveBranch, a::WavePoint, b::WavePoint, rate, ra, rb)
    H = max(size(a.U, 1), size(b.U, 1)) ÷ 2
    g = WaveGrid(br.k, H)
    A, B = _resample(a.U, H), _resample(b.U, H)
    mix(x) = (
        (1 - x) .* A .+ x .* B,
        (1 - x) * a.speed + x * b.speed,
        (1 - x) * a.param + x * b.param,
    )
    lo, hi, moved, best = 0.0, 1.0, 0, nothing
    for _ in 1:20
        x = (lo * rb - hi * ra) / (rb - ra)
        U, speed, v = mix(x)
        s = _wave_newton(
            m, p, br.name, g, br.split, U, speed, v, [zeros(length(U) + 1); 1.0], v
        )
        isnothing(s) && return something(best, (v, speed))
        best = (v, s[2])
        r = rate(s[1], s[2], v)
        (abs(r) < 1e-7 || hi - lo < 1e-7) && break
        if (r > 0) == (ra > 0)
            lo, ra = x, r
            if moved == 1
                rb /= 2
            end
            moved = 1
        else
            hi, rb = x, r
            if moved == -1
                ra /= 2
            end
            moved = -1
        end
    end
    return best
end

"""
    simulated_wave(m, p, u, k; t_end = 600, n_x = 128, amplitude = 0.3)

A travelling wave of wavenumber `k` from a simulation on a ring of one wavelength, started
from the uniform state `u` with its mode of that wavenumber added: `(U, speed)`, running to
the right, for [`follow_wave`](@ref). An error if the end of the run is not a wave of fixed
shape.
"""
function simulated_wave(m::Model, p, u, k; t_end=600.0, n_x=128, amplitude=0.3)
    _check_wave_model(m)
    r = variable_index(m, m.record[1])
    λ, v = field_mode(u, m, p, k)
    sc = Dict{String,Any}(
        "k" => k,
        "domain_length" => 2π / k,
        "n_x" => n_x,
        "perturb" => "eigenvector",
        "amplitude" => amplitude * max(abs(u[r]), 1e-3) / max(abs(v[r]), 1e-3),
        "t_end" => t_end,
        "save_every" => 0.05,
        "save_from" => t_end - 40,
    )
    println("Simulating one wavelength for $t_end time units to find the wave")
    res = simulate_field(m, p, FieldSettings([k]), sc; state=u)
    profile(y) = reshape(y[1:(n_x * n_variables(m))], n_x, :)
    phase(y) = angle(FFTW.rfft(profile(y)[:, r])[2])
    # e^{-ikst}: the phase of the first harmonic falls at rate ks
    turns = [
        rem2pi(phase(b) - phase(a), RoundNearest) for
        (a, b) in zip(res.sol.u[1:(end - 1)], res.sol.u[2:end])
    ]
    t = res.sol.t
    speed = -sum(turns) / (t[end] - t[1]) / k
    # the same shape at the start and the end of the window, moved on
    shape(y) = (c=FFTW.rfft(profile(y)[:, r]); c .* cis.(-angle(c[2]) .* (0:(n_x ÷ 2))))
    first_, last_ = shape(res.sol.u[1]), shape(res.sol.u[end])
    amp = norm(last_[2:end])
    amp > 1e-3 * abs(last_[1]) || error(
        "the wave died out in a simulation at the set: choose values where one runs, or --from a Turing–Hopf point",
    )
    drift = norm(first_[2:end] .- last_[2:end]) / amp
    drift < 0.3 && abs(speed) > 1e-6 || error(
        "a simulation at the set does not settle on one wave of fixed shape (it still changes by $(round(100drift, digits = 1)) % in 40 time units); try weaker gaps or another --k",
    )
    U = profile(res.sol.u[end])
    if speed < 0
        U = reverse(U; dims=1)
    end
    # an odd number of points
    c = FFTW.rfft(U, 1)[1:(n_x ÷ 2), :]
    return FFTW.irfft(c .* ((n_x - 1) / n_x), n_x - 1, 1), abs(speed)
end

# --------------------------------------------------------------------------
# forca continue wave

"""
    wave_is_stable(br::WaveBranch)

Which waves of a branch are stable, after [`wave_stability!`](@ref). A point takes the
answer of the nearest one between the same folds whose growth rate is clearly not zero
(above 1e-3 or below -1e-3), since close to an onset or a fold the sign is not reliable. A
fold is the edge of a stable stretch, and so is a place where a smooth disturbance starts to
grow (`br.changes`).
"""
function wave_is_stable(br::WaveBranch)
    pts = br.points
    out = falses(length(pts))
    at_fold = [q.param in br.folds for q in pts]
    # which stretch between folds and changes of stability a point is on
    ends = Int.(at_fold)
    for c in br.changes
        c.kind == :growth || continue
        between = filter(1:(length(pts) - 1)) do i
            lo, hi = minmax(pts[i].param, pts[i + 1].param)
            return lo <= c.param <= hi
        end
        if !isempty(between)
            ends[argmin(i -> abs(pts[i].speed - c.speed), between) + 1] += 1
        end
    end
    piece = cumsum(ends)
    known = [i for (i, q) in enumerate(pts) if !isnan(q.growth) && !at_fold[i]]
    clear = filter(i -> abs(pts[i].growth) >= 1e-3, known)
    for i in eachindex(pts)
        at_fold[i] && continue
        for c in (
            filter(j -> piece[j] == piece[i], clear),
            filter(j -> piece[j] == piece[i], known),
            known,
        )
            isempty(c) && continue
            out[i] = pts[i].lock <= 0 && pts[c[argmin(abs.(c .- i))]].growth < 1e-3
            break
        end
    end
    for i in findall(at_fold)
        out[i] = any(l -> 1 <= l <= length(pts) && out[l], (i - 1, i + 1))
    end
    return out
end

# The wave of a branch nearest to the parameter value v, a stable one if there is any there
function _wave_near(br::WaveBranch, v)
    isempty(br.points) && return nothing
    st = wave_is_stable(br)
    pick(c) = c[argmin([abs(br.points[i].param - v) for i in c])]
    good = findall(st)
    return br.points[isempty(good) ? pick(eachindex(br.points)) : pick(good)]
end

# Smallest and largest value of core variable a over the wave, also between its points
_wave_extrema(q::WavePoint, a) = extrema(_resample(q.U[:, a:a], max(400, size(q.U, 1))))

function _describe_wave(io, br::WaveBranch, m::Model, v0, range)
    nm, r = br.name, findfirst(==(variable_index(m, m.record[1])), br.split.core)
    @printf(
        io,
        "  Travelling wave with wavenumber k = %.6g (wavelength %.4g). ",
        br.k,
        2π / br.k
    )
    println(
        io,
        if isnan(br.onset)
            "Followed both ways from the wave at the set."
        elseif br.subcritical
            "Subcritical: small waves are unstable, so it appears with a jump."
        else
            "Supercritical: it grows gradually from zero."
        end,
    )
    for f in br.folds
        q = br.points[findfirst(q -> q.param == f, br.points)]
        @printf(
            io,
            "  Fold (two waves meet and vanish) at %s = %.10g, speed %.5g\n",
            nm,
            f,
            q.speed
        )
    end
    st = wave_is_stable(br)
    if any(st)
        i = 1
        while i <= length(st)
            if !st[i]
                i += 1
                continue
            end
            j = i
            while j < length(st) && st[j + 1]
                j += 1
            end
            edge(l, n) =
                if 1 <= n <= length(st)
                    _change_between(br, br.points[l].param, br.points[n].param)
                else
                    br.points[l].param
                end
            a, b = clamp.(minmax(edge(i, i - 1), edge(j, j + 1)), range...)
            speeds = extrema(q.speed for q in br.points[i:j])
            i < j && @printf(
                io,
                "  Stable for %s from %.6g to %.6g, speed %.4g to %.4g (tested on a ring of one wavelength).\n",
                nm,
                a,
                b,
                speeds...
            )
            i = j + 1
        end
    else
        println(io, "  No stable wave on this branch.")
    end
    for c in br.changes
        if c.kind == :unlock
            @printf(
                io,
                "  Neighbouring points unlock (%s) at %s = %.6g, speed %.5g: beyond it they no longer fall into step, and the smooth wave is unstable.\n",
                join(br.variables, ", "),
                nm,
                c.param,
                c.speed
            )
        else
            @printf(
                io,
                "  A smooth disturbance starts to grow at %s = %.6g, speed %.5g%s.\n",
                nm,
                c.param,
                c.speed,
                if isnan(c.ω)
                    ""
                elseif c.ω < 1e-6
                    " (it does not oscillate)"
                else
                    @sprintf(" (it oscillates with ω = %.4g in the moving frame)", c.ω)
                end
            )
        end
    end
    q = _wave_near(br, v0)
    if !isnothing(q)
        @printf(
            io,
            "  %s nearest the set (%s = %.6g, set %.6g): speed %.6g, period at a point %.5g, %s from %.5g to %.5g.\n",
            any(st) ? "Stable wave" : "Wave",
            nm,
            q.param,
            v0,
            q.speed,
            2π / br.k / q.speed,
            m.record[1],
            _wave_extrema(q, r)...
        )
        isfinite(q.lock) && @printf(
            io, "  There neighbouring points fall into step at rate %.4g.\n", -q.lock
        )
    end
    return println(
        io,
        "  Followed until: ",
        br.ended,
        br.ended == WAVE_SHRANK ? @sprintf(" at %s = %.6g", nm, br.points[end].param) : "",
        ".",
    )
end
# the change of stability or fold between two parameter values, else the first of them
function _change_between(br::WaveBranch, a, b)
    lo, hi = minmax(a, b)
    at = [[c.param for c in br.changes]; br.folds]
    i = findfirst(x -> lo - 1e-9 <= x <= hi + 1e-9, at)
    return isnothing(i) ? a : at[i]
end

# The branch, and one wavelength of the wave nearest the set
function _save_wave(m::Model, p, br::WaveBranch, v0, dir, point)
    rec = [
        (r, findfirst(==(variable_index(m, r)), br.split.core)) for
        r in recorded_variables(m)
    ]
    filter!(x -> !isnothing(x[2]), rec)
    st = wave_is_stable(br)
    open(joinpath(dir, "wave_$point.csv"), "w") do io
        println(
            io,
            "$(br.name),speed,",
            join(("$(r)_min,$(r)_max" for (r, _) in rec), ","),
            ",wave_growth,local_growth,stable,fold,harmonics",
        )
        for (q, s) in zip(br.points, st)
            println(
                io,
                @sprintf("%.12g,%.10g,", q.param, q.speed),
                join(
                    (@sprintf("%.8g,%.8g", _wave_extrema(q, a)...) for (_, a) in rec), ","
                ),
                @sprintf(",%.6g,%.6g,", q.growth, isfinite(q.lock) ? q.lock : NaN),
                s,
                ",",
                q.param in br.folds,
                ",",
                size(q.U, 1) ÷ 2,
            )
        end
    end
    open(joinpath(dir, "wave_changes_$point.csv"), "w") do io
        println(io, "kind,$(br.name),speed,omega")
        return foreach(
            c -> @printf(io, "%s,%.10g,%.8g,%.6g\n", c.kind, c.param, c.speed, c.ω),
            br.changes,
        )
    end
    q = _wave_near(br, v0)
    isnothing(q) && return nothing
    U = wave_profile(m, p, br, q)
    open(joinpath(dir, "wave_profile_$point.csv"), "w") do io
        println(io, "x,", join(variable_names(m), ","))
        return foreach(
            i -> println(
                io,
                @sprintf("%.8g", (i - 1) * 2π / br.k / size(U, 1)),
                ",",
                join((@sprintf("%.10g", x) for x in U[i, :]), ","),
            ),
            axes(U, 1),
        )
    end
end

"""
    ring_growths(m, p, br::WaveBranch, q; n_wavelengths = 6)

Growth rates of wave `q` of a branch on a ring that holds `n_wavelengths` of it, one for
each perturbation wavenumber jk/`n_wavelengths`.
"""
function ring_growths(m::Model, p, br::WaveBranch, q::WavePoint; n_wavelengths=6)
    pq, g = set_param(p, br.name, q.param), WaveGrid(br.k, size(q.U, 1) ÷ 2)
    lock = isnan(q.lock) ? local_growth(m, pq, g, br.split, q.U, q.speed)[1] : q.lock
    L = _coarse_linear(m, p, br, q.U, q.speed, q.param)
    # j and n - j are each other's mirror images
    return [
        wave_growth(L, lock; q=j * br.k / n_wavelengths).growth for
        j in 0:(n_wavelengths ÷ 2)
    ]
end

"""
    ripple_growths(m, p, br::WaveBranch, q, ring; n_wavelengths = 6, n_ripples = 12)

For wave `q` of a branch of a PDE as straight crests on a sheet: `(ripples, growths)`, the
largest growth rate of disturbances that vary along the crests with each wavenumber in
`ripples`, up to twice that of the wave. Across the crests they fit `n_wavelengths` of it;
`ring` is what [`ring_growths`](@ref) gives for those, without ripples.
"""
function ripple_growths(
    m::Model, p, br::WaveBranch, q::WavePoint, ring; n_wavelengths=6, n_ripples=12
)
    ripples = collect(1:n_ripples) .* (2br.k / n_ripples)
    D = unique(Float64.(diffusion_coefficients(m, set_param(p, br.name, q.param))))
    # equal diffusion of every variable takes the same D ripple² off every growth rate
    length(D) == 1 && return ripples, max(maximum(ring), 0.0) .- D[1] .* ripples .^ 2
    L = _coarse_linear(m, p, br, q.U, q.speed, q.param)
    across = [j * br.k / n_wavelengths for j in 0:(n_wavelengths ÷ 2)]
    growths = map(ripples) do ripple
        return maximum(real(wave_eigenvalues(L; q=a, ripple)[1]) for a in across)
    end
    return ripples, growths
end

"""
    follow_waves!(found, level, p, u, settings; from = String[])

Follow travelling waves along the parameter of the [`BranchMap`](@ref) `found` and add them
to `found.waves`, with their stability: from the Turing–Hopf points named in `from`, by
default the one nearest the set. With `from = ["set"]`, or if the range has no such point,
the wave is simulated at the set from its steady state `u` ([`simulated_wave`](@ref)) and
followed both ways. `settings`: `k`, `n_wavelengths`, `n_harmonics`, `max_harmonics` and
`max_steps_pattern` of `[continuation]`. Returns lines that say whether the wave nearest the
set is stable on a ring of `n_wavelengths` wavelengths and, in a PDE, as straight crests on
a sheet ([`ripple_growths`](@ref)).
"""
function follow_waves!(found, L::Level, p, u, e; from=String[])
    m, name, (lo, hi) = found.model, found.name, found.range
    options = (;
        scale=0.15 * (hi - lo),
        n_harmonics=Int(get(e, "n_harmonics", 16)),
        max_harmonics=Int(get(e, "max_harmonics", 200)),
        max_steps=Int(get(e, "max_steps_pattern", 400)),
    )
    points = [f.point for f in found.followed if f.point.onset.type == :turing_hopf]
    for nm in setdiff(from, ["set"], [q.name for q in points])
        error(
            "$nm is not a Turing–Hopf point along $name from $lo to $hi (found: $(join((f.point.name for f in found.followed), ", ")))",
        )
    end
    chosen = if isempty(from)
        (
            if isempty(points)
                points
            else
                [
                    argmin(
                        q -> (
                            _state_distance(q.onset.state, u) > 1,
                            abs(q.onset.param - found.set),
                        ),
                        points,
                    ),
                ]
            end
        )
    else
        filter(q -> q.name in from, points)
    end
    for q in chosen
        o = q.onset
        println(
            "Following the wave from $(q.name), $name = $(round(o.param, sigdigits = 6))"
        )
        push!(
            found.waves,
            q.name => follow_wave(
                m,
                p,
                name,
                o.param,
                o.k,
                o.ω,
                o.state,
                (lo, hi);
                o.unstable_above,
                options...,
            ),
        )
    end
    if "set" in from || isempty(chosen)
        isempty(from) && println(
            "No Turing–Hopf point along $name, so the wave is looked for at the set itself",
        )
        k = get(e, "k", nothing)
        if isnothing(k)
            peak = get(mode_peaks(L, u, p), :turing_hopf, nothing)
            isnothing(peak) && error(
                "The set has no wave mode to start from: give the wavenumber of the wave with --k",
            )
            k = peak.k
        end
        U, speed = simulated_wave(m, p, u, Float64(k))
        push!(
            found.waves,
            "set" => follow_wave(m, p, name, Float64(k), U, speed, (lo, hi); options...),
        )
    end
    n, lines = Int(get(e, "n_wavelengths", 6)), String[]
    for (nm, w) in found.waves
        _add_waves_at!(w, m, p, found.set)
        println("Working out the stability of $(length(w.points)) waves")
        wave_stability!(w, m, p; at=[found.set])
        q = _wave_near(w, found.set)
        isnothing(q) && continue
        ring = ring_growths(m, p, w, q; n_wavelengths=n)
        growth = maximum(ring)
        push!(
            lines,
            @sprintf(
                "  %s: at %s = %.6g on a ring of %d wavelengths: %s (largest growth %.3g).",
                nm,
                name,
                q.param,
                n,
                if growth < 1e-3
                    "stable"
                elseif q.lock > 0
                    "unstable, neighbouring points do not lock"
                else
                    "unstable, the waves would rearrange"
                end,
                growth
            ),
        )
        isempty(m.inputs) || continue
        ripples, rates = ripple_growths(m, p, w, q, ring; n_wavelengths=n)
        i = argmax(rates)
        push!(
            lines,
            if rates[i] < max(growth, 1e-3)
                "  On a sheet, as straight crests: ripples along the crests make nothing grow faster."
            else
                @sprintf(
                    "  On a sheet, as straight crests: unstable to ripples along the crests, fastest at a wavelength of %.4g (growth %.3g).",
                    2π / ripples[i],
                    rates[i]
                )
            end,
        )
    end
    return lines
end
