# sheet_steps.jl
# Time stepping for a neural field on a sheet.
#
# The state at each point changes fast, but the points only feel each other
# through the drives ψ = w ⊗ s, which are smooth. So, for a step from t to t + h,
# 1. ψ is extrapolated from its last six values (a polynomial in time);
# 2. with ψ known, every point is an equation of its own: one step of the
#    Runge–Kutta method Tsit5 for a few points at a time, on every thread. A
#    small block of points stays in the processor's cache through all stages,
#    and 8 points are computed at once where the model allows it (SIMD);
# 3. ψ(t + h) is computed from the new state. That is one round of Fourier
#    transforms per step, where Tsit5 on the whole sheet needs six;
# 4. the difference between ψ(t + h) and its extrapolation corrects the state
#    and, with the error estimate of Tsit5, sets the size of the next step.
# A step is much cheaper than one of Tsit5 on the whole sheet, but the drives of
# spiking populations are hard to extrapolate, so there can be twice as many.
# Conduction delays are linear equations for each Fourier coefficient, driven by
# ŝ (sheet_equations.jl). They are solved exactly for the polynomial through the last
# six values of ŝ, so a fast conduction speed does not force small steps. With `delays =
# :history` the past of ŝ is stored and summed instead (sheet_history.jl).
#
# Models with diffusion are not handled here: they use Tsit5 on the whole sheet.

const POINTS_AT_ONCE = Vec{8,Float64}
# factor on the estimated error of the drive: with 3 a run is as accurate as with Tsit5 at
# the same reltol
const DRIVE_CAUTION = 3

# Tsitouras's 5(4) pair: stage times, weights of the stages, weights of the error
const RK_C = (0.0, 0.161, 0.327, 0.9, 0.9800255409045097, 1.0, 1.0)
const RK_A = (
    (),
    (0.161,),
    (-0.008480655492356989, 0.335480655492357),
    (2.8971530571054935, -6.359448489975075, 4.3622954328695815),
    (5.325864828439257, -11.748883564062828, 7.4955393428898365, -0.09249506636175525),
    (
        5.86145544294642,
        -12.92096931784711,
        8.159367898576159,
        -0.071584973281401,
        -0.028269050394068383,
    ),
    (
        0.09646076681806523,
        0.01,
        0.4798896504144996,
        1.379008574103742,
        -3.290069515436081,
        2.324710524099774,
    ),
)
const RK_E = (
    -0.00178001105222577714,
    -0.0008164344596567469,
    0.007880878010261995,
    -0.1447110071732629,
    0.5823571654525552,
    -0.45808210592918697,
    0.015151515151515152,
)

_load(::Type{Float64}, a, i) = @inbounds a[i]
_load(::Type{V}, a, i) where {V<:Vec} = @inbounds vload(V, a, i)
_store!(a, x::Float64, i) = @inbounds a[i] = x
_store!(a, x::Vec, i) = @inbounds vstore(x, a, i)

"""
    PointList{V}(k)

`k` values of type `V` (8 points at once, or a single `Float64`) in a plain
array of numbers. An `Array` of SIMD vectors would do, but Julia copies those
in halves, which makes the inner loop several times slower.
"""
struct PointList{V} <: AbstractVector{V}
    numbers::Vector{Float64}
    # not shorter than 2 kB, so that Julia aligns it to cache lines
    PointList{V}(k) where {V} = new{V}(zeros(max(k * _width(V), 256)))
end
_width(::Type{Float64}) = 1
_width(::Type{<:Vec{W}}) where {W} = W
Base.size(a::PointList{V}) where {V} = (length(a.numbers) ÷ _width(V),)
Base.@propagate_inbounds Base.getindex(a::PointList{V}, i::Int) where {V} =
    _load(V, a.numbers, (i - 1) * _width(V) + 1)
Base.@propagate_inbounds Base.setindex!(a::PointList{V}, x, i::Int) where {V} =
    (_store!(a.numbers, convert(V, x), (i - 1) * _width(V) + 1); x)

# Work space for V points at a time
struct PointBuffers{V}
    u::PointList{V}
    v::PointList{V}
    # of all variables at stage 1, then at stage 2, …
    du::PointList{V}
    d::PointList{V}
    # of all inputs, for each coefficient of the polynomial in time
    drive::PointList{V}
    ψ::PointList{V}
    s::PointList{V}
end
function PointBuffers{V}(n, ni) where {V}
    return PointBuffers{V}(PointList{V}.((n, n, 7n, n, ni * DRIVE_HISTORY, ni, ni))...)
end

# The exact step of one delayed input
struct DelayStep
    # shells × (real, imaginary) × waves: e^μ, μ = -(c/σ) h (1 + aq)
    decay::Array{Float64,3}
    # shells × (real, imaginary) × powers of time × stages × waves
    push::Array{Float64,5}
end

"""
    SheetStepper(F::SheetRHS, y; abstol = 1e-8, reltol = 1e-6, delays = :waves)

Integrator of a neural field on a sheet, starting from the state `y` at t = 0;
[`step_to!`](@ref) moves it on. Its state `y` is laid out as for
[`SheetRHS`](@ref). For models with field inputs and without diffusion
([`can_step`](@ref)).

Conduction delays are the waves of `F` (`:waves`), or summed over the stored
past with the exact kernel (`:history`): a solver for delay equations with adaptive steps,
which needs more memory. It leaves the delay states in `y` as they are.
"""
mutable struct SheetStepper{R}
    F::R
    t::Float64
    # the next step to try
    h::Float64
    y::Vector{Float64}
    y_new::Vector{Float64}
    # last values of the drives and of ŝ, newest first; `times` is when they were taken
    times::Vector{Float64}
    drives::Vector{Matrix{Float64}}
    sources::Vector{Matrix{Float64}}
    drive_new::Matrix{Float64}
    source_new::Matrix{Float64}
    source_grid::Matrix{Float64}
    drive_hat::Matrix{Float64}
    # inputs with the same source share a column
    source_of::Vector{Int}
    # the different values of |k| on the grid,
    shells::Vector{Float64}
    # and the one of each coefficient
    shell_of::Vector{Int32}
    # of each source in time over the step: coefficients × powers (delays only)
    polynomials::Vector{Matrix{Float64}}
    delay_steps::Vector{Union{Nothing,DelayStep}}
    # the step they are for
    delay_h::Float64
    # with `delays = :history`, instead of the polynomials and tables
    past::Union{Nothing,PastSources}
    simd::Bool
    # of each thread
    eight_points::Vector{PointBuffers{POINTS_AT_ONCE}}
    one_point::Vector{PointBuffers{Float64}}
    abstol::Float64
    reltol::Float64
    steps::Int
    rejected::Int
end

"Whether [`SheetStepper`](@ref) can simulate the field `F`."
can_step(F::SheetRHS) = !isempty(F.inputs) && all(iszero, F.D)

function SheetStepper(F::SheetRHS, y; abstol=1e-8, reltol=1e-6, delays=:waves)
    delays in (:waves, :history) || error("delays must be :waves or :history")
    can_step(F) ||
        error("SheetStepper needs a model with field inputs and without diffusion")
    delays == :waves && any(needs_past, F.inputs) && error("On a sheet, $NEEDS_PAST")
    N, ni, n = F.g.N, length(F.inputs), n_variables(F.model)
    texts = [inp.source for inp in F.model.inputs]
    different = unique(texts)
    source_of = [findfirst(==(s), different) for s in texts]
    delayed = any(inp -> inp.stages > 0, F.inputs)
    # equal |k| get equal whole numbers, whatever the last digits
    keys = round.(Int, (F.g.k .* (F.g.L / 2π)) .^ 2 .* 2^20)
    whole = delayed ? sort(unique(keys)) : Int[]
    shell_of = delayed ? Int32[searchsortedfirst(whole, q) for q in keys] : Int32[]
    buffer(columns) = zeros(N, columns)
    ns = length(different)
    S = SheetStepper(
        F,
        0.0,
        1e-4,
        copy(y),
        copy(y),
        [0.0],
        [buffer(ni)],
        [buffer(ns)],
        buffer(ni),
        buffer(ns),
        buffer(ns),
        buffer(ni),
        source_of,
        sqrt.(whole ./ 2^20) .* (2π / F.g.L),
        shell_of,
        [zeros(N, DRIVE_HISTORY) for _ in 1:(delayed ? ns : 0)],
        Union{Nothing,DelayStep}[nothing for _ in 1:ni],
        0.0,
        nothing,
        simd_works(F.model, F.p, y, N),
        [PointBuffers{POINTS_AT_ONCE}(n, ni) for _ in 1:Threads.nthreads()],
        [PointBuffers{Float64}(n, ni) for _ in 1:Threads.nthreads()],
        Float64(abstol),
        Float64(reltol),
        0,
        0,
    )
    # the drives at the start
    s = zeros(N, ni)
    _sheet_sources!(s, y, F.model.source_iip, n, ni, N, F.p)
    for j in 1:ni
        S.source_grid[:, source_of[j]] .= view(s, :, j)
    end
    to_fourier!(S.sources[1], S.source_grid, F.g.transforms)
    if delays == :history && delayed
        S.past = PastSources(F, S.sources[1], source_of, S.shells, shell_of)
    end
    for (j, inp) in enumerate(F.inputs)
        ψ̂ = view(S.drive_hat, :, j)
        if inp.stages == 0
            ψ̂ .= inp.W .* view(S.sources[1], :, source_of[j])
        else
            if S.past === nothing
                read_delays!(ψ̂, y, inp, N)
            else
                ψ̂ .= view(S.past.from_start, :, j)
            end
        end
    end
    to_grid!(S.drives[1], S.drive_hat, F.g.transforms)
    return S
end

# ψ̂ of a delayed input from its states in y
function read_delays!(ψ̂, y, inp::InputOnSheet, N)
    fill!(ψ̂, 0.0)
    for d in eachindex(inp.waves), st in 1:inp.stages
        wr, wi = reim(inp.weights[st, d])
        wr == wi == 0 && continue
        re = inp.offset + 2 * (inp.stages * (d - 1) + st - 1) * N
        ψ̂ .+= inp.exact .* (wr .* view(y, re .+ (1:N)) .- wi .* view(y, re + N .+ (1:N)))
    end
end

# Whether the functions of the model accept 8 points at once and agree with one at a time
# (most functions do; some, such as tanh, have no such version)
function simd_works(m::Model, p, y, N)
    n, ni, w = n_variables(m), length(m.inputs), length(POINTS_AT_ONCE)
    N >= w || return false
    ψ, u = [0.1 + 0.01 * (i + 3j) for i in 1:w, j in 1:ni],
    [y[(i - 1) * N + x] * (1 + 0.01x) for x in 1:w, i in 1:n]
    function vectors(a)
        list = PointList{POINTS_AT_ONCE}(size(a, 2))
        list.numbers[1:length(a)] .= vec(a)
        return list
    end
    try
        du, s = PointList{POINTS_AT_ONCE}(n), PointList{POINTS_AT_ONCE}(ni)
        m.local_rhs_iip(du, vectors(u), vectors(ψ), p)
        m.source_iip(s, vectors(u), p)
        one_du, one_s = zeros(n), zeros(ni)
        return all(1:w) do x
            m.local_rhs_iip(one_du, u[x, :], ψ[x, :], p)
            m.source_iip(one_s, u[x, :], p)
            return all(i -> isapprox(du[i][x], one_du[i]; rtol=1e-9, atol=1e-12), 1:n) &&
                   all(j -> isapprox(s[j][x], one_s[j]; rtol=1e-9, atol=1e-12), 1:ni)
        end
    catch err
        err isa InterruptException && rethrow()
        return false
    end
end

# Coefficients C with ψ(t + θh) ≈ Σₚ θ^(p-1) Σₘ C[p, m] ψₘ, through the values ψₘ at `times`
function interpolation_coefficients(times, t, h)
    θ = (times .- t) ./ h
    k = length(θ)
    C = zeros(k, k)
    for m in 1:k
        poly = [1.0]                                         # Π (θ - θₗ) / (θₘ - θₗ)
        for l in 1:k
            l == m && continue
            poly = ([0.0; poly] .- θ[l] .* [poly; 0.0]) ./ (θ[m] - θ[l])
        end
        C[:, m] .= poly
    end
    return C
end

# What an extrapolation error of 1 at the end of the step does over the step, ∫₀¹ Π(θ - θₘ)
# dθ / Π(1 - θₘ) (`correction`), and what is left of it if the oldest value is left out once
# ψ(t + h) is known (`remainder`): the correction makes the drive one order better, and the
# remainder is the error estimate that goes with it
function extrapolation_shares(times, t, h)
    integral(poly) = sum(poly ./ eachindex(poly))
    times_factor(poly, θ) = [0.0; poly] .- θ .* [poly; 0.0]
    θs = (times .- t) ./ h                                   # newest first
    at_end = prod(1 .- θs)
    newer = foldl(times_factor, θs[1:(end - 1)]; init=[1.0])
    correction = integral(times_factor(newer, θs[end])) / at_end
    remainder = integral(times_factor(newer, 1.0)) / at_end
    return correction, DRIVE_CAUTION * abs(remainder)
end

# Σ_q c_q θ^(q-1) for input j of ni
@inline function _horner(c, j, ni, θ)
    v = @inbounds c[(DRIVE_HISTORY - 1) * ni + j]
    for q in (DRIVE_HISTORY - 1):-1:1
        v = @inbounds muladd(v, θ, c[(q - 1) * ni + j])
    end
    return v
end

# One Tsit5 step of the points x, x+1, … (as many as V holds) with the extrapolated drive;
# returns the squared error
@inline function _advance_points!(
    S, b::PointBuffers{V}, rhs!::R, source!::Q, p, h, C, x, ::Val{n}, ::Val{ni}
) where {V,R,Q,n,ni}
    N, edges = S.F.g.N, S.F.edges
    history = size(C, 1)
    @inbounds begin
        for j in 1:ni, q in 1:DRIVE_HISTORY
            c = zero(V)
            if q <= history
                for m in 1:history
                    c = muladd(C[q, m], _load(V, S.drives[m], (j - 1) * N + x), c)
                end
            end
            b.drive[(q - 1) * ni + j] = c
        end
        for i in 1:n
            b.u[i] = _load(V, S.y, (i - 1) * N + x)
        end
        Base.Cartesian.@nexprs 7 stage -> begin
            for i in 1:n
                v = zero(V)
                # the `else` is for Julia 1.10, where the macro cannot take an `if` without it
                Base.Cartesian.@nexprs 6 r -> (
                    if r < stage
                        v = muladd(RK_A[stage][r], b.du[(r - 1) * n + i], v)
                    else
                        nothing
                    end
                )
                b.v[i] = muladd(h, v, b.u[i])
            end
            for j in 1:ni
                b.ψ[j] = _horner(b.drive, j, ni, RK_C[stage])
            end
            _local_rate!(b, rhs!, p, edges, x, N, Val(n))
            for i in 1:n
                b.du[(stage - 1) * n + i] = b.d[i]
            end
        end
        squares = zero(V)
        for i in 1:n                                         # b.v is the new state
            e = zero(V)
            Base.Cartesian.@nexprs 7 r -> (e = muladd(RK_E[r], b.du[(r - 1) * n + i], e))
            squares += (h * e / (S.abstol + S.reltol * max(abs(b.u[i]), abs(b.v[i]))))^2
            _store!(S.y_new, b.v[i], (i - 1) * N + x)
        end
        source!(b.s, b.v, p)
        for j in 1:ni
            _store!(S.source_grid, b.s[j], (S.source_of[j] - 1) * N + x)
        end
    end
    return sum(squares)
end

# b.d = the model's equations at the state b.v and drive b.ψ
@inline function _local_rate!(
    b::PointBuffers{V}, rhs!::R, p, edges, x, N, ::Val{n}
) where {V,R,n}
    rhs!(b.d, b.v, b.ψ, p)
    isnothing(edges) && return nothing
    keep, pull = _load(V, edges.keep, x), _load(V, edges.pull, x)
    @inbounds for i in 1:n
        b.d[i] = keep * b.d[i] - pull * (b.v[i] - edges.rest[i])
    end
end

# Corrects the new state for the drive that was extrapolated; returns the squared error that
# is left
@inline function _correct_points!(
    S, b::PointBuffers{V}, rhs!::R, p, weights, C, x, ::Val{n}, ::Val{ni}
) where {V,R,n,ni}
    N, edges, history = S.F.g.N, S.F.edges, length(C)
    @inbounds begin
        for i in 1:n
            b.v[i] = _load(V, S.y_new, (i - 1) * N + x)
        end
        for j in 1:ni
            ψ = zero(V)
            for m in 1:history
                ψ += C[1, m] * _load(V, S.drives[m], (j - 1) * N + x)
            end
            b.ψ[j] = ψ
        end
        _local_rate!(b, rhs!, p, edges, x, N, Val(n))
        for i in 1:n
            b.u[i] = b.d[i]
        end
        for j in 1:ni
            b.ψ[j] = _load(V, S.drive_new, (j - 1) * N + x)
        end
        _local_rate!(b, rhs!, p, edges, x, N, Val(n))
        squares = zero(V)
        for i in 1:n
            difference = b.d[i] - b.u[i]
            squares += (weights[2] * difference / (S.abstol + S.reltol * abs(b.v[i])))^2
            _store!(S.y_new, b.v[i] + weights[1] * difference, (i - 1) * N + x)
        end
    end
    return sum(squares)
end

# `one_block(buffers, x)` for all points, 8 at a time if possible; returns the sum of what
# it returns
function _over_points(one_block::B, S) where {B}
    N = S.F.g.N
    totals = zeros(Threads.nthreads())
    in_blocks(N, 256) do points, task
        total, x = 0.0, first(points)
        if S.simd
            b, w = S.eight_points[task], length(POINTS_AT_ONCE)
            while x + w - 1 <= last(points)
                total += one_block(b, x)
                x += w
            end
        end
        if x <= last(points)
            c = S.one_point[task]
            while x <= last(points)
                total += one_block(c, x)
                x += 1
            end
        end
        return totals[task] += total
    end
    return sum(totals)
end

# φₚ = ∫₀¹ e^{μ(1-θ)} θᵖ dθ for p = 0, 1, …
function exponential_moments!(φ, μ)
    P = length(φ) - 1
    if abs(μ) < 3
        term = complex(1.0) / (P + 1)                        # Σₖ μᵏ P! / (k + P + 1)!
        total = term
        for k in 1:40
            term *= μ / (k + P + 1)
            total += term
            abs2(term) < 1e-34 * abs2(total) && break
        end
        φ[P + 1] = total
        for p in P:-1:1
            φ[p] = (1 + μ * φ[p + 1]) / p
        end
    else
        φ[1] = (exp(μ) - 1) / μ
        for p in 1:P
            φ[p + 1] = (p * φ[p] - 1) / μ
        end
    end
    return φ
end

# The step h of dz₁ = r(ŝ - (1 + aq) z₁), dz₂ = r(z₁ - (1 + aq) z₂), … for ŝ = θᵖ, for every
# |k| and wave
function DelayStep(inp::InputOnSheet, scale, shells, h)
    nd, stages, P, n = length(inp.waves), inp.stages, DRIVE_HISTORY, length(shells)
    D = DelayStep(zeros(n, 2, nd), zeros(n, 2, P, stages, nd))
    rh = inp.rate * h
    in_blocks(n, 256) do range, _
        φ = zeros(ComplexF64, P + stages - 1)
        @inbounds for d in 1:nd, i in range
            μ = -rh * (1 + scale * shells[i] * inp.waves[d])
            D.decay[i, 1, d], D.decay[i, 2, d] = reim(exp(μ))
            exponential_moments!(φ, μ)
            for st in 1:stages
                f = rh^st / factorial(st - 1)
                for p in 1:P
                    D.push[i, 1, p, st, d], D.push[i, 2, p, st, d] = reim(f * φ[p])
                end
                for p in 1:(length(φ) - st)                      # one more factor (1 - θ)
                    φ[p] -= φ[p + 1]
                end
            end
        end
    end
    return D
end

# Moves the states of a delayed input on and adds up ψ̂. `polynomial`: coefficients ×
# powers. The coefficients are taken 512 at a time, wave after wave, and 8 at once.
function _advance_delays!(
    ψ̂, y_new, y, polynomial, inp::InputOnSheet, D::DelayStep, shell_of, h, N
)
    # SIMD reads scattered entries of a plain list only
    decay, push = vec(D.decay), vec(D.push)
    in_blocks(N, 512) do points, _
        fill!(view(ψ̂, points), 0.0)
        whole = first(points) + length(points) ÷ 8 * 8 - 1
        for d in eachindex(inp.waves), st in 1:inp.stages
            weight = inp.weights[st, d]
            for i in first(points):8:whole
                _advance_stage!(
                    VecRange{8}(i),
                    ψ̂,
                    y_new,
                    y,
                    polynomial,
                    inp,
                    weight,
                    decay,
                    push,
                    size(D.decay, 1),
                    shell_of,
                    h,
                    N,
                    d,
                    st,
                )
            end
            for i in (whole + 1):last(points)
                _advance_stage!(
                    i,
                    ψ̂,
                    y_new,
                    y,
                    polynomial,
                    inp,
                    weight,
                    decay,
                    push,
                    size(D.decay, 1),
                    shell_of,
                    h,
                    N,
                    d,
                    st,
                )
            end
        end
    end
end

@inline function _advance_stage!(
    i, ψ̂, y_new, y, polynomial, inp, weight, decay, push, n, shell_of, h, N, d, st
)
    @inbounds begin
        rh, q = inp.rate * h, shell_of[i]
        base = inp.offset + 2 * inp.stages * (d - 1) * N
        at = base + 2 * (st - 1) * N
        zr, zi, f = y[i + at], y[i + (at + N)], 1.0
        for back in 1:(st - 1)                                   # Σ (rh)ᵏ/k! z_{st-k}
            f *= rh / back
            zr += f * y[i + (at - 2back * N)]
            zi += f * y[i + (at - 2back * N + N)]
        end
        er, ei = decay[q + 2n * (d - 1)], decay[q + n * (2d - 1)]
        zr, zi = zr * er - zi * ei, zr * ei + zi * er
        table = 2n * DRIVE_HISTORY * (st - 1 + inp.stages * (d - 1))
        for p in 1:DRIVE_HISTORY
            s = polynomial[i + (p - 1) * N]
            zr = muladd(push[q + (table + 2n * (p - 1))], s, zr)
            zi = muladd(push[q + (table + n * (2p - 1))], s, zi)
        end
        y_new[i + at] = zr
        y_new[i + (at + N)] = zi
        ψ̂[i] += inp.exact[i] * (real(weight) * zr - imag(weight) * zi)
    end
    return nothing
end

# The coefficients of the polynomial in time through `values`, for column c of the sources
function _fill_polynomials!(poly, values, C, c, N)
    in_blocks(N, 1024) do points, _
        @inbounds for q in axes(poly, 2)
            @simd for i in points
                poly[i, q] = 0.0
            end
            # the first steps have fewer values to go through
            q <= size(C, 1) || continue
            for m in axes(C, 2)
                v, w = values[m], C[q, m]
                @simd for i in points
                    poly[i, q] += w * v[i, c]
                end
            end
        end
    end
end

# The drives ψ(t + h) from the new sources
function _new_drives!(S::SheetStepper, h)
    F, N = S.F, S.F.g.N
    to_fourier!(S.source_new, S.source_grid, F.g.transforms)
    S.past === nothing || try_source!(S.past, S.t + h, S.source_new)
    if S.past === nothing && any(inp -> inp.stages > 0, F.inputs)
        times = [S.t + h; S.times[1:min(end, DRIVE_HISTORY - 1)]]
        C = interpolation_coefficients(times, S.t, h)
        k = length(times)
        for (c, poly) in enumerate(S.polynomials)
            _fill_polynomials!(poly, [S.source_new, S.sources[1:(k - 1)]...], C, c, N)
        end
    end
    for (j, inp) in enumerate(F.inputs)
        ψ̂ = view(S.drive_hat, :, j)
        if inp.stages == 0
            s = view(S.source_new, :, S.source_of[j])
            in_blocks(N, 4096) do points, _
                @inbounds @simd for i in points
                    ψ̂[i] = inp.W[i] * s[i]
                end
            end
        elseif S.past !== nothing
            sum_over_past!(ψ̂, S.past, j, S.source_of[j])
        else
            if S.delay_h != h || isnothing(S.delay_steps[j])
                S.delay_steps[j] = DelayStep(
                    inp, getproperty(F.p, F.model.inputs[j].scale), S.shells, h
                )::DelayStep
            end
            _advance_delays!(
                ψ̂,
                S.y_new,
                S.y,
                S.polynomials[S.source_of[j]],
                inp,
                S.delay_steps[j],
                S.shell_of,
                h,
                N,
            )
        end
    end
    S.delay_h = h
    return to_grid!(S.drive_new, S.drive_hat, F.g.transforms)
end

# One attempt at a step of size h; returns its error (1 = just acceptable)
function _try_step!(S::SheetStepper, h)
    F = S.F
    m, n, ni = F.model, n_variables(F.model), length(F.inputs)
    C = interpolation_coefficients(S.times, S.t, h)
    total = _advance_all!(S, m.local_rhs_iip, m.source_iip, F.p, h, C, Val(n), Val(ni))
    isfinite(total) || return Inf
    _new_drives!(S, h)
    at_end = sum(C; dims=1)                                # the extrapolated drive at t + h
    total += _correct_all!(
        S,
        m.local_rhs_iip,
        F.p,
        h .* extrapolation_shares(S.times, S.t, h),
        at_end,
        Val(n),
        Val(ni),
    )
    return sqrt(total / (n * F.g.N))
end

function _advance_all!(
    S, rhs!::R, source!::Q, p, h, C, vn::Val{n}, vi::Val{ni}
) where {R,Q,n,ni}
    return _over_points(
        (b, x) -> _advance_points!(S, b, rhs!, source!, p, h, C, x, vn, vi), S
    )
end
function _correct_all!(S, rhs!::R, p, weights, C, vn::Val{n}, vi::Val{ni}) where {R,n,ni}
    return _over_points((b, x) -> _correct_points!(S, b, rhs!, p, weights, C, x, vn, vi), S)
end

"""
    step_to!(S::SheetStepper, t)

Integrate to the time `t`. Returns `false` if the solution blows up.
"""
function step_to!(S::SheetStepper, t)
    while t - S.t > 1e-12 * max(1.0, abs(t))
        left = t - S.t
        # a whole number of equal steps is left
        h = left / ceil(left / S.h - 1e-6)
        # exactly the same step, so that the delay tables still hold
        if isapprox(h, S.h; rtol=1e-9)
            h = S.h
        end
        err = _try_step!(S, h)
        order = min(length(S.times), DRIVE_HISTORY) + 1
        factor = isfinite(err) ? clamp(0.9 * max(err, 1e-10)^(-1 / order), 0.2, 2.0) : 0.2
        if !(err <= 1)
            S.rejected += 1
            S.h = min(factor, 0.9) * h
            S.h < 1e-10 && return false
            continue
        end
        S.steps += 1
        S.t = left / h < 1.5 ? t : S.t + h
        S.y, S.y_new = S.y_new, S.y
        S.past === nothing || remember!(S.past)
        pushfirst!(S.times, S.t)
        if length(S.times) > DRIVE_HISTORY
            pop!(S.times)
            oldest, oldest_source = pop!(S.drives), pop!(S.sources)
        else
            oldest, oldest_source = similar(S.drive_new), similar(S.source_new)
        end
        pushfirst!(S.drives, S.drive_new)
        S.drive_new = oldest
        pushfirst!(S.sources, S.source_new)
        S.source_new = oldest_source
        # the same step again unless a clearly larger one is possible: a new size costs new
        # delay tables
        S.h = factor > 1.25 || factor < 1 ? factor * h : h
    end
    return true
end

# Moves the integrator of a sheet on to time t: (whether that went well, the state)
function advance_sheet!(S::SheetStepper, t, _, bar)
    ok = step_to!(S, t)
    advance!(bar, S.t)
    return ok, S.y
end
function advance_sheet!(integrator, t, n_grid, _)
    ODE.step!(integrator, t - integrator.t, true)
    return all(isfinite, view(integrator.u, 1:n_grid)) &&
        string(integrator.sol.retcode) in ("Success", "Default"),
    integrator.u
end
stepper_time(S) = S.t
