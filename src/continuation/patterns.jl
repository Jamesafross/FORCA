# patterns.jl
# Static Turing patterns followed along a parameter, round their folds, and their stability
# (used by forca continue pattern and forca continue all).
#
# Near onset a simulation relaxes so slowly that a dying pattern looks like a
# surviving one, so nothing here is simulated. A static pattern is a steady
# state of the field equations, periodic with wavenumber k, and is solved for
# with Newton's method:
#
#   0 = f(u(x), ψ(x)),   ψ_j = w_j ⊗ s_j(u)
#
# Conduction delays drop out (nothing moves), so ψ_j is Ŵ_j(mk, 0) times the
# m-th cosine coefficient of s_j. A pattern can be centred on x = 0, where it is
# even, so half a wavelength and cosines are enough, which also removes the
# freedom to slide. The branch of patterns starts at the exact onset
# (onset.jl) and is followed by pseudo-arclength continuation, which goes round
# folds. Delays do matter for stability: the eigenvalues are those of the full
# linearised field equations, with the delay states of field.jl.

"""
    HalfWave(k, H)

Half a wavelength of a pattern of wavenumber `k` (on a sheet: of straight stripes), resolved
with the cosines cos(mkx), m = 0…`H`: points `x`, synthesis matrix `C` (point × cosine) and
its inverse `T`.
"""
struct HalfWave
    k::Float64
    H::Int
    x::Vector{Float64}
    C::Matrix{Float64}
    T::Matrix{Float64}
end
function HalfWave(k, H)
    θ = π .* (0:H) ./ H
    C = [cos(m * t) for t in θ, m in 0:H]
    return HalfWave(Float64(k), H, θ ./ k, C, inv(C))
end

"""
Transfer function of an input at wavenumber `k` for something that does not move: a number.
"""
function _static_transfer(inp::FieldInput, p, k)
    return (inp.dimension == 2 ? sheet_transfer : kernel_transfer)(
        inp.kernel, getproperty(p, inp.scale), Inf, k
    )
end

# Convolution with each input's kernel as a matrix on the half-wave points
function _static_kernels(m::Model, p, g::HalfWave)
    return [
        begin
            W = [_static_transfer(inp, p, j * g.k) for j in 0:g.H]
            g.C * (W .* g.T)
        end for inp in m.inputs
    ]
end

_n_inputs(m::Model) = max(length(m.inputs), 1)

# Inputs ψ at every point (point × input) of the pattern U (point × variable)
function _pattern_inputs(m::Model, p, U, Ks)
    P = zeros(size(U, 1), _n_inputs(m))
    isempty(m.inputs) && return P
    S = reduce(
        vcat,
        (permutedims(m.source_oop(U[x, :], p)[1:length(m.inputs)]) for x in axes(U, 1)),
    )
    for j in eachindex(Ks)
        P[:, j] .= Ks[j] * S[:, j]
    end
    return P
end

"Residual of the static pattern equations; `U` is point × variable."
function pattern_residual(m::Model, p, g::HalfWave, U)
    P = _pattern_inputs(m, p, U, _static_kernels(m, p, g))
    F, du = similar(U), zeros(size(U, 2))
    for x in axes(U, 1)
        m.local_rhs_iip(du, U[x, :], P[x, :], p)
        F[x, :] .= du
    end
    for (i, D) in enumerate(diffusion_coefficients(m, p))
        if !iszero(D)
            F[:, i] .-= D .* (g.C * ((g.k .* (0:g.H)) .^ 2 .* (g.T * U[:, i])))
        end
    end
    return F
end

# The matrices of a model function at every point of a pattern, as plain arrays: the
# function's own type is not known to the compiler, so loops over what it returns would be
# slow
_matrices(f, points)::Vector{Matrix{Float64}} = [Matrix{Float64}(f(x)) for x in points]

# Jacobian of `pattern_residual`; with ! written into J
function _pattern_jacobian(m::Model, p, g::HalfWave, U)
    return _pattern_jacobian!(zeros(length(U), length(U)), m, p, g, U)
end
function _pattern_jacobian!(J, m::Model, p, g::HalfWave, U)
    M, n = size(U)
    Ks = _static_kernels(m, p, g)
    P = _pattern_inputs(m, p, U, Ks)
    fill!(J, 0.0)
    Bs = _matrices(x -> m.input_jac_oop(U[x, :], P[x, :], p), 1:M)
    Ss = _matrices(x -> m.source_jac_oop(U[x, :], p), 1:M)
    _add_pattern_terms!(
        J, _matrices(x -> m.local_jac_oop(U[x, :], P[x, :], p), 1:M), Bs, Ss, Ks, M, n
    )
    for (i, D) in enumerate(diffusion_coefficients(m, p))
        iszero(D) && continue
        r = ((i - 1) * M + 1):(i * M)
        J[r, r] .-= D .* (g.C * ((g.k .* (0:g.H)) .^ 2 .* g.T))
    end
    return J
end

function _add_pattern_terms!(J, Js, Bs, Ss, Ks::Vector{Matrix{Float64}}, M, n)
    id(x, i) = (i - 1) * M + x
    for x in 1:M, i in 1:n, l in 1:n
        J[id(x, i), id(x, l)] += Js[x][i, l]
    end
    for j in eachindex(Ks), l in 1:n
        any(S -> S[j, l] != 0, Ss) || continue
        for i in 1:n
            any(B -> B[i, j] != 0, Bs) || continue
            for y in 1:M, x in 1:M
                J[id(x, i), id(y, l)] += Bs[x][i, j] * Ks[j][x, y] * Ss[y][j, l]
            end
        end
    end
    return J
end

"""
    PatternPoint

One static pattern on a branch: parameter value `param`, profile `U`
(half-wave point × variable), `growth` (largest real part of the
pattern's own spectrum for perturbations of its period, sliding excluded; on a sheet also
those that break up stripes), `bending`, on a sheet, the growth rate of slow bends of the
stripes, and the `uniform` state at the same value with its growth over all wavenumbers,
`uniform_growth`. All but the first two are NaN or empty until [`pattern_stability!`](@ref)
computes them.
"""
mutable struct PatternPoint
    param::Float64
    U::Matrix{Float64}
    growth::Float64
    bending::Float64
    uniform_growth::Float64
    uniform::Vector{Float64}
end
function PatternPoint(param, U, growth, uniform_growth, uniform)
    return PatternPoint(param, U, growth, NaN, uniform_growth, uniform)
end
PatternPoint(param, U) = PatternPoint(param, U, NaN, NaN, Float64[])

# Newton for (U, parameter) with one extra linear condition c·z = d on
# z = [vec(U); parameter]. Returns (U, value, iterations, tangent) or nothing. The tangent
# is the direction ż of the branch: F_U U̇ + F_v v̇ = 0, with the length and sign that make
# c·ż = 1. It costs one more solve with the last matrix of Newton, which is that of the
# solution.
function _pattern_newton(m::Model, p, name, g::HalfWave, U, v, c, d; max_iter=12, tol=1e-11)
    U = copy(U)
    N = length(U)
    F(U, v) = vec(pattern_residual(m, set_param(p, name, v), g, U))
    A = zeros(N + 1, N + 1)
    for it in 1:max_iter
        f = F(U, v)
        r = dot(view(c, 1:N), vec(U)) + c[N + 1] * v - d
        all(isfinite, f) || return nothing
        h = 1e-6 * (1 + abs(v))
        _pattern_jacobian!(view(A, 1:N, 1:N), m, set_param(p, name, v), g, U)
        A[1:N, N + 1] .= (F(U, v + h) .- F(U, v - h)) ./ 2h
        A[N + 1, :] .= c
        LU = lu!(A; check=false)
        issuccess(LU) || return nothing
        δ = LU \ vcat(f, r)
        all(isfinite, δ) || return nothing
        U .-= reshape(view(δ, 1:N), size(U))
        v -= δ[N + 1]
        if maximum(abs, δ) <= tol * (1 + maximum(abs, U))
            all(
                !var.positive || minimum(view(U, :, i)) > 0 for
                (i, var) in enumerate(m.variables)
            ) || return nothing
            return U, v, it, LU \ [zeros(N); 1.0]
        end
    end
    return nothing
end

"Amplitude (half of peak minus trough) of variable `r` of pattern `U`."
_amplitude(U, r) = (maximum(view(U, :, r)) - minimum(view(U, :, r))) / 2

"""
    pattern_growths(m, p, k, U; n_wavelengths = 1)

Growth rates of a static pattern `U` (as in [`PatternPoint`](@ref)) of
wavenumber `k`: the largest real part of the spectrum of the linearised field
equations, delays included, one for each perturbation wavenumber
q = jk/`n_wavelengths`, j = 0…`n_wavelengths`÷2 (what fits a ring holding that many
wavelengths). The zero eigenvalue of sliding the pattern along is left out.
"""
function pattern_growths(m::Model, p, k, U; n_wavelengths=1)
    growths = zeros(n_wavelengths ÷ 2 + 1)
    Threads.@threads :dynamic for j in 0:(n_wavelengths ÷ 2)
        growths[j + 1] = _pattern_growth(m, p, k, U, j * k / n_wavelengths; slide=j == 0)
    end
    return growths
end

function _pattern_growth(m::Model, p, k, U, q; slide)
    return _pattern_growth_and_error(m, p, k, U, q; slide).growth
end

# The growth rate and, where sliding is left out, `error` as in `_stripe_growth`
function _pattern_growth_and_error(m::Model, p, k, U, q; slide)
    H = size(U, 1) - 1
    P = _pattern_inputs(m, p, U, _static_kernels(m, p, HalfWave(k, H)))
    if q == 0
        # the pattern is even, so perturbations of its own period split into even
        # (cosine) and odd (sine) ones: two small real problems
        C = [cos(π * j * x / H) for x in 0:H, j in 0:H]
        S = [sin(π * j * x / H) for x in 1:(H - 1), j in 1:(H - 1)]
        even = _perturbation_spectrum(m, p, P, U, 1:(H + 1), C, k .* (0:H))
        odd = _perturbation_spectrum(m, p, P, U, 2:H, S, k .* (1:(H - 1)))
        error = 0.0
        # sliding the pattern is exactly neutral
        if slide
            i = argmin(abs.(odd))
            error = abs(odd[i])
            deleteat!(odd, i)
        end
        return (; growth=max(maximum(real, even), maximum(real, odd)), error)
    end
    N = 2H                                               # the whole wavelength
    # second half: mirror image of the first
    points = [x <= H + 1 ? x : 2H + 2 - x for x in 1:N]
    modes = [(j <= H ? j : j - N) for j in 0:(N - 1)]
    E = [cis(2π * mode * (x - 1) / N) for x in 1:N, mode in modes]
    return (;
        growth=maximum(
            real, _perturbation_spectrum(m, p, P, U, points, E, modes .* k .+ q)
        ),
        error=0.0,
    )
end

# Spectrum of the field equations linearised about pattern U, for perturbations
# expanded in the functions E (point × function) with wavenumbers ks, on the
# points of the half-wave given by their numbers. P: the inputs (point × input).
function _perturbation_spectrum(m::Model, p, P, U, points, E, ks)
    return eigvals!(_perturbation_matrix(m, p, P, U, points, E, ks))
end

# The matrix of that. With `rate`, a real growth rate λ, the inputs are those of
# perturbations that grow like e^{λt}, conduction delays exactly included: λ is then an
# eigenvalue of its own matrix.
function _perturbation_matrix(m::Model, p, P, U, points, E, ks; rate=nothing)
    n, N = size(U, 2), length(points)
    Ei = inv(E)
    tfs = if rate === nothing
        [input_transfers(m, p, abs(κ)) for κ in ks]
    else
        [
            [
                real(
                    sheet_symbol(
                        inp.kernel,
                        getproperty(p, inp.scale),
                        input_speed(inp, p),
                        abs(κ),
                        rate,
                    )[1],
                ) for inp in m.inputs
            ] for κ in ks
        ]
    end
    ni = length(m.inputs)
    nz = [n_states(tfs[1][j]) for j in 1:ni]
    A = zeros(eltype(E), n * N + N * sum(nz; init=0), n * N + N * sum(nz; init=0))
    rows(i) = ((i - 1) * N + 1):(i * N)
    Bs = _matrices(x -> m.input_jac_oop(U[x, :], P[x, :], p), points)
    Ss = _matrices(x -> m.source_jac_oop(U[x, :], p), points)
    Js = _matrices(x -> m.local_jac_oop(U[x, :], P[x, :], p), points)
    for x in 1:N
        for i in 1:n, l in 1:n
            A[(i - 1) * N + x, (l - 1) * N + x] += Js[x][i, l]
        end
    end
    off = n * N
    for j in 1:ni
        if nz[j] == 0
            K = E * ([tf[j] for tf in tfs] .* Ei)
            for i in 1:n, l in 1:n
                A[rows(i), rows(l)] .+=
                    [B[i, j] for B in Bs] .* K .* permutedims([S[j, l] for S in Ss])
            end
            continue
        end
        for (c, tf) in enumerate(tfs)
            a, b, cc = realize(tf[j]...)
            z = (off + (c - 1) * nz[j] + 1):(off + c * nz[j])
            A[z, z] .= a
            for l in 1:n, x in 1:N
                s = Ss[x][j, l]
                if !iszero(s)
                    A[z, (l - 1) * N + x] .+= b .* (Ei[c, x] * s)
                end
            end
            for i in 1:n, x in 1:N
                β = Bs[x][i, j]
                if !iszero(β)
                    A[(i - 1) * N + x, z] .+= (β * E[x, c]) .* cc
                end
            end
        end
        off += N * nz[j]
    end
    for (i, D) in enumerate(diffusion_coefficients(m, p))
        if !iszero(D)
            A[rows(i), rows(i)] .-= D .* (E * (ks .^ 2 .* Ei))
        end
    end
    return A
end

# The growth rate λ near `start` of a perturbation with conduction delays, from λ =
# eigenvalue(matrix(λ))
function _delayed_growth(matrix, start; tol=1e-7)
    λ, v = start, nothing
    for _ in 1:30
        A = matrix(λ)
        if v === nothing
            v = randn(Random.MersenneTwister(1), size(A, 1))
        end
        # inverse iteration for the eigenvalue nearest to λ
        F, μ = lu(A - (λ + 1e-9) * I), λ
        for _ in 1:20
            w = F \ v
            new = λ + 1e-9 + dot(v, v) / dot(v, w)
            v = w ./ norm(w)
            if abs(new - μ) < tol / 10
                μ = new
                break
            end
            μ = new
        end
        abs(μ - λ) < tol && return μ
        λ = μ
    end
    return NaN
end

# --------------------------------------------------------------------------
# Stability on a sheet, without conduction delays

"Parameters `p` with every conduction speed infinite. Static patterns are the same."
function without_delays(m::Model, p)
    speeds = unique(inp.speed for inp in m.inputs if !isnothing(inp.speed))
    return merge(p, NamedTuple(s => Inf for s in speeds))
end

"""
    stripe_growth(m, p, k, U; n_wavelengths = 6)

Growth rate (largest real part) of perturbations of straight stripes `U` of
wavenumber `k` on a sheet, sliding excluded: every perturbation with
wavenumber jk/`n_wavelengths` along the stripes, up to 1.2k, that across them repeats with
every stripe or every second one. This covers bending, breaking up and turning into spots or
holes. `p` must be without conduction delays ([`without_delays`](@ref)): real growth rates
change sign at the same place with them, oscillating ones may not.
"""
function stripe_growth(m::Model, p, k, U; n_wavelengths=6)
    return _stripe_growth(m, p, k, U; n_wavelengths).growth
end

# The growth rate of `stripe_growth`, split in `bending` (every stripe shifts the same way,
# by an amount that varies along it) and `breaking` (the rest: stripes that break up, pinch
# or merge); and `error`, the size of the eigenvalue of sliding, which is zero apart from
# the error of the grid. All of these move the edges of the stripes, so the grid shifts
# their growth rates by about the same amount, which is taken off (checked with twice the
# cosines on the sharp-edged stripes of gap-ii: a tenth to a fifth of it is left, and much
# less for bending). With `quick`, stops at the first perturbation that clearly breaks them,
# with bending NaN.
function _stripe_growth(m::Model, p, k, U; n_wavelengths=6, quick=false)
    growth = _stripe_blocks(m, p, k, U)
    slide = growth(2, 0.0; slide=true)
    qs = [j * k / n_wavelengths for j in 0:floor(Int, 1.2n_wavelengths)]
    breaking = -Inf
    for q in qs, b in (1, 3, 4)
        breaking = max(breaking, growth(b, q) - slide)
        quick &&
            breaking > 0.5abs(slide) &&
            return (; growth=breaking, breaking, bending=NaN, error=abs(slide))
    end
    bending = maximum(growth(2, q) - slide for q in qs[2:end])
    # perturbations of the stripes' own period that are not a slide
    breaking = max(breaking, growth(2, 0.0; others=true) - slide)
    return (; growth=max(breaking, bending), breaking, bending, error=abs(slide))
end

# Whether, and how fast, stripes start to bend: only the slow bends of `_stripe_growth`
function _bend_growth(m::Model, p, k, U; n_wavelengths=6)
    growth = _stripe_blocks(m, p, k, U)
    slide = growth(2, 0.0; slide=true)
    return maximum(
        growth(2, j * k / n_wavelengths) - slide for j in 1:max(1, n_wavelengths ÷ 2)
    )
end

# A function (block, q) -> largest real part for perturbations with wavenumber q along the
# stripes. The blocks: 1 and 2 repeat with every stripe, 3 and 4 with every second one; 1
# and 3 are even, 2 and 4 odd about the middle of a stripe. Block 2 at q = 0 holds the
# slide: `slide` gives its eigenvalue, `others` the largest of the rest. With `delays`, the
# parameters with the conduction speeds, it is the rate of the same perturbation with delays
# (real rates only).
function _stripe_blocks(m::Model, p, k, U)
    H = size(U, 1) - 1
    P = _pattern_inputs(m, p, U, _static_kernels(m, p, HalfWave(k, H)))
    blocks = (
        ([cos(π * j * x / H) for x in 0:H, j in 0:H], 1:(H + 1), 0.0:H),
        ([sin(π * j * x / H) for x in 1:(H - 1), j in 1:(H - 1)], 2:H, 1.0:(H - 1)),
        (
            [cos(π * (j + 0.5) * x / H) for x in 0:(H - 1), j in 0:(H - 1)],
            1:H,
            0.5:(H - 0.5),
        ),
        (
            [sin(π * (j + 0.5) * x / H) for x in 1:H, j in 0:(H - 1)],
            2:(H + 1),
            0.5:(H - 0.5),
        ),
    )
    # the spectrum of block 2 at q = 0, needed twice
    still = Ref{Any}(nothing)
    return function (b, q; slide=false, others=false, delays=nothing)
        E, points, js = blocks[b]
        ks = sqrt.((k .* js) .^ 2 .+ q^2)
        spectrum() = _perturbation_spectrum(m, p, P, U, points, E, ks)
        if !slide && !others
            λ = argmax(real, spectrum())
            delays === nothing && return real(λ)
            abs(imag(λ)) < 1e-8 || error(
                "the growth rate with delays needs a perturbation that does not oscillate",
            )
            return _delayed_growth(
                rate -> _perturbation_matrix(m, delays, P, U, points, E, ks; rate), real(λ)
            )
        end
        if isnothing(still[])
            still[] = spectrum()
        end
        i = argmin(abs.(still[]))
        return slide ? real(still[][i]) : maximum(real, deleteat!(copy(still[]), i))
    end
end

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
    p,
    name,
    onset,
    k,
    u,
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
    p,
    name,
    onset,
    k,
    u,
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
    # the critical mode: null vector of the static k-matrix
    p0 = set_param(p, name, onset)
    ψ = homogeneous_inputs(m, u, p0)
    A = Matrix{Float64}(m.local_jac_oop(u, ψ, p0))
    for (j, inp) in enumerate(m.inputs)
        A .+=
            _static_transfer(inp, p0, k) .*
            (m.input_jac_oop(u, ψ, p0)[:, j] * m.source_jac_oop(u, p0)[j, :]')
    end
    A .-= Diagonal(Float64.(diffusion_coefficients(m, p0)) .* k^2)
    φ = svd(A).V[:, end]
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

    # pseudo-arclength in scaled coordinates
    w = vcat(repeat(1 ./ (max.(abs.(φ), 1e-6) .* base); inner=M) ./ sqrt(N), 1 / scale)
    pack(q) = vcat(vec(q.U), q.param)
    unit(ż) = normalize(w .* ż)
    # predict the point at distance h from q along its unit tangent t, and correct it with
    # Newton on the plane across t; the new tangent then points the same way along the
    # branch as t
    function arc(q, t, h)
        z = pack(q) .+ h .* t ./ w
        cn = t .* w
        s = _pattern_newton(m, p, name, g, reshape(z[1:N], M, n), z[N + 1], cn, dot(cn, z))
        return isnothing(s) ? nothing : (PatternPoint(s[2], s[1]), s[3], unit(s[4]))
    end
    folds, ended = Float64[], "the step limit"
    far_lo, far_hi = lo - (hi - lo) / 2, hi + (hi - lo) / 2
    # a parameter that has a sign keeps it
    if lo >= 0
        far_lo = max(far_lo, 0.0)
    end
    if hi <= 0
        far_hi = min(far_hi, 0.0)
    end
    t = unit(ż)
    h, hmax = norm(w .* (pack(pts[2]) .- pack(pts[1]))), max_step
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
            if isnothing(f) && t[end] * (q.param - pts[end].param) > 0
                f = PatternPoint(q.param, q.U)
            elseif isnothing(f)
                f = PatternPoint(pts[end].param, pts[end].U)
            end
            push!(folds, f.param)
            push!(pts, f)
        end
        if g.T[2, :]' * q.U[:, r] < ε / 2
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
            h = min(1.4h, hmax)
        end
    end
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
function _tail(g::HalfWave, U)
    coef = maximum(abs.(g.T * U); dims=2)
    return maximum(coef[(end - 1):end]) / maximum(coef[2:end])
end

# Growth rate of point q of a branch and the error of the grid in it
function _branch_growth(m::Model, p, br::PatternBranch, q)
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
function pattern_stability!(br::PatternBranch, L::Level, p; n_points=60)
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
says why there is no branch. On a sheet the conduction delays are left out
([`without_delays`](@ref)).
"""
function follow_patterns(
    m::Model, p, name, onsets, range; edges=Float64[], n_harmonics=16, max_steps=400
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
