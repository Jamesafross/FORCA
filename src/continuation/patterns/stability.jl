# stability.jl
# Growth rates of disturbances of a static pattern: along the pattern, and bending or
# breaking the stripes on a sheet.

"""
    pattern_growths(m, p, k, U; n_wavelengths = 1)

Growth rates of a static pattern `U` (as in [`PatternPoint`](@ref)) of
wavenumber `k`: the largest real part of the spectrum of the linearised field
equations, delays included, one for each perturbation wavenumber
q = jk/`n_wavelengths`, j = 0…`n_wavelengths`÷2 (what fits a ring holding that many
wavelengths). The zero eigenvalue of sliding the pattern along is left out.
"""
function pattern_growths(
    m::Model, p::Parameters, k::Real, U::AbstractMatrix; n_wavelengths=1
)
    growths = zeros(n_wavelengths ÷ 2 + 1)
    Threads.@threads :dynamic for j in 0:(n_wavelengths ÷ 2)
        growths[j + 1] = _pattern_growth(m, p, k, U, j * k / n_wavelengths; slide=j == 0)
    end
    return growths
end

function _pattern_growth(m::Model, p::Parameters, k::Real, U::AbstractMatrix, q; slide)
    return _pattern_growth_and_error(m, p, k, U, q; slide).growth
end

# The growth rate and, where sliding is left out, `error` as in `_stripe_growth`
function _pattern_growth_and_error(
    m::Model, p::Parameters, k::Real, U::AbstractMatrix, q; slide
)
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
function _perturbation_spectrum(
    m::Model, p::Parameters, P, U::AbstractMatrix, points, E, ks::AbstractVector
)
    return eigvals!(_perturbation_matrix(m, p, P, U, points, E, ks))
end

# The matrix of that. With `rate`, a real growth rate λ, the inputs are those of
# perturbations that grow like e^{λt}, conduction delays exactly included: λ is then an
# eigenvalue of its own matrix.
function _perturbation_matrix(
    m::Model,
    p::Parameters,
    P,
    U::AbstractMatrix,
    points,
    E,
    ks::AbstractVector;
    rate=nothing,
)
    n, N = size(U, 2), length(points)
    Ei = inv(E)
    tfs = if rate === nothing
        [input_transfers(m, p, abs(κ)) for κ in ks]
    else
        [
            [
                real(
                    sheet_symbol(
                        input_kernel(inp, p),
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
            a, b, cc = realize(tf[j])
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
    D = diffusion_matrix(m, p)
    for l in 1:n, i in 1:n
        iszero(D[i, l]) || (A[rows(i), rows(l)] .-= D[i, l] .* (E * (ks .^ 2 .* Ei)))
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
function without_delays(m::Model, p::Parameters)
    changes = Pair{Symbol,Float64}[]
    for inp in m.inputs
        speed = inp.speed
        isnothing(speed) || push!(changes, speed => Inf)
    end
    return merge(p, changes)
end

"""
    stripe_growth(m, p, k, U; n_wavelengths = 6)

Growth rate (largest real part) of perturbations of straight stripes `U` of
wavenumber `k` in 2D, sliding excluded: every perturbation with
wavenumber jk/`n_wavelengths` along the stripes, up to 1.2k, that across them repeats with
every stripe or every second one. This covers bending, breaking up and turning into spots or
holes. `p` must be without conduction delays ([`without_delays`](@ref)): real growth rates
change sign at the same place with them, oscillating ones may not.
"""
function stripe_growth(m::Model, p::Parameters, k::Real, U::AbstractMatrix; n_wavelengths=6)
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
function _stripe_growth(
    m::Model, p::Parameters, k::Real, U::AbstractMatrix; n_wavelengths=6, quick=false
)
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

# A function (block, q) -> largest real part for perturbations with wavenumber q along the
# stripes. The blocks: 1 and 2 repeat with every stripe, 3 and 4 with every second one; 1
# and 3 are even, 2 and 4 odd about the middle of a stripe. Block 2 at q = 0 holds the
# slide: `slide` gives its eigenvalue, `others` the largest of the rest. With `delays`, the
# parameters with the conduction speeds, it is the rate of the same perturbation with delays
# (real rates only).
function _stripe_blocks(m::Model, p::Parameters, k::Real, U::AbstractMatrix)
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
