# delay_spectrum.jl
# Eigenvalues of linear delay differential equations
#
#   ẋ(t) = A₀ x(t) + Σⱼ Aⱼ x(t - τⱼ),
#
# the roots of the characteristic equation det Δ(λ) = 0 with
#
#   Δ(λ) = λ I - A₀ - Σⱼ Aⱼ e^{-λ τⱼ}.
#
# There are infinitely many roots but only finitely many to the right of
# any vertical line, so stability is decided by the rightmost ones. They are
# found in two steps:
#
# 1. Pseudospectral collocation of the infinitesimal generator (Breda, Maset
#    & Vermiglio, SIAM J. Sci. Comput. 2005): the state of the DDE is the
#    history segment on [-τ_max, 0], represented by its values at N + 1
#    Chebyshev points. The generator becomes one finite matrix whose
#    rightmost eigenvalues converge spectrally fast to the true roots. This
#    is plain dense linear algebra: no starting guesses and no missed roots
#    near the imaginary axis.
# 2. Each candidate is polished by Newton's method on Δ(λ) v = 0, which
#    makes it accurate to machine precision and gives its eigenvector.
#
# With no delays (or all delays zero) this is just eig(A₀ + Σ Aⱼ).

"""
    DelaySpectrumSettings(; n_nodes = 24, n_polish = 12)

Settings of [`delay_eigen`](@ref): number of Chebyshev collocation
intervals `n_nodes` per maximal delay (more nodes resolve faster
oscillating modes; 24 is plenty for modes with |λ| τ_max ≲ 40) and the
number of rightmost eigenvalues polished by Newton's method. Set in the
`[delays]` section of the parameter file.
"""
Base.@kwdef struct DelaySpectrumSettings
    n_nodes::Int = 24
    n_polish::Int = 12
end

function delay_spectrum_settings(cfg::AbstractDict)
    s = _section(cfg, "delays")
    return DelaySpectrumSettings(;
        n_nodes=Int(get(s, "n_nodes", 24)), n_polish=Int(get(s, "n_polish", 12))
    )
end

"""
Chebyshev points x_i = cos(πi/N), i = 0..N, and the differentiation matrix (Trefethen,
Spectral Methods in MATLAB).
"""
function chebyshev_differentiation(N)
    N == 0 && return [1.0], zeros(1, 1)
    x = [cos(π * i / N) for i in 0:N]
    c = [(i == 0 || i == N ? 2.0 : 1.0) * (-1)^i for i in 0:N]
    D = zeros(N + 1, N + 1)
    for i in 1:(N + 1), j in 1:(N + 1)
        i == j && continue
        D[i, j] = (c[i] / c[j]) / (x[i] - x[j])
    end
    for i in 1:(N + 1)
        D[i, i] = -sum(D[i, :])
    end
    return x, D
end

"""
Values at `x̂` of the Lagrange basis polynomials on Chebyshev points `x` (barycentric
formula).
"""
function chebyshev_basis(x, x̂)
    N = length(x) - 1
    w = [(i == 0 || i == N ? 0.5 : 1.0) * (-1)^i for i in 0:N]
    j = findfirst(xi -> abs(xi - x̂) < 1e-14, x)
    if !isnothing(j)
        ℓ = zeros(N + 1)
        ℓ[j] = 1.0
        return ℓ
    end
    t = w ./ (x̂ .- x)
    return t ./ sum(t)
end

"""
    characteristic_matrix(A₀, As, τs, λ)

Δ(λ) = λI - A₀ - Σⱼ Aⱼ e^{-λτⱼ}.
"""
function characteristic_matrix(A0, As, τs, λ)
    Δ = λ * I - complex.(A0)
    for (A, τ) in zip(As, τs)
        Δ .-= exp(-λ * τ) .* A
    end
    return Δ
end

"Δ'(λ) = I + Σⱼ τⱼ Aⱼ e^{-λτⱼ}."
function characteristic_derivative(A0, As, τs, λ)
    d = Matrix{ComplexF64}(I, size(A0)...)
    for (A, τ) in zip(As, τs)
        d .+= (τ * exp(-λ * τ)) .* A
    end
    return d
end

"""
    generator_matrix(A₀, As, τs, N)

Chebyshev collocation (N + 1 points on [-τ_max, 0]) of the infinitesimal
generator of ẋ = A₀x + Σ Aⱼ x(t - τⱼ). Block 1 is the value at θ = 0.
"""
function generator_matrix(A0, As, τs, N)
    n = size(A0, 1)
    τmax = maximum(τs)
    x, D = chebyshev_differentiation(N)
    G = zeros(eltype(A0), n * (N + 1), n * (N + 1))
    blk(i) = ((i - 1) * n + 1):(i * n)
    # rows 2..N+1: derivative of the history, d/dθ = (2/τmax) d/dx
    for i in 2:(N + 1), j in 1:(N + 1)
        D[i, j] == 0 && continue
        for r in 1:n
            G[(i - 1) * n + r, (j - 1) * n + r] = 2 * D[i, j] / τmax
        end
    end
    # row 1: the DDE itself at θ = 0
    G[blk(1), blk(1)] .+= A0
    for (A, τ) in zip(As, τs)
        ℓ = chebyshev_basis(x, 1 - 2τ / τmax)
        for j in 1:(N + 1)
            ℓ[j] == 0 && continue
            G[blk(1), blk(j)] .+= ℓ[j] .* A
        end
    end
    return G
end

"""
    polish_root(A₀, As, τs, λ, v; iters = 30, tol = 1e-12)

Newton's method on Δ(λ)v = 0, cᴴv = 1 from the guess `(λ, v)`. Returns
`(λ, v, converged)`.
"""
function polish_root(A0, As, τs, λ, v; iters=30, tol=1e-12)
    n = size(A0, 1)
    v = ComplexF64.(v)
    nv = norm(v)
    nv == 0 && return λ, v, false
    v ./= nv
    c = copy(v)
    λ = ComplexF64(λ)
    scale = 1 + opnorm(A0, 1) + sum((opnorm(A, 1) for A in As); init=0.0)
    for _ in 1:iters
        Δ = characteristic_matrix(A0, As, τs, λ)
        r = [Δ * v; dot(c, v) - 1]
        norm(r) <= tol * scale && return λ, v, true
        Jm = [Δ characteristic_derivative(A0, As, τs, λ) * v; c' 0]
        δ = try
            Jm \ r
        catch
            return λ, v, false
        end
        all(isfinite, δ) || return λ, v, false
        v .-= δ[1:n]
        λ -= δ[end]
    end
    res = norm(characteristic_matrix(A0, As, τs, λ) * v) / max(norm(v), 1e-300)
    return λ, v, res <= 1e-8 * scale
end

"""
    delay_eigen(A₀, As, τs; settings = DelaySpectrumSettings(), nev = settings.n_polish, growing = false)

Rightmost roots of det(λI - A₀ - Σⱼ Aⱼ e^{-λτⱼ}) = 0 with their
eigenvectors (columns of `V`, length n), sorted by decreasing real part.
Returns `(λs, V)` with at least `nev` values; `growing` adds every root with Re λ > 0. Delays that are zero are
folded into A₀; with no positive delay this is the eigen-decomposition of
A₀ + Σ Aⱼ.
"""
function delay_eigen(
    A0, As, τs; settings=DelaySpectrumSettings(), nev=settings.n_polish, growing=false
)
    n = size(A0, 1)
    # complex for a mode that is carried along in space (advection)
    A0 = A0 isa AbstractMatrix{<:Complex} ? Matrix{ComplexF64}(A0) : Matrix{Float64}(A0)
    keep = Int[]
    for (j, τ) in enumerate(τs)
        τ < 0 && error("Negative delay τ = $τ")
        τ == 0 ? (A0 = A0 .+ As[j]) : push!(keep, j)
    end
    As, τs = [Matrix{Float64}(As[j]) for j in keep], Float64[τs[j] for j in keep]
    if isempty(τs) || all(A -> iszero(A), As)
        A = A0 .+ (isempty(As) ? 0.0 : sum(As))
        F = eigen(A)
        o = sortperm(F.values; by=real, rev=true)
        return ComplexF64.(F.values[o]), ComplexF64.(F.vectors[:, o])
    end
    G = generator_matrix(A0, As, τs, settings.n_nodes)
    μ = eigvals(G)
    o = sortperm(μ; by=real, rev=true)
    npol = max(nev, settings.n_polish) + (growing ? count(z -> real(z) > 0, μ) : 0)
    npol = min(npol, length(o))
    λs, V = ComplexF64[], Vector{ComplexF64}[]
    for i in o[1:npol]
        λ0 = μ[i]
        # starting vector: the (near) null vector of Δ(λ₀)
        v0 = svd(characteristic_matrix(A0, As, τs, λ0)).V[:, end]
        λ, v, ok = polish_root(A0, As, τs, λ0, v0)
        ok || continue
        # a root's conjugate is a root too if A₀ is real; keep each once
        any(x -> abs(x - λ) <= 1e-8 * (1 + abs(λ)), λs) && continue
        push!(λs, λ)
        push!(V, v)
        if eltype(A0) <: Real &&
            abs(imag(λ)) > 1e-10 * (1 + abs(λ)) &&
            !any(x -> abs(x - conj(λ)) <= 1e-8 * (1 + abs(λ)), λs)
            push!(λs, conj(λ))
            push!(V, conj.(v))
        end
    end
    # fall back on the collocation values if polishing lost some
    for i in o
        length(λs) >= nev && break
        any(x -> abs(x - μ[i]) <= 1e-6 * (1 + abs(μ[i])), λs) && continue
        push!(λs, μ[i])
        push!(V, svd(characteristic_matrix(A0, As, τs, μ[i])).V[:, end])
    end
    p = sortperm(λs; by=real, rev=true)
    return λs[p], reduce(hcat, V[p])
end

"Rightmost roots of the characteristic equation (see [`delay_eigen`](@ref))."
delay_eigvals(A0, As, τs; kw...) = delay_eigen(A0, As, τs; kw...)[1]
