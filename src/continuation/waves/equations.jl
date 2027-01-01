# equations.jl
# Travelling waves of fixed shape and speed, followed along a parameter round
# their folds, and their stability (forca continue wave).
#
# A wave u(x, t) = U(x - st) of wavenumber k is a steady state in the frame
# that moves with it, so nothing is simulated: shape and speed are solved for
# together with Newton's method,
#
#   0 = s U'(ξ) + f(U(ξ), ψ(ξ)),   ψ_j = w_j ⊗ s_j(U)   (delays included),
#
# in a PDE with D U'' + C U' for diffusion and advection.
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
WaveGrid(k::Real, H) = WaveGrid(Float64(k), H, collect(0:2H) .* (2π / k / (2H + 1)))
n_points(g::WaveGrid) = 2g.H + 1

# Derivative along ξ of every column
function _wave_slope(g::WaveGrid, U::AbstractMatrix)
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
function WaveSplit(m::Model, p::Parameters)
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
function _wave_transfer(inp::FieldInput, p::Parameters, k::Real, λ)
    return evaluate_transfer(
        kernel_transfer(
            input_kernel(inp, p), getproperty(p, inp.scale), input_speed(inp, p), k
        ),
        λ,
    )
end

# For each harmonic h of `hs`, the matrix from [core variables; sources] to [linear
# variables; inputs] in the frame of a wave of speed s, for something that grows like e^{μt
# + iqξ} there (the wave itself: μ = q = 0). `coupled = false` leaves the inputs out.
function _wave_response(
    m::Model, p::Parameters, g::WaveGrid, sp::WaveSplit, s, hs; μ=0.0, q=0.0, coupled=true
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
function _wave_constant(m::Model, p::Parameters, sp::WaveSplit)
    isempty(sp.linear) && return Float64[]
    u, ψ, f = zeros(n_variables(m)), zeros(max(length(m.inputs), 1)), zeros(n_variables(m))
    m.local_rhs_iip(f, u, ψ, p)
    return -(m.local_jac_oop(u, ψ, p)[sp.linear, sp.linear] \ f[sp.linear])
end

# All variables (point × variable) and inputs of a wave from its core variables
function _wave_fields(
    m::Model, p::Parameters, g::WaveGrid, sp::WaveSplit, Uc::AbstractMatrix, s
)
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
function _wave_sources(m::Model, p::Parameters, U::AbstractMatrix)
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
function wave_residual(m::Model, p::Parameters, g::WaveGrid, U::AbstractMatrix, s)
    isempty(m.inputs) && return _wave_local(m, p, g, U, zeros(size(U, 1), 1), s)
    Ŝ = FFTW.rfft(_wave_sources(m, p, U), 1)
    for (j, inp) in enumerate(m.inputs), h in 0:g.H
        Ŝ[h + 1, j] *= _wave_transfer(inp, p, h * g.k, -im * h * g.k * s)
    end
    return _wave_local(m, p, g, U, FFTW.irfft(Ŝ, n_points(g), 1), s)
end
function _wave_local(m::Model, p::Parameters, g::WaveGrid, U::AbstractMatrix, P, s)
    F = s .* _wave_slope(g, U)
    du = zeros(size(U, 2))
    for x in axes(U, 1)
        m.local_rhs_iip(du, U[x, :], P[x, :], p)
        F[x, :] .+= du
    end
    D = diffusion_matrix(m, p)
    any(!iszero, D) && (F .+= _wave_slope(g, _wave_slope(g, U)) * transpose(D))
    has_advection(m) && (F .+= _wave_slope(g, U) * transpose(advection_matrices(m, p)[1]))
    return F
end

# Residual of the core variables alone, the linear ones being solved for exactly
function _core_residual(
    m::Model, p::Parameters, g::WaveGrid, sp::WaveSplit, Uc::AbstractMatrix, s
)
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
function WaveLinear(
    m::Model, p::Parameters, g::WaveGrid, sp::WaveSplit, Uc::AbstractMatrix, s
)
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
    D, C = diffusion_matrix(m, L.p), advection_matrices(m, L.p)[1]
    slopes = im .* (g.k .* hs .+ q)
    K = zeros(T, N, N)
    for (a, i) in enumerate(sp.core)
        J[rows(a), rows(a)] .+= _circulant!(
            K, (L.s + C[i, i]) .* slopes .+ D[i, i] .* slopes .^ 2 .- μ
        )
        for (b, l) in enumerate(sp.core)
            for x in 1:N
                J[(a - 1) * N + x, (b - 1) * N + x] += L.Js[x][i, l]
            end
            (l == i || (iszero(D[i, l]) && iszero(C[i, l]))) && continue
            J[rows(a), rows(b)] .+= _circulant!(
                K, C[i, l] .* slopes .+ D[i, l] .* slopes .^ 2
            )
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
