# equations.jl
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

Half a wavelength of a pattern of wavenumber `k` (in 2D: of straight stripes), resolved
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
function HalfWave(k::Real, H)
    θ = π .* (0:H) ./ H
    C = [cos(m * t) for t in θ, m in 0:H]
    return HalfWave(Float64(k), H, θ ./ k, C, inv(C))
end

"""
Transfer function of an input at wavenumber `k` for something that does not move: a number.
"""
function _static_transfer(inp::FieldInput, p::Parameters, k::Real)
    return (inp.dimension == 2 ? sheet_transfer : kernel_transfer)(
        input_kernel(inp, p), getproperty(p, inp.scale), Inf, k
    )
end

# Convolution with each input's kernel as a matrix on the half-wave points
function _static_kernels(m::Model, p::Parameters, g::HalfWave)
    return [
        begin
            W = [_static_transfer(inp, p, j * g.k) for j in 0:g.H]
            g.C * (W .* g.T)
        end for inp in m.inputs
    ]
end

_n_inputs(m::Model) = max(length(m.inputs), 1)

# Inputs ψ at every point (point × input) of the pattern U (point × variable)
function _pattern_inputs(m::Model, p::Parameters, U::AbstractMatrix, Ks)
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

# With advection patterns move
function _check_standing(m::Model)
    return has_advection(m) && error(
        "Patterns move in a model with advection: follow them with forca continue wave"
    )
end

"Residual of the static pattern equations; `U` is point × variable."
function pattern_residual(m::Model, p::Parameters, g::HalfWave, U::AbstractMatrix)
    P = _pattern_inputs(m, p, U, _static_kernels(m, p, g))
    F, du = similar(U), zeros(size(U, 2))
    for x in axes(U, 1)
        m.local_rhs_iip(du, U[x, :], P[x, :], p)
        F[x, :] .= du
    end
    _check_standing(m)
    D = diffusion_matrix(m, p)
    any(!iszero, D) && (F .-= (g.C * ((g.k .* (0:g.H)) .^ 2 .* (g.T * U))) * transpose(D))
    return F
end

# The matrices of a model function at every point of a pattern, as plain arrays: the
# function's own type is not known to the compiler, so loops over what it returns would be
# slow
_matrices(f, points)::Vector{Matrix{Float64}} = [Matrix{Float64}(f(x)) for x in points]

# Jacobian of `pattern_residual`; with ! written into J
function _pattern_jacobian(m::Model, p::Parameters, g::HalfWave, U::AbstractMatrix)
    return _pattern_jacobian!(zeros(length(U), length(U)), m, p, g, U)
end
function _pattern_jacobian!(J, m::Model, p::Parameters, g::HalfWave, U::AbstractMatrix)
    M, n = size(U)
    Ks = _static_kernels(m, p, g)
    P = _pattern_inputs(m, p, U, Ks)
    fill!(J, 0.0)
    Bs = _matrices(x -> m.input_jac_oop(U[x, :], P[x, :], p), 1:M)
    Ss = _matrices(x -> m.source_jac_oop(U[x, :], p), 1:M)
    _add_pattern_terms!(
        J, _matrices(x -> m.local_jac_oop(U[x, :], P[x, :], p), 1:M), Bs, Ss, Ks, M, n
    )
    D = diffusion_matrix(m, p)
    rows(i) = ((i - 1) * M + 1):(i * M)
    for j in 1:n, i in 1:n
        iszero(D[i, j]) && continue
        J[rows(i), rows(j)] .-= D[i, j] .* (g.C * ((g.k .* (0:g.H)) .^ 2 .* g.T))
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
pattern's own spectrum for perturbations of its period, sliding excluded; in 2D also
those that break up stripes), `bending`, in 2D, the growth rate of slow bends of the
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
function PatternPoint(param, U::AbstractMatrix, growth, uniform_growth, uniform)
    return PatternPoint(param, U, growth, NaN, uniform_growth, uniform)
end
PatternPoint(param, U::AbstractMatrix) = PatternPoint(param, U, NaN, NaN, Float64[])

# Newton for (U, parameter) with one extra linear condition c·z = d on
# z = [vec(U); parameter]. Returns (U, value, iterations, tangent) or nothing. The tangent
# is the direction ż of the branch: F_U U̇ + F_v v̇ = 0, with the length and sign that make
# c·ż = 1. It costs one more solve with the last matrix of Newton, which is that of the
# solution.
function _pattern_newton(
    m::Model,
    p::Parameters,
    name,
    g::HalfWave,
    U::AbstractMatrix,
    v,
    c,
    d;
    max_iter=12,
    tol=1e-11,
)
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
_amplitude(U::AbstractMatrix, r) = (maximum(view(U, :, r)) - minimum(view(U, :, r))) / 2
