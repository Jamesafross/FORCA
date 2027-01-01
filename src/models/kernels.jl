# kernels.jl
# Spatial kernels as transfer functions in the growth rate λ.
#
# A field input  ψ(x, t) = ∫ w(x - y) s(y, t - |x - y|/c) dy  responds to a
# perturbation s = e^{λt + ikx} with  ψ = Ŵ(k, λ) s, where
#   Ŵ(k, λ) = ∫ w(x) e^{-λ|x|/c} e^{-ikx} dx.
# For the kernels below Ŵ is a RATIONAL function of λ (with B = 1 + σλ/c and
# q = σk), so it can be realised as a small linear system
#   ż = A z + b s,   ψ = c·z,
# i.e. the conduction delays become a few extra linear states. The spectrum
# at each wavenumber is then the eigenvalues of one finite matrix: no root
# finding and no missed roots.
#
#   exponential  w = e^{-|x|/σ}/(2σ)              Ŵ = B / (B² + q²)                    ∫w = 1
#   wizard_hat   w = (|x|/σ - 1) e^{-|x|/σ}/σ     Ŵ = 2(B²-q²)/(B²+q²)² - 2B/(B²+q²)   ∫w = 0
#   gaussian     w = e^{-x²/2σ²}/(σ√2π)           Ŵ = e^{-q²/2}  (no delays only)      ∫w = 1
#   local        w = δ(x)                         Ŵ = 1                                ∫w = 1
#
# With c = Inf (no delays) B = 1 and Ŵ is just a number for each k.
# A scale σ = 0 is allowed: the kernel shrinks to a point (local) and Ŵ = Ŵ(0, 0).
#
# On a sheet (two space dimensions, `field.dimension = 2`) x becomes the
# distance r, and each kernel keeps its shape and its total weight:
#
#   exponential  w = e^{-r/σ}/(2πσ²)              Ŵ = B / (B² + q²)^{3/2}              ∫w = 1
#   wizard_hat   w = 2(r/2σ - 1) e^{-r/σ}/(2πσ²)  Ŵ = (2B²-q²)/(B²+q²)^{5/2}
#                                                     - 2B/(B²+q²)^{3/2}              ∫w = 0
#   gaussian     w = e^{-r²/2σ²}/(2πσ²)           Ŵ = e^{-q²/2}  (no delays only)      ∫w = 1
#
# The fractional powers are not rational in λ. They are the average over
# directions θ of the rational 1D responses to a plane wave,
#   B/(B²+q²)^{3/2} = ⟨1/(B + iq cos θ)²⟩,
#   (2B²-q²)/(B²+q²)^{5/2} = 2⟨1/(B + iq cos θ)³⟩,
# because J₀(z) = ⟨e^{-iz cos θ}⟩. A few equally spaced directions give a
# linear system that is accurate for long waves only. The simulation uses four
# decaying waves instead (FITTED_WAVES), which serve all wavenumbers; the
# dispersion relation uses the closed form (field_2d.jl).

"Kernel types built into Forca. A model file can add its own ([`KernelFormula`](@ref))."
const KERNELS = (:exponential, :wizard_hat, :gaussian, :local)

"Total weight ∫w dx = Ŵ(0, 0) of a kernel: 0 for the balanced wizard hat, 1 otherwise."
kernel_weight(kind::Symbol) = kind == :wizard_hat ? 0.0 : 1.0

function _pmul(a, b)
    return [
        sum(a[i] * b[n - i + 1] for i in max(1, n - length(b) + 1):min(n, length(a))) for
        n in 1:(length(a) + length(b) - 1)
    ]
end
function _padd(a, b)
    n = max(length(a), length(b))
    return [(i <= length(a) ? a[i] : 0.0) + (i <= length(b) ? b[i] : 0.0) for i in 1:n]
end

"""
    kernel_transfer(kind, σ, c, k)

Ŵ(k, λ) for a kernel of type `kind` with scale `σ`, conduction speed `c` and
wavenumber `k`. Returns a plain number when there are no delays (`c = Inf`,
or kernels without delays), otherwise `(N, D)`: numerator and denominator
coefficients in ascending powers of λ.
"""
function kernel_transfer(kind::Symbol, σ, c, k)
    q = σ * k
    kind == :local && return 1.0
    if kind == :gaussian
        isinf(c) || error(
            "The gaussian kernel has no rational transfer function with delays; use c = Inf or an exponential / wizard_hat kernel",
        )
        return exp(-q^2 / 2)
    end
    if isinf(c)
        B = 1.0
        return if kind == :exponential
            B / (B^2 + q^2)
        else
            2(B^2 - q^2) / (B^2 + q^2)^2 - 2B / (B^2 + q^2)
        end
    end
    B = [1.0, σ / c]                 # B = 1 + σλ/c
    Bq = _padd(_pmul(B, B), [q^2])   # B² + q²
    kind == :exponential && return (B, Bq)
    N = _padd(2 .* _padd(_pmul(B, B), [-q^2]), -2 .* _pmul(B, Bq))
    return (N, _pmul(Bq, Bq))
end

"""
    StateSpace(A, b, c)

Linear system ż = A z + b·input, output = c·z: the form [`realize`](@ref)
gives, and that of a delayed kernel on a sheet ([`sheet_transfer`](@ref)).
"""
struct StateSpace{T<:Real}
    A::Matrix{T}
    b::Vector{T}
    c::Vector{T}
end
function StateSpace(A, b, c)
    T = promote_type(eltype(A), eltype(b), eltype(c))
    return StateSpace{T}(A, b, c)
end

"Number of linear states a transfer function needs (0 for a plain number)."
n_states(tf::Number) = 0
n_states(tf::Tuple) = length(tf[2]) - 1
n_states(tf::StateSpace) = length(tf.b)

# On a sheet, Ŵ(k, λ) of a delayed kernel is a Laplace transform that contains the Bessel
# function J₀(kct), which is not that of a finite linear system. Two ways to write J₀(z) as
# a sum Σ Re(w e^{-az}), each term of which is one:
#   a = i cos θ, plane waves in evenly spaced directions θ: exact for many of them, but
#   short waves need very many;
#   FITTED_WAVES: four decaying waves that serve all wavenumbers. They minimise the error
#   of Ŵ(k, λ) for σk up to 300 and λ on the imaginary axis, and `static_correction` makes
#   λ = 0 exact. The error left (exponential kernel; wizard hat) is at most
#   0.0001; 0.0002 for σk < 4, 0.0045; 0.007 up to 60 and 0.009 up to 300. The
#   largest errors are in narrow peaks at ω = ck, where waves travel at the conduction
#   speed. test/sheet_kernels.jl checks these numbers, and sheet_solver.jl compares a run
#   with one that keeps the history.
const FITTED_WAVES = (
    a=[
        0.08292216884499974 - 0.9985678512515416im,
        0.881986176051302 - 0.5295247284575055im,
        0.00775575641996158 - 1.0002706831357653im,
        0.3326658890163164 - 0.9530436296503421im,
    ],
    w=[
        0.15303753698733039 - 0.1436530348490585im,
        0.46774786322623946 - 0.1347314326568814im,
        0.1127922211138735 - 0.11535587421266263im,
        0.2662188937496609 - 0.19676687227596967im,
    ] ./ 0.9997965150771042,
)

"""
The exponents `a` and weights `w` of the waves of a delayed sheet kernel: `directions` plane
waves, or `FITTED_WAVES` for 0.
"""
function kernel_waves(directions)
    return if directions == 0
        FITTED_WAVES
    else
        (a=im .* direction_cosines(directions), w=fill(complex(1 / directions), directions))
    end
end

# Factor that makes the fitted waves exact for a static pattern of wavenumber q/σ. The
# wizard hat has Ŵ(0, 0) = 0, which the fit keeps, and needs none.
function static_correction(kind, q, directions)
    directions == 0 && kind == :exponential || return 1.0
    fitted = sum(real(w / (1 + q * a)^2) for (a, w) in zip(FITTED_WAVES.a, FITTED_WAVES.w))
    return (1 + q^2)^-1.5 / fitted
end

"cos θ of the `n` directions in the first quadrant (θ and π - θ are handled together)."
direction_cosines(n) = [cos(π * (d - 0.5) / 2n) for d in 1:n]

"""
Stages of the cascade that realises one wave of a delayed sheet kernel: 2 or 3 powers of
1/(B + aq).
"""
sheet_stages(kind::Symbol) = kind == :wizard_hat ? 3 : 2

"Weights of the stages in the input ψ, to be multiplied by the weight of each wave."
sheet_stage_weights(kind::Symbol) = kind == :wizard_hat ? (0.0, -2.0, 2.0) : (0.0, 1.0)

"""
    sheet_transfer(kind, σ, c, k; directions = 0)

Ŵ(k, λ) on a sheet (two space dimensions). A plain number without delays;
with a finite conduction speed `c`, a [`StateSpace`](@ref) with four fitted waves
(`directions = 0`; error below 0.0002 for σk < 4 and 0.009 for any k, none for static patterns), or that averages the
plane-wave response over `directions` angles in a quarter turn. Use [`sheet_symbol`](@ref)
for the exact value.
"""
function sheet_transfer(kind::Symbol, σ, c, k; directions=0)
    kind == :local && return 1.0
    if kind == :gaussian || isinf(c)
        kind == :gaussian && return kernel_transfer(kind, σ, c, k)   # same Ŵ as in 1D
        return real(sheet_symbol(kind, σ, c, k, 0.0)[1])
    end
    q, γ, ns = σ * k, c / σ, sheet_stages(kind)
    w = sheet_stage_weights(kind)
    waves, exact = kernel_waves(directions), static_correction(kind, q, directions)
    n = 2ns * length(waves.a)
    A, b, cv = zeros(n, n), zeros(n), zeros(n)
    for (d, a) in enumerate(waves.a), s in 1:ns
        # real part of stage s; the imaginary part follows it
        re = 2ns * (d - 1) + 2s - 1
        A[re, re] = A[re + 1, re + 1] = -γ * (1 + q * real(a))
        A[re, re + 1] = γ * q * imag(a)
        A[re + 1, re] = -γ * q * imag(a)
        if s == 1
            b[re] = γ
        else
            A[re, re - 2] = A[re + 1, re - 1] = γ
        end
        cv[re], cv[re + 1] = exact * w[s] * real(waves.w[d]),
        -exact * w[s] * imag(waves.w[d])
    end
    return StateSpace(A, b, cv)
end

"""
    sheet_symbol(kind, σ, c, k, λ)

Exact Ŵ(k, λ) on a sheet and its derivative ∂Ŵ/∂λ, for Re λ > -c/σ (where
the delayed integral converges).
"""
function sheet_symbol(kind::Symbol, σ, c, k, λ)
    q2 = (σ * k)^2
    kind == :local && return complex(1.0), complex(0.0)
    if kind == :gaussian
        return complex(kernel_transfer(kind, σ, c, k)), complex(0.0)
    end
    dB = isinf(c) ? 0.0 : σ / c
    B = complex(1 + dB * λ)
    D = B^2 + q2
    rD = 1 / sqrt(D)
    W, dW = B * rD^3, (q2 - 2B^2) * rD^5
    if kind == :wizard_hat
        W, dW = (2B^2 - q2) * rD^5 - 2W, 3B * (3q2 - 2B^2) * rD^7 - 2dW
    end
    return W, dW * dB
end

"""
    evaluate_transfer(tf, λ)

Value of a transfer function from [`kernel_transfer`](@ref) at complex `λ`.
"""
evaluate_transfer(tf::Number, λ) = tf
evaluate_transfer(tf::Tuple, λ) = evalpoly(λ, tf[1]) / evalpoly(λ, tf[2])

evaluate_transfer(tf::StateSpace, λ) = sum(tf.c .* ((λ * I - tf.A) \ complex.(tf.b)))

"""
    realize(N, D)
    realize(tf)

State-space form `(A, b, c)` of the strictly proper transfer function
N(λ)/D(λ) (controllable canonical form): ż = A z + b·input, output = c·z.
"""
realize(tf::StateSpace) = (tf.A, tf.b, tf.c)
realize(tf::Tuple) = realize(tf...)
function realize(N, D)
    D = copy(D)
    while abs(D[end]) == 0
        pop!(D)
    end
    n = length(D) - 1
    lead = D[end]
    d = D ./ lead
    num = N ./ lead
    count(!iszero, num[(n + 1):end]) == 0 ||
        error("transfer function is not strictly proper")
    T = promote_type(eltype(d), eltype(num))
    A = zeros(T, n, n)
    for i in 1:(n - 1)
        A[i, i + 1] = 1.0
    end
    A[n, :] .= -d[1:n]
    b = zeros(n)
    b[n] = 1.0
    cvec = zeros(T, n)
    cvec[1:min(n, length(num))] .= num[1:min(n, length(num))]
    return A, b, cvec
end
