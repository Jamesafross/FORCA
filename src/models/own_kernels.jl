# own_kernels.jl
# Kernels that a model file writes down as a formula (`field.kernels`).
#
# A formula w(r) has no transfer function Ŵ(k, λ) that is known beforehand, so one is made
# from its values. With z = r/σ, the shape φ(z) is written as the output of a small linear
# system,
#
#   φ(z) = c·e^{Az} b,
#
# a sum of decaying exponentials, damped cosines and powers of z times those: exact for
# exponentials, differences of them, wizard hats and damped oscillations, and as close as
# rounding allows for other smooth shapes such as a Gaussian. A, b and c come from the
# values of φ on an even grid: the singular vectors of their Hankel matrix φ((i + j)h) (the
# Ho–Kalman method). It does not split the system into single exponentials, which would be
# hopeless for a repeated rate such as in z e^{-z}.
#
# With this, everything that the built-in kernels have follows in closed form, conduction
# delays included. With s = λσ/c, M = s - A and q = σk:
#
#   in 1D     Ŵ = 2 c·M (M² + q²)⁻¹ b        rational in λ: a few extra linear states
#   in 2D     Ŵ = 2π c·M (M² + q²)^{-3/2} b
#
# A shape with a corner or a step, such as max(0, 1 - r), is not such a sum. Without
# conduction delays its Ŵ is a number for each k, found by integrating the formula; with
# delays it is refused.

"Points and weights of the Gauss–Legendre rule on (0, 1)."
function gauss_legendre(n)
    β = [i / sqrt(4i^2 - 1) for i in 1:(n - 1)]
    x, V = eigen(SymTridiagonal(zeros(n), β))
    return (x .+ 1) ./ 2, V[1, :] .^ 2
end

"The Bessel function J₀(z) for z ≥ 0, to about 1e-14."
function bessel_j0(z)
    # the average of cos(z sin θ) over θ
    if z < 30
        n = ceil(Int, z / 2 + 3cbrt(z) + 20)
        return sum(cos(z * sinpi((i - 0.5) / n)) for i in 1:n) / n
    end
    # the expansion for large z: sqrt(2/πz) Re(e^{i(z - π/4)} Σ aₙ (i/z)ⁿ),
    # aₙ = Π (-(2j-1)²) / (8j)
    term, total = complex(1.0), complex(1.0)
    for n in 1:14
        term *= -(2n - 1)^2 / (8n) * im / z
        total += term
    end
    return sqrt(2 / (π * z)) * real(cis(z - π / 4) * total)
end

"""
    KernelFormula

A kernel of the model file's `field.kernels` section: its `name`, the `text` of the formula
w(r), the `weight` ∫w that it is scaled to (`nothing`: the formula is taken as it is), the
parameters it `uses` and whether it has to be `nonnegative`. [`own_kernel`](@ref) gives the
kernel at some parameter values.
"""
mutable struct KernelFormula
    const name::Symbol
    const text::String
    const weight::Union{Nothing,Float64}
    const uses::Vector{Symbol}
    const nonnegative::Bool
    # (r, scale, p) -> w
    const value::Any
    # the last one made, and the parameter values and dimension it is for
    @atomic last::Any
end

"The kernel called `kind` for one input, which keeps its own last one; `nothing` if built in."
function formula_for_input(formulas, kind)
    haskey(formulas, kind) || return nothing
    f = formulas[kind]
    return KernelFormula(f.name, f.text, f.weight, f.uses, f.nonnegative, f.value, nothing)
end

"""
    KernelShape

The shape φ(z), z = r/σ, of a kernel given as a formula, scaled so that ∫|φ| = 1, and the
linear system φ(z) = c·e^{Az} b that stands for it. `error` is the largest difference
between the two, relative to the largest |φ|, and `decay` the slowest rate at which φ falls.
"""
struct KernelShape
    dimension::Int
    profile::Any
    # φ at the points `z` of the integrals, whose weights are `dz`
    z::Vector{Float64}
    dz::Vector{Float64}
    φ::Vector{Float64}
    reach::Float64
    A::Matrix{Float64}
    b::Vector{Float64}
    c::Vector{Float64}
    error::Float64
    decay::Float64
end

"""
    OwnKernel

A [`KernelFormula`](@ref) at some parameter values: `amplitude` times a
[`KernelShape`](@ref), with the total `weight` ∫w. The functions of a kernel
([`kernel_transfer`](@ref), [`sheet_symbol`](@ref), …) take it in place of the name of a
built-in one.
"""
struct OwnKernel{T}
    name::Symbol
    shape::KernelShape
    amplitude::T
    weight::T
end

# What the linear system may differ from the formula by: to be used at all (conduction
# delays need it), and to be used where integrating the formula would do as well
const FIT_LIMIT = 1e-6
const FIT_EXACT = 1e-9
const SHAPE_PANELS = 64
# samples of φ that the linear system is made from
const SHAPE_SAMPLES = 256
const SHAPE_STATES = 30
const SHAPE_POINTS, SHAPE_WEIGHTS = gauss_legendre(16)

"""
    KernelError(message)

A kernel given as a formula is no kernel at some parameter values, or not one that Forca can
use there. A solver that tries such values takes a shorter step ([`if_kernel`](@ref)).
"""
struct KernelError <: Exception
    message::String
end
Base.showerror(io::IO, err::KernelError) = print(io, err.message)

"`f()`, or `nothing` if it meets a [`KernelError`](@ref)."
function if_kernel(f)
    try
        return f()
    catch err
        err isa KernelError || rethrow()
        return nothing
    end
end

has_fit(s::KernelShape) = s.error <= FIT_LIMIT

# Points and weights of ∫₀^reach on `panels` equal panels
function _panel_rule(reach, panels)
    h = reach / panels
    return [h * (m - 1 + x) for x in SHAPE_POINTS, m in 1:panels][:],
    repeat(h .* SHAPE_WEIGHTS, panels)
end

# The distance (in z) beyond which |φ| z^(d-1) is negligible
function _shape_reach(f, d, name)
    zs = 10 .^ range(-4, 4; length=801)
    values = [abs(ForwardDiff.value(f(z))) * z^(d - 1) for z in zs]
    start = ForwardDiff.value(f(0.0))
    all(isfinite, values) && isfinite(start) ||
        throw(KernelError("Kernel '$name' is not finite at every distance r ≥ 0"))
    biggest = maximum(values)
    biggest > 0 || throw(KernelError("Kernel '$name' is zero at every distance"))
    i = findlast(>(1e-14 * biggest), values)
    i < length(zs) - 80 || throw(
        KernelError(
            "Kernel '$name' does not fall to zero within 1000 times its scale. A kernel has to " *
            "vanish at long distance, at least as fast as an exponential",
        ),
    )
    return zs[i + 1]
end

# The linear system of φ: the smallest one that is exact to rounding, or else the best
function _fit_shape(f, reach)
    n = SHAPE_SAMPLES
    h = reach / n
    y = [f(j * h) for j in 0:n]
    # halfway between the samples, to check what they do not show
    between = [f((j + 0.5) * h) for j in 0:(n - 1)]
    biggest = max(maximum(abs, y), maximum(abs, between))
    half = n ÷ 2
    U, S, V = svd([y[i + j - 1] for i in 1:half, j in 1:half])
    # singular vectors are only known up to their sign: choose it, so that nearly equal
    # shapes get nearly equal systems
    signs = [V[1, i] < 0 ? -1.0 : 1.0 for i in eachindex(S)]
    U, V = U .* signs', V .* signs'
    H1 = [y[i + j] for i in 1:half, j in 1:half]
    best = (; error=Inf, A=zeros(0, 0), b=zeros(0), c=zeros(0), decay=0.0)
    for order in 1:min(SHAPE_STATES, count(>(1e-15 * S[1]), S))
        u, v, root = view(U, :, 1:order), view(V, :, 1:order), sqrt.(S[1:order])
        step = (u' * H1 * v) ./ (root .* root')
        b, c = root .* v[1, :], root .* u[1, :]
        error = _sum_error(step, b, c, y) / biggest
        error < 0.5best.error || continue
        rates = eigvals(step)
        all(x -> 1e-300 < abs(x) < 1 && !(imag(x) == 0 && real(x) < 0), rates) || continue
        A = log(step)
        eltype(A) <: Real || continue
        A = A ./ h
        error = max(error, _sum_error(step, exp(A .* (h / 2)) * b, c, between) / biggest)
        error < 0.5best.error || continue
        best = (; error, A, b, c, decay=-maximum(real, eigvals(A)))
        error < 1e-12 && break
    end
    return best
end

# Largest difference between c·stepʲ b and the values y[j + 1]
function _sum_error(step, b, c, y)
    x, worst = copy(b), 0.0
    for v in y
        worst = max(worst, abs(dot(c, x) - v))
        x = step * x
    end
    return isfinite(worst) ? worst : Inf
end

# When one parameter is a dual number all of them are, most with derivative 0: those are
# constants, and a kernel that depends on constants only is made as from ordinary numbers
_is_constant(x::Real) = true
function _is_constant(x::ForwardDiff.Dual)
    return all(iszero, ForwardDiff.partials(x)) && _is_constant(ForwardDiff.value(x))
end
_constant(x::Real) = Float64(x)
_constant(x::ForwardDiff.Dual) = _constant(ForwardDiff.value(x))

# The scale of a kernel, the values that its formula uses, and whether all are constants
function _formula_values(f::KernelFormula, σ::Real, p::Parameters)
    used = [getproperty(p, n) for n in f.uses]
    _is_constant(σ) && all(_is_constant, used) || return σ, used, false
    return _constant(σ), Float64[_constant(x) for x in used], true
end

# w(r) σ^d as a function of z = r/σ, with the values `used` of the parameters in the formula
function _scaled_formula(f::KernelFormula, σ, d, used::AbstractVector)
    return z -> f.value(σ * z, σ, used) * σ^d
end

function _kernel_shape(f::KernelFormula, σ, d, used::AbstractVector)
    reach = _shape_reach(_scaled_formula(f, σ, d, used), d, f.name)
    z, dz = _panel_rule(reach, SHAPE_PANELS)
    if d == 2
        dz = 2π .* z .* dz
    else
        dz = 2 .* dz
    end
    values = ForwardDiff.value.(_scaled_formula(f, σ, d, used).(z))
    size = dot(dz, abs.(values))
    plain(q) = ForwardDiff.value(q)
    # the values at which the shape was made, whatever changes later
    σ0, used0 = plain(σ), map(plain, used)
    profile(x) = f.value(σ0 * x, σ0, used0) * σ0^d / size
    fit = _fit_shape(profile, reach)
    return KernelShape(
        d, profile, z, dz, values ./ size, reach, fit.A, fit.b, fit.c, fit.error, fit.decay
    )
end

"""
    own_kernel(f::KernelFormula, σ, dimension, p)

The [`OwnKernel`](@ref) that the formula `f` gives at the parameters `p`, with `σ` for
`scale`, in 1D or 2D (`dimension`). The last one is kept, and its shape is
used again when only the size or the scale of the kernel has changed.
"""
function own_kernel(f::KernelFormula, σ, dimension, p::Parameters)
    σ > 0 && isfinite(σ) || throw(
        KernelError(
            "Kernel '$(f.name)' needs a scale above 0, got $σ. For an input without spread use the kernel `local`",
        ),
    )
    σ, used, plain = _formula_values(f, σ, p)
    key = (σ, dimension, used)
    last = @atomic f.last
    plain && !isnothing(last) && isequal(last[1], key) && return last[2]
    shape = isnothing(last) ? nothing : last[2].shape
    scaled = _scaled_formula(f, σ, dimension, used)
    if isnothing(shape) || shape.dimension != dimension || !_same_shape(shape, scaled)
        shape = _kernel_shape(f, σ, dimension, used)
    end
    w = scaled.(shape.z)
    size = dot(shape.dz, abs.(w))
    # dual numbers: only the size of a kernel can be differentiated
    plain ||
        all(x -> maximum(abs, ForwardDiff.partials(x)) < 1e-9, w ./ size) ||
        error(
            "Limit cycles cannot be followed along a parameter that changes the shape of kernel '$(f.name)' while its conduction speed is finite. Use c = inf, or another parameter",
        )
    f.nonnegative &&
        minimum(shape.φ) < -1e-9 * maximum(shape.φ) &&
        throw(
            KernelError(
                "The model asks for non-negative kernels (field.nonnegative_kernels), but kernel '$(f.name)' is negative at some distances for these parameters: $(join(("$n = $x" for (n, x) in zip(f.uses, used)), ", "))",
            ),
        )
    weight = dot(shape.dz, w)
    amplitude = size
    if !isnothing(f.weight)
        abs(weight) > 1e-6 * size || throw(
            KernelError(
                "Kernel '$(f.name)' has ∫w = 0, so it cannot be scaled to the weight $(f.weight). Leave `weight` out to use the formula as it is",
            ),
        )
        amplitude, weight = size * f.weight / weight, oftype(weight, f.weight)
    end
    K = OwnKernel(f.name, shape, promote(amplitude, weight)...)
    if plain
        @atomic f.last = (key, K)
    end
    return K
end

# Whether `scaled`, a formula as a function of z, is a multiple of a shape made before
function _same_shape(shape::KernelShape, scaled)
    w = ForwardDiff.value.(scaled.(shape.z))
    size = dot(shape.dz, abs.(w))
    differences = abs.(w ./ size .- shape.φ)
    return maximum(differences) <= 1e-12 * maximum(abs, shape.φ)
end

kernel_weight(K::OwnKernel) = K.weight

"Whether a finite conduction speed `c` makes a difference to a kernel."
is_delayed(kind::Symbol, c) = isfinite(c) && !(kind in (:local, :gaussian))
is_delayed(::OwnKernel, c) = isfinite(c)

"Slowest rate at which a kernel that can have delays falls with distance, in units of 1/σ."
kernel_decay(::Symbol) = 1.0
kernel_decay(K::OwnKernel) = K.shape.decay

"The distance from which on a kernel that can have delays is negligible, in units of σ."
kernel_reach(::Symbol) = 20.0
kernel_reach(K::OwnKernel) = K.shape.reach

function _need_fit(K::OwnKernel)
    has_fit(K.shape) || throw(
        KernelError(
            "Kernel '$(K.name)' cannot be used with a finite conduction speed: it is not smooth enough to be written as a sum of exponentials (the closest one is off by $(round(100K.shape.error; sigdigits=2)) % of its largest value). Use a smoother formula, or c = inf",
        ),
    )
    return K.shape
end

# Ŵ for λ = 0 from the formula itself, for shapes that have no accurate linear system
function _integrated_transfer(K::OwnKernel, q)
    s = K.shape
    z, weight, φ = s.z, s.dz, s.φ
    panels = ceil(Int, q * s.reach / 14)
    if panels > SHAPE_PANELS
        z, dz = _panel_rule(s.reach, panels)
        weight = s.dimension == 2 ? 2π .* z .* dz : 2 .* dz
        φ = s.profile.(z)
    end
    wave = s.dimension == 2 ? bessel_j0 : cos
    return K.amplitude * sum(weight[i] * φ[i] * wave(q * z[i]) for i in eachindex(z))
end

function kernel_transfer(K::OwnKernel, σ, c, k::Real)
    s, q = K.shape, σ * k
    if isinf(c)
        s.error <= FIT_EXACT || return _integrated_transfer(K, q)
        return -2K.amplitude * dot(s.c, (s.A^2 + q^2 * I) \ (s.A * s.b))
    end
    _need_fit(K)
    # real and imaginary part of ż = γ((A + iq) z + b s), ψ = 2 Re(c·z)
    γ, Q = c / σ, q * Matrix(I, size(s.A))
    zero_b = zero(s.b)
    return StateSpace(
        γ .* [s.A -Q; Q s.A], γ .* [s.b; zero_b], 2K.amplitude .* [s.c; zero_b]
    )
end

function sheet_symbol(K::OwnKernel, σ, c, k::Real, λ)
    s, q2 = K.shape, (σ * k)^2
    if isinf(c)
        W = if s.error <= FIT_EXACT
            _sheet_functions(K, zero(λ), q2)[1]
        else
            _integrated_transfer(K, σ * k)
        end
        return complex(W), complex(0.0)
    end
    _need_fit(K)
    W, dW = _sheet_functions(K, λ * σ / c, q2)
    return W, dW * σ / c
end

# 2π c·M (M² + q²)^{-3/2} b and its derivative with respect to s, M = s - A. The eigenvalues
# of M have positive real parts, so those of M² + q² are never on the negative real axis,
# where the root is not continuous
function _sheet_functions(K::OwnKernel, s, q2)
    A, b, c = K.shape.A, K.shape.b, K.shape.c
    M = complex.(s * I - A)
    M2 = M^2
    D = M2 + q2 * I
    R = inv(sqrt(D))
    x = R * (D \ b)                                # (M² + q²)^{-3/2} b
    W = 2π * K.amplitude * sum(c .* (M * x))
    dW = 2π * K.amplitude * sum(c .* (D \ (q2 .* x .- 2 .* (M2 * x))))
    return W, dW
end

# The waves that stand for J₀ (`kernel_waves`), each a cascade of two copies of the linear
# system of the shape: ż₁ = γ((A - aq) z₁ + b s), ż₂ = γ((A - aq) z₂ + z₁)
function sheet_transfer(K::OwnKernel, σ, c, k::Real; directions=0)
    isinf(c) && return real(sheet_symbol(K, σ, c, k, 0.0)[1])
    s, q, γ = _need_fit(K), σ * k, c / σ
    waves, n = kernel_waves(directions), length(s.b)
    N = 4n * length(waves.a)
    T = promote_type(typeof(γ), typeof(K.amplitude))
    A, b, cv = zeros(T, N, N), zeros(T, N), zeros(T, N)
    for (d, a) in enumerate(waves.a)
        re1 = (1:n) .+ 4n * (d - 1)
        im1, re2, im2 = re1 .+ n, re1 .+ 2n, re1 .+ 3n
        for (re, im) in ((re1, im1), (re2, im2))
            A[re, re] .= A[im, im] .= γ .* (s.A - q * real(a) * I)
            for i in 1:n
                A[re[i], im[i]] = γ * q * imag(a)
                A[im[i], re[i]] = -γ * q * imag(a)
            end
        end
        for i in 1:n
            A[re2[i], re1[i]] = A[im2[i], im1[i]] = γ
        end
        b[re1] .= γ .* s.b
        cv[re2] .= 2π * K.amplitude * real(waves.w[d]) .* s.c
        cv[im2] .= -2π * K.amplitude * imag(waves.w[d]) .* s.c
    end
    return StateSpace(A, b, cv)
end

# 2π r w(r)
ring_weight(K::OwnKernel, r, σ) = 2π * r / σ^2 * K.amplitude * K.shape.profile(r / σ)

# --------------------------------------------------------------------------
# The kernel of a field input

"""
    input_kernel(inp::FieldInput, p)

The kernel of a field input at the parameters `p`, for [`kernel_transfer`](@ref) and the
like: the name of a built-in one, or an [`OwnKernel`](@ref).
"""
function input_kernel(inp, p::Parameters)
    isnothing(inp.formula) && return inp.kernel
    return own_kernel(inp.formula, getproperty(p, inp.scale), inp.dimension, p)
end

"Total weight ∫w of the kernel of a field input at the parameters `p`."
function input_weight(inp, p::Parameters)
    f = inp.formula
    isnothing(f) && return kernel_weight(inp.kernel)
    σ, used, plain = _formula_values(f, getproperty(p, inp.scale), p)
    plain && return input_kernel(inp, p).weight
    # dual numbers: the derivative of the weight does not need the shape
    isnothing(f.weight) || return f.weight
    scaled = _scaled_formula(f, σ, inp.dimension, used)
    z, dz = _panel_rule(_shape_reach(scaled, inp.dimension, f.name), SHAPE_PANELS)
    return sum(@. (inp.dimension == 2 ? 2π * z : 2.0) * dz * scaled(z))
end

"The values that the shape of a field input's kernel depends on, besides its scale."
function shape_parameters(inp, p::Parameters)
    f = inp.formula
    return isnothing(f) ? () : Tuple(getproperty(p, n) for n in f.uses)
end

# The kernel `kind` must be the name of a built-in one or of one of `formulas`
function _check_kernel_name(kind, formulas, where_="")
    (kind in KERNELS || haskey(formulas, kind)) && return nothing
    own = join(sort(String.(keys(formulas))), ", ")
    return error(
        "Unknown kernel '$kind'$where_. Known: $(join(KERNELS, ", "))" * (
            if isempty(own)
                ". A kernel of your own goes in field.kernels"
            else
                "; from the model file: $own"
            end
        ),
    )
end

# `p` with the hidden weights that follow other parameters brought up to date: those of
# formulas that are taken as they are
function _current_weights(inputs, p::Parameters)
    changing = filter(
        inp -> !isnothing(inp.formula) && isnothing(inp.formula.weight), inputs
    )
    isempty(changing) && return p
    # a solver that tries impossible values gets NaN, which it knows how to refuse
    weight(inp) = something(if_kernel(() -> input_weight(inp, p)), NaN)
    return merge(p, [Symbol("weight_", inp.name) => weight(inp) for inp in changing])
end

const _FORMULA_SETTINGS = ("formula", "weight")

"""
The `kernels` of the `field` section: a [`KernelFormula`](@ref) for each `name: formula`, or
`name:` with `formula` and `weight`.
"""
function _read_kernels(raw, parameter_names; nonnegative)
    formulas = Dict{Symbol,KernelFormula}()
    for (name, spec) in something(raw, _YAMLDict())
        what = "kernel '$name'"
        Symbol(name) in KERNELS && error(
            "The $what has the name of a built-in kernel ($(join(KERNELS, ", "))): choose another",
        )
        if !(spec isa AbstractDict)
            spec = _YAMLDict("formula" => spec)
        end
        bad = setdiff(String.(keys(spec)), _FORMULA_SETTINGS)
        isempty(bad) || error(
            "Unknown setting(s) of $what: $(join(bad, ", ")). Known: $(join(_FORMULA_SETTINGS, ", "))",
        )
        isnothing(get(spec, "formula", nothing)) && error(
            "The $what has no formula: w(r), written with r (distance), scale and parameters",
        )
        weight = get(spec, "weight", nothing)
        isnothing(weight) ||
            (weight isa Real && isfinite(weight) && weight != 0) ||
            error(
                "weight of $what must be a number other than 0, got $weight. Leave it out to use the formula as it is",
            )
        text = string(spec["formula"])
        formulas[Symbol(name)] = _kernel_formula(
            Symbol(name), text, weight, parameter_names, nonnegative
        )
    end
    return formulas
end

function _kernel_formula(name, text, weight, parameter_names, nonnegative)
    what = "the formula of kernel '$name'"
    env = Dict{Symbol,Any}(n => Symbolics.variable(n) for n in parameter_names)
    for (own, meaning) in (:r => "the distance", :scale => "the scale of the input")
        haskey(env, own) &&
            occursin(Regex("\\b$own\\b"), text) &&
            error(
                "In $what, $own is $meaning, but the model has a parameter $own too: rename it",
            )
        env[own] = Symbolics.variable(own)
    end
    w = Num(parse_expression(text, env, what))
    uses = [n for n in parameter_names if occursin(Regex("\\b$n\\b"), text)]
    value = Symbolics.build_function(
        w, env[:r], env[:scale], [env[n] for n in uses]; expression=Val{false}
    )
    return KernelFormula(
        name,
        text,
        isnothing(weight) ? nothing : Float64(weight),
        uses,
        nonnegative,
        value,
        nothing,
    )
end
