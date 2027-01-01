# expressions.jl
# Turn the expressions of a model file (strings) into symbolic expressions, without eval, and
# collect the delays x(t - tau) and the derivatives in space laplacian(x), dx(x), dy(x) found
# in them.

# --------------------------------------------------------------------------
# Parsing expression strings into Symbolics without eval

function _to_symbolic(ex, env::Dict{Symbol,Any}, what, lags=nothing, derivatives=nothing)
    if ex isa Number
        return ex
    elseif ex isa Symbol
        haskey(env, ex) && return env[ex]
        haskey(ALLOWED_CONSTANTS, ex) && return ALLOWED_CONSTANTS[ex]
        error("Unknown name '$ex' in $what")
    elseif ex isa Expr && ex.head == :call
        f = ex.args[1]
        if !isnothing(lags) && (haskey(lags.vars, f) || f == :delay)
            return _lagged(ex, lags, what)
        end
        f in DERIVATIVES && return _derivative(ex, derivatives, what)
        haskey(ALLOWED_FUNCTIONS, f) || error(
            "Function '$f' is not allowed in $what. Allowed: $(join(sort(collect(keys(ALLOWED_FUNCTIONS))), ", "))",
        )
        args = [_to_symbolic(a, env, what, lags, derivatives) for a in ex.args[2:end]]
        return ALLOWED_FUNCTIONS[f](args...)
    elseif ex isa Expr && ex.head == :block
        args = filter(a -> !(a isa LineNumberNode), ex.args)
        length(args) == 1 || error("Could not read $what")
        return _to_symbolic(args[1], env, what, lags, derivatives)
    end
    return error("Could not read $what: unsupported syntax $(repr(ex))")
end

"""
    parse_expression(str, env, what = "expression", lags = nothing, derivatives = nothing)

Parse the expression string `str` (Julia syntax) into Symbolics using the
names in `env`. With a lag registry `lags`, delayed values `x(t - tau)` (or
`delay(x, tau)`) of the state variables are allowed, and with a
[`DerivativeRegistry`](@ref) their derivatives in space.
"""
function parse_expression(
    str, env::Dict{Symbol,Any}, what="expression", lags=nothing, derivatives=nothing
)
    ex = try
        Meta.parse(string(str))
    catch err
        error("Could not parse $what \"$str\": $(sprint(showerror, err))")
    end
    return _to_symbolic(ex, env, what, lags, derivatives)
end

# --------------------------------------------------------------------------
# Derivatives in space: laplacian(x), dx(x) and dy(x) become symbols of their own, which
# compile.jl takes out of the equations again, with their coefficients.

"The derivatives in space that the equations of a model file can use."
const DERIVATIVES = (:laplacian, :dx, :dy)

"The derivatives in space found while parsing a model: a symbol per (derivative, variable)."
struct DerivativeRegistry
    names::Vector{Symbol}            # the variables, in order
    syms::Dict{Tuple{Symbol,Int},Num}
end
DerivativeRegistry(names) = DerivativeRegistry(names, Dict{Tuple{Symbol,Int},Num}())

function _derivative(ex, derivatives, what)
    f = ex.args[1]
    isnothing(derivatives) &&
        error("$f(…) can only be used in the equations of a model, not in $what")
    i = length(ex.args) == 2 ? findfirst(==(ex.args[2]), derivatives.names) : nothing
    isnothing(i) && error(
        "In $what: $f takes the name of one variable, as in $f($(derivatives.names[1])), got $ex",
    )
    return get!(derivatives.syms, (f, i)) do
        return Symbolics.variable(Symbol(f, "_of_", derivatives.names[i]))
    end
end

# --------------------------------------------------------------------------
# Delays: x(t - tau) in an equation is the value of variable x a time tau
# ago. Each distinct delay expression (parameters and numbers only, so the
# delays are constant in time) gets a number j, and x(t - tau_j) becomes the
# symbol x_lag<j>.

"""
Delays found while parsing a model: the distinct delay expressions and one symbol per
(variable, delay).
"""
mutable struct LagRegistry
    vars::Dict{Symbol,Int}           # variable name -> index
    names::Vector{Symbol}
    penv::Dict{Symbol,Any}           # parameters only: delays are constant
    texts::Vector{String}            # delay expressions as written
    keys::Vector{String}
    taus::Vector{Any}                # delay expressions (Symbolics)
    syms::Dict{Tuple{Int,Int},Num}   # (variable, delay) -> symbol
end

function LagRegistry(names, penv)
    return LagRegistry(
        Dict(v => i for (i, v) in enumerate(names)),
        collect(names),
        penv,
        String[],
        String[],
        Any[],
        Dict{Tuple{Int,Int},Num}(),
    )
end

function _lagged(ex, lags::LagRegistry, what)
    f = ex.args[1]
    if f == :delay
        length(ex.args) == 3 && ex.args[2] isa Symbol && haskey(lags.vars, ex.args[2]) ||
            error("In $what: write delay(x, tau) with x a state variable, got $(ex)")
        var, τex = ex.args[2], ex.args[3]
    else
        length(ex.args) == 2 ||
            error("In $what: a delayed value is written $f(t - tau), got $(ex)")
        arg = ex.args[2]
        arg == :t && return lags.penv[:__now__][lags.vars[f]]
        (
            arg isa Expr &&
            arg.head == :call &&
            arg.args[1] == :- &&
            length(arg.args) == 3 &&
            arg.args[2] == :t
        ) || error("In $what: a delayed value is written $f(t - tau), got $(ex)")
        var, τex = f, arg.args[3]
    end
    τ = try
        _to_symbolic(τex, lags.penv, "the delay of $var in $what")
    catch err
        error(
            "In $what: the delay in $(ex) must be built from parameters and numbers only " *
            "(constant delays). $(sprint(showerror, err))",
        )
    end
    key = string(τ)
    j = findfirst(==(key), lags.keys)
    if isnothing(j)
        push!(lags.keys, key)
        push!(lags.taus, τ)
        push!(lags.texts, string(τex))
        j = length(lags.keys)
    end
    i = lags.vars[var]
    return get!(lags.syms, (i, j)) do
        return Symbolics.variable(Symbol(var, "_lag", j))
    end
end

"""
    DelayParts

The delays of a DDE model, compiled. `exprs` are the delay expressions as
written (`tau`, `2*tau` …); the delayed states are passed to the compiled
functions as one vector `lagged` = [u(t - τ₁); u(t - τ₂); …] (variable
order within each block). Build with [`load_model`](@ref).
"""
struct DelayParts
    exprs::Vector{String}
    # p -> [τ₁, τ₂, …]
    taus_oop::Any
    # (u, lagged, p) -> du        point model
    rhs_oop::Any
    # (du, u, lagged, p)
    rhs_iip::Any
    # (u, p) -> ∂f/∂u(t)          at a steady state (constant history)
    jac_now::Any
    # (u, p) -> [∂f/∂u(t-τ₁) … ]  n × (n·m), at a steady state
    jac_lag::Any
    # (du, u, lagged, ψ, p)       field inputs given explicitly
    local_rhs_iip::Any
    # (u, ψ, p)
    local_jac_now::Any
    # (u, ψ, p) -> n × (n·m)
    local_jac_lag::Any
    # (u, ψ, p) -> ∂f/∂ψ
    input_jac::Any
    # (s, u, lagged, p)
    source_iip::Any
    # (u, p)
    source_jac_now::Any
    # (u, p) -> n_inputs × (n·m)
    source_jac_lag::Any
end

"True if model `m` has delays (is a DDE)."
has_delays(m) = !isnothing(m.delays)

"""
    delay_values(m, p)

The delays τ₁, τ₂, … of model `m` at parameters `p` (empty for an ODE model).
"""
delay_values(m, p) = has_delays(m) ? Float64.(m.delays.taus_oop(_pvec(p))) : Float64[]

_pvec(p::NamedTuple) = collect(Float64, values(p))
_pvec(p) = p
