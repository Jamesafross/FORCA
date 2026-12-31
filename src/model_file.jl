# model_file.jl
# Read a model from a YAML file and compile it, with Symbolics, into fast
# right-hand sides and exact Jacobians.
#
# A model file lists
#   parameters:   name: default value
#   variables:    the state variables, in order, each with a range used to
#                 start the steady-state search
#   expressions:  optional helper definitions, substituted into the equations
#   equations:    d(variable)/dt = expression, one per variable, as strings;
#                 x(t - tau) is the value of x a delay tau ago (a DDE)
#   field:        optional spatial structure: nonlocal inputs (kernels with
#                 conduction delays) and diffusion, for the field analysis
#   quantities:   optional quantities computed from the variables, for the plots of a field simulation
#   record:       optional list of variables shown along branches and in plots
#
# See docs/src/model_files.md for the full format.

"Functions and constants allowed in model expressions."
const ALLOWED_FUNCTIONS = Dict{Symbol,Any}(
    :+ => +,
    :- => -,
    :* => *,
    :/ => /,
    :^ => ^,
    :exp => exp,
    :log => log,
    :sqrt => sqrt,
    :abs => abs,
    :sin => sin,
    :cos => cos,
    :tan => tan,
    :tanh => tanh,
    :sinh => sinh,
    :cosh => cosh,
    :atan => atan,
    :log10 => log10,
    :min => min,
    :max => max,
)

const ALLOWED_CONSTANTS = Dict{Symbol,Float64}(:pi => π, :π => π, :e_const => ℯ)

"""
    StateVariable

One state variable of a model: its `name`, the `range` that seeds the
steady-state search, whether that range is searched on a log `scale`, and
whether only `positive` values are physical (steady states with a
non-positive value are then discarded).
"""
struct StateVariable
    name::Symbol
    range::Tuple{Float64,Float64}
    log_scale::Bool
    positive::Bool
end

"""
    FieldInput

A nonlocal input of a neural field model. In the equations it is the
symbol `name`; in the field it stands for

    name(x, t) = ∫ w(x - y) source(y, t - |x - y| / speed) dy

with kernel `w` of type `kernel` and spatial scale given by the parameter
`scale`, and the conduction speed given by the parameter `speed` (`nothing`
means instantaneous). For a spatially homogeneous state the input equals
`kernel_weight(kernel) * source`, which is what the point (mass) model uses.
`dimension` is the number of space dimensions the field lives in (1 or 2).
"""
mutable struct FieldInput
    name::Symbol
    source::String
    kernel::Symbol
    scale::Symbol
    speed::Union{Symbol,Nothing}
    dimension::Int               # 1: line or ring, 2: sheet (set_field_dimension!)
end
function FieldInput(name, source, kernel, scale, speed)
    return FieldInput(name, source, kernel, scale, speed, 1)
end

"""
    Quantity

Something computed from the variables of a model at one place and time, to
look at in a field simulation (`simulate_field.show`), such as the synchrony
of a population. From the model file's `quantities` section: its `name`, its
`expression`, the `range` of its colour scale (`nothing`: that of the data)
and whether it is `cyclic`, an angle from -π to π. [`quantity_function`](@ref)
evaluates it.
"""
struct Quantity
    name::Symbol
    expression::Num
    range::Union{Nothing,Tuple{Float64,Float64}}
    cyclic::Bool
end

"""
    Model

A compiled model. Build it with [`load_model`](@ref). Fields:

- `name`, `description`, `file`
- `variables::Vector{StateVariable}`: the states, in order
- `parameter_names::Vector{Symbol}`: user parameters (YAML `parameters`),
  followed by one hidden weight parameter per field input
- `defaults::NamedTuple`: default value of every parameter
- `inputs::Vector{FieldInput}`, `diffusion::Dict{Symbol,String}`: field structure
- `nonnegative_kernels::Bool`: the model file asked that no kernel changes sign
- `quantities::Vector{Quantity}`: what else a field simulation can show
- `record::Vector{Symbol}`: variables shown along branches and in plots
- `delays`: the discrete delays of a DDE model ([`DelayParts`](@ref)), or `nothing`
- `space`: the spatial domain of a PDE model ([`SpaceSpec`](@ref)), or `nothing`
- compiled functions (call them through [`rhs!`](@ref), [`jacobian`](@ref) …)
"""
struct Model
    name::String
    description::String
    file::String
    variables::Vector{StateVariable}
    parameter_names::Vector{Symbol}
    defaults::NamedTuple
    inputs::Vector{FieldInput}
    diffusion::Dict{Symbol,String}
    nonnegative_kernels::Bool
    quantities::Vector{Quantity}
    record::Vector{Symbol}
    equations::Vector{String}
    # compiled functions
    rhs_oop::Any            # (u, p) -> du                      point model
    rhs_iip::Any            # (du, u, p) -> du                  point model
    jac_oop::Any            # (u, p) -> J                       exact Jacobian
    local_rhs_iip::Any      # (du, u, ψ, p)                     inputs given explicitly
    local_jac_oop::Any      # (u, ψ, p) -> ∂f/∂u at fixed inputs
    input_jac_oop::Any      # (u, ψ, p) -> ∂f/∂ψ
    source_oop::Any         # (u, p) -> source values s(u)
    source_iip::Any         # (s, u, p) -> s
    source_jac_oop::Any     # (u, p) -> ∂s/∂u
    diffusion_oop::Any      # p -> diffusion coefficient of each variable
    delays::Any             # DelayParts, or nothing for a model without delays
    space::Any              # SpaceSpec from the `space` section, or nothing
end

function Base.show(io::IO, m::Model)
    return print(
        io,
        "Model(\"",
        m.name,
        "\": ",
        length(m.variables),
        " variables, ",
        count(n -> !startswith(String(n), "weight_"), m.parameter_names),
        " parameters",
        isempty(m.inputs) ? "" : ", $(length(m.inputs)) field inputs",
        isnothing(m.delays) ? "" : ", $(length(m.delays.exprs)) delays",
        isempty(m.diffusion) ? "" : ", diffusion",
        isnothing(m.space) ? "" : ", $(m.space.dims)D domain",
        ")",
    )
end

"Number of state variables."
n_variables(m::Model) = length(m.variables)
"Names of the state variables, in order."
variable_names(m::Model) = [v.name for v in m.variables]
"Index of the state variable called `name`."
function variable_index(m::Model, name)
    i = findfirst(v -> v.name == Symbol(name), m.variables)
    isnothing(i) && error(
        "Unknown variable '$name' in model \"$(m.name)\". Variables: $(join(variable_names(m), ", "))",
    )
    return i
end
"User parameters of the model (without the hidden field-input weights)."
function user_parameters(m::Model)
    return [n for n in m.parameter_names if !startswith(String(n), "weight_")]
end

"""
    rhs!(du, u, m, p)

Right-hand side of the point (mass) model `m` at state `u` with parameters
`p` (a NamedTuple from [`model_params`](@ref)). Writes into `du` and returns it.
"""
rhs!(du, u, m::Model, p) = (m.rhs_iip(du, u, p); du)

"Out-of-place right-hand side of the point model."
rhs(u, m::Model, p) = m.rhs_oop(u, p)

"""
    jacobian(u, m, p)

Exact Jacobian ∂f/∂u of the point model, from symbolic differentiation.
"""
jacobian(u, m::Model, p) = m.jac_oop(u, p)

# --------------------------------------------------------------------------
# Parsing expression strings into Symbolics without eval

function _to_symbolic(ex, env::Dict{Symbol,Any}, what, lags=nothing)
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
        haskey(ALLOWED_FUNCTIONS, f) || error(
            "Function '$f' is not allowed in $what. Allowed: $(join(sort(collect(keys(ALLOWED_FUNCTIONS))), ", "))",
        )
        args = [_to_symbolic(a, env, what, lags) for a in ex.args[2:end]]
        return ALLOWED_FUNCTIONS[f](args...)
    elseif ex isa Expr && ex.head == :block
        args = filter(a -> !(a isa LineNumberNode), ex.args)
        length(args) == 1 || error("Could not read $what")
        return _to_symbolic(args[1], env, what, lags)
    end
    return error("Could not read $what: unsupported syntax $(repr(ex))")
end

"""
    parse_expression(str, env, what = "expression", lags = nothing)

Parse the expression string `str` (Julia syntax) into Symbolics using the
names in `env`. With a lag registry `lags`, delayed values `x(t - tau)` (or
`delay(x, tau)`) of the state variables are allowed.
"""
function parse_expression(str, env::Dict{Symbol,Any}, what="expression", lags=nothing)
    ex = try
        Meta.parse(string(str))
    catch err
        error("Could not parse $what \"$str\": $(sprint(showerror, err))")
    end
    return _to_symbolic(ex, env, what, lags)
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
    taus_oop::Any          # p -> [τ₁, τ₂, …]
    rhs_oop::Any           # (u, lagged, p) -> du        point model
    rhs_iip::Any           # (du, u, lagged, p)
    # (u, p) -> ∂f/∂u(t)          at a steady state (constant history)
    jac_now::Any
    jac_lag::Any           # (u, p) -> [∂f/∂u(t-τ₁) … ]  n × (n·m), at a steady state
    local_rhs_iip::Any     # (du, u, lagged, ψ, p)       field inputs given explicitly
    local_jac_now::Any     # (u, ψ, p)
    local_jac_lag::Any     # (u, ψ, p) -> n × (n·m)
    input_jac::Any         # (u, ψ, p) -> ∂f/∂ψ
    source_iip::Any        # (s, u, lagged, p)
    source_jac_now::Any    # (u, p)
    source_jac_lag::Any    # (u, p) -> n_inputs × (n·m)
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

# --------------------------------------------------------------------------
# Loading

_range(x) = (Float64(x[1]), Float64(x[2]))

# A variable is given as a mapping (range:, positive:, scale:), as just its
# range (`x: [-2.0, 2.0]`), or with nothing at all (`x:`, default range).
function _variable(name, spec)
    if spec isa AbstractVector
        length(spec) == 2 || error("Variable '$name': a range needs two numbers, got $spec")
        spec = Dict{Any,Any}("range" => spec)
    elseif spec isa Number
        error("Variable '$name': give a range [lo, hi], not a single number")
    end
    if !(spec isa AbstractDict)
        spec = Dict{Any,Any}()
    end
    r = _range(get(spec, "range", get(spec, "guess", [-10.0, 10.0])))
    positive = Bool(get(spec, "positive", false))
    log_scale = String(get(spec, "scale", positive && r[1] > 0 ? "log" : "linear")) == "log"
    log_scale &&
        r[1] <= 0 &&
        error("Variable '$name': a log-scale range must be positive, got $r")
    return StateVariable(Symbol(name), r, log_scale, positive)
end

# YAML mappings keep their order with dicttype = OrderedDict
const _YAMLDict = OrderedDict{Any,Any}

"""
    load_model(path; kernels = Dict())

Read the YAML model file at `path` and compile it. `kernels` can override
the kernel of field inputs (`Dict("PsiEE" => "gaussian")`, or
`Dict("all" => ...)` for every input).

Returns a [`Model`](@ref).
"""
function load_model(path::AbstractString; kernels=Dict{String,String}())
    isfile(path) || error("Model file not found: $path")
    y = YAML.load_file(path; dicttype=_YAMLDict)
    y isa AbstractDict || error(
        "Model file $path should be a YAML mapping (name:, parameters:, variables:, equations: …)",
    )
    # an empty section (e.g. `expressions:` with nothing under it) reads as nothing
    for k in ("parameters", "expressions", "quantities", "field", "diffusion")
        if isnothing(get(y, k, 0))
            y[k] = _YAMLDict()
        end
    end
    name = String(get(y, "name", splitext(basename(path))[1]))
    description = String(get(y, "description", ""))

    # parameters
    praw = get(y, "parameters", _YAMLDict())
    pnames = Symbol[Symbol(k) for k in keys(praw)]
    pvals = Float64[Float64(v) for v in values(praw)]

    # variables
    vraw = get(y, "variables", nothing)
    isnothing(vraw) && error("Model file $path has no 'variables'")
    vars = if vraw isa AbstractDict
        [_variable(k, v) for (k, v) in vraw]
    else
        [
            if v isa AbstractDict
                _variable(first(keys(v)), first(values(v)))
            else
                _variable(v, nothing)
            end for v in vraw
        ]
    end
    vnames = [v.name for v in vars]
    allunique(vnames) || error("Duplicate variable names in $path")
    clash = intersect(vnames, pnames)
    isempty(clash) ||
        error("Names used both as variable and parameter: $(join(clash, ", "))")

    # field inputs
    fraw = get(y, "field", _YAMLDict())
    inputs = FieldInput[]
    for (iname, spec) in something(get(fraw, "inputs", nothing), _YAMLDict())
        kern = Symbol(
            get(
                kernels,
                String(iname),
                get(kernels, "all", get(spec, "kernel", "exponential")),
            ),
        )
        kern in KERNELS ||
            error("Unknown kernel '$kern' for input $iname. Known: $(join(KERNELS, ", "))")
        speed = get(spec, "speed", nothing)
        push!(
            inputs,
            FieldInput(
                Symbol(iname),
                string(spec["source"]),
                kern,
                Symbol(get(spec, "scale", "sigma")),
                isnothing(speed) ? nothing : Symbol(speed),
            ),
        )
    end
    nonnegative = get(fraw, "nonnegative_kernels", false)
    nonnegative isa Bool ||
        error("field.nonnegative_kernels in $path must be true or false, not $nonnegative")
    nonnegative && check_kernel_signs(inputs; model=name)
    for inp in inputs
        inp.scale in pnames || error(
            "Field input $(inp.name): scale parameter '$(inp.scale)' is not in parameters",
        )
        isnothing(inp.speed) ||
            inp.speed in pnames ||
            error(
                "Field input $(inp.name): speed parameter '$(inp.speed)' is not in parameters",
            )
    end
    # diffusion: top level (reaction–diffusion models) or under field
    draw = merge(
        something(get(fraw, "diffusion", nothing), _YAMLDict()),
        get(y, "diffusion", _YAMLDict()),
    )
    diffusion = Dict{Symbol,String}(Symbol(k) => string(v) for (k, v) in draw)
    for k in keys(diffusion)
        k in vnames || error("Diffusion given for '$k', which is not a variable")
    end

    # hidden weight parameter for each input (its value follows the kernel)
    wnames = [Symbol("weight_", inp.name) for inp in inputs]
    append!(pnames, wnames)
    append!(pvals, [kernel_weight(inp.kernel) for inp in inputs])
    defaults = NamedTuple{Tuple(pnames)}(Tuple(pvals))

    # equations
    eraw = get(y, "equations", nothing)
    isnothing(eraw) && error("Model file $path has no 'equations'")
    eqstr = Dict(Symbol(k) => string(v) for (k, v) in eraw)
    for v in vnames
        haskey(eqstr, v) || error("No equation for variable '$v' in $path")
    end
    for k in keys(eqstr)
        k in vnames || error("Equation given for '$k', which is not a variable")
    end
    record = Symbol.(get(y, "record", String.(vnames[1:min(2, end)])))
    for r in record
        r in vnames || error("record: '$r' is not a variable")
    end

    space = if haskey(y, "space")
        _space_spec(y["space"], vnames, pnames; folder=dirname(abspath(path)))
    else
        nothing
    end

    return _compile(
        name,
        description,
        abspath(path),
        vars,
        pnames,
        defaults,
        inputs,
        diffusion,
        record,
        [eqstr[v] for v in vnames],
        get(y, "expressions", _YAMLDict());
        space,
        nonnegative,
        quantities=get(y, "quantities", _YAMLDict()),
    )
end

# One entry of the `quantities` section: `name: expression`, or a mapping with `value`,
# `range` and `cyclic`
function _quantity(name, spec, env)
    what = "quantity '$name'"
    if !(spec isa AbstractDict)
        spec = _YAMLDict("value" => spec)
    end
    bad = setdiff(String.(keys(spec)), ("value", "range", "cyclic"))
    isempty(bad) || error(
        "Unknown setting(s) of $what: $(join(bad, ", ")). Known: value, range, cyclic"
    )
    haskey(spec, "value") ||
        error("The $what has no value (an expression of variables and parameters)")
    cyclic = get(spec, "cyclic", false)
    cyclic isa Bool || error("cyclic of $what must be true or false, not $cyclic")
    range = get(spec, "range", nothing)
    isnothing(range) ||
        (length(range) == 2 && range[1] < range[2]) ||
        error("range of $what should be two increasing numbers, got $range")
    cyclic &&
        !isnothing(range) &&
        error("The $what is cyclic: its range is always -pi to pi")
    limits = if cyclic
        (-Float64(π), Float64(π))
    elseif isnothing(range)
        nothing
    else
        (Float64(range[1]), Float64(range[2]))
    end
    return Quantity(
        Symbol(name), Num(parse_expression(spec["value"], env, what)), limits, cyclic
    )
end

"The [`Quantity`](@ref) of `m` called `name`, or `nothing`."
function find_quantity(m::Model, name)
    i = findfirst(q -> q.name == Symbol(name), m.quantities)
    return isnothing(i) ? nothing : m.quantities[i]
end

"""
    quantity_function(m, q)

The [`Quantity`](@ref) `q` as a function of the state of one point and the
parameters, `f(u, p)`. Compiled when asked for.
"""
function quantity_function(m::Model, q::Quantity)
    usym = [Symbolics.variable(v.name) for v in m.variables]
    psym = [Symbolics.variable(n) for n in m.parameter_names]
    return Symbolics.build_function(q.expression, usym, psym; expression=Val{false})
end

"""
    recorded_variables(m)

The state variables among `m.record`, which can also hold a [`Quantity`](@ref)
during a field simulation that shows one.
"""
recorded_variables(m::Model) = filter(r -> isnothing(find_quantity(m, r)), m.record)

"""
    SpaceSpec

The spatial domain of a PDE model, from the model file's `space` section:

    space:
      length: L            # a parameter name or a number; the domain is [0, L] (or [0, L]²)
      points: 100          # grid points per side
      boundary: neumann    # neumann (no flux), periodic or dirichlet
      dimensions: 1        # 1 or 2
      boundary_values:     # dirichlet only: value of each variable on the boundary (default 0)
        u: 0.0

Instead of a `length`, `region: outline.csv` gives a map-shaped domain
([`read_region`](@ref); the path is relative to the model file). It is always
2D, in the units of the file, `points` counts the cells along its longest
side, and `boundary` holds all along the outline (`neumann` or `dirichlet`).

`points` and `boundary` can be changed in the `[space]` section of the
parameter file.
"""
struct SpaceSpec
    length::Union{Symbol,Float64}
    points::Int
    boundary::Symbol
    dims::Int
    boundary_values::Dict{Symbol,Float64}
    region::Union{Nothing,Region}
end

const BOUNDARIES = (:neumann, :periodic, :dirichlet)

function _space_spec(s, vnames, pnames; folder=pwd())
    s isa AbstractDict || error("space: should be a mapping with length, points, boundary")
    region = nothing
    if haskey(s, "region")
        haskey(s, "length") && error(
            "space: give a region or a length, not both (a region is as large as its file says)",
        )
        get(s, "dimensions", 2) == 2 || error("space: a region is 2D")
        path = String(s["region"])
        region = read_region(isabspath(path) ? path : joinpath(folder, path))
    end
    L = isnothing(region) ? get(s, "length", 1.0) : region_size(region)
    Lv = L isa Number ? Float64(L) : Symbol(L)
    Lv isa Symbol &&
        !(Lv in pnames) &&
        error("space: length '$Lv' is neither a number nor a parameter")
    bc = Symbol(lowercase(String(get(s, "boundary", "neumann"))))
    bc in BOUNDARIES ||
        error("space: boundary must be one of $(join(BOUNDARIES, ", ")), got $bc")
    isnothing(region) || bc != :periodic || error("space: a region cannot be periodic")
    dims = Int(get(s, "dimensions", isnothing(region) ? 1 : 2))
    dims in (1, 2) || error("space: dimensions must be 1 or 2")
    bv = Dict{Symbol,Float64}()
    for (k, v) in something(get(s, "boundary_values", nothing), _YAMLDict())
        Symbol(k) in vnames ||
            error("space: boundary value given for '$k', which is not a variable")
        bv[Symbol(k)] = Float64(v)
    end
    return SpaceSpec(Lv, Int(get(s, "points", 100)), bc, dims, bv, region)
end

function _compile(
    name,
    description,
    file,
    vars,
    pnames,
    defaults,
    inputs,
    diffusion,
    record,
    eqs,
    exprs;
    space=nothing,
    nonnegative=false,
    quantities=_YAMLDict(),
)
    n, m = length(vars), length(inputs)
    usym = [Symbolics.variable(v.name) for v in vars]
    psym = [Symbolics.variable(pn) for pn in pnames]
    ψsym = [Symbolics.variable(inp.name) for inp in inputs]
    env = Dict{Symbol,Any}()
    for (k, s) in zip(pnames, psym)
        env[k] = s
    end
    penv = copy(env)                       # parameters only (delays, diffusion)
    penv[:__now__] = usym
    lags = LagRegistry([v.name for v in vars], penv)
    for (v, s) in zip(vars, usym)
        env[v.name] = s
    end
    for (inp, s) in zip(inputs, ψsym)
        env[inp.name] = s
    end
    for (k, v) in exprs
        k = Symbol(k)
        haskey(env, k) &&
            error("Expression name '$k' clashes with a variable, parameter or input")
        env[k] = parse_expression(v, env, "expression '$k'", lags)
    end
    F = Num[
        Num(parse_expression(e, env, "equation for d$(vars[i].name)/dt", lags)) for
        (i, e) in enumerate(eqs)
    ]
    # sources of the field inputs (functions of the states and parameters only)
    srcenv = copy(env)
    for inp in inputs
        delete!(srcenv, inp.name)
    end
    for k in keys(quantities)
        haskey(env, Symbol(k)) && error(
            "Quantity name '$k' clashes with a variable, parameter, input or expression"
        )
    end
    qs = Quantity[_quantity(k, v, srcenv) for (k, v) in quantities]
    S = Num[
        Num(parse_expression(inp.source, srcenv, "source of input $(inp.name)", lags)) for
        inp in inputs
    ]
    D = Num[
        if haskey(diffusion, v.name)
            Num(parse_expression(diffusion[v.name], penv, "diffusion of $(v.name)"))
        else
            Num(0)
        end for v in vars
    ]

    # delayed states: lagsym[i, j] = variable i a delay τ_j ago
    nd = length(lags.taus)
    lagsym = Num[
        get(lags.syms, (i, j), Symbolics.variable(Symbol(vars[i].name, "_lag", j))) for
        i in 1:n, j in 1:nd
    ]
    lagvec = vec(lagsym)
    # steady states see a constant history: u(t - τ) = u
    now = Dict(lagsym[i, j] => usym[i] for i in 1:n, j in 1:nd)
    nolag(x) = nd == 0 ? x : [Symbolics.substitute(e, now) for e in x]

    # point model: input = weight × source
    wsym = psym[(end - m + 1):end]
    subs = Dict(ψsym[j] => wsym[j] * S[j] for j in 1:m)
    # point model, delays kept
    Fdelay = m == 0 ? F : [Symbolics.substitute(f, subs) for f in F]
    Fpoint = nolag(Fdelay)
    Jpoint = Symbolics.jacobian(Fpoint, usym)

    build(ex, args...) = Symbolics.build_function(ex, args...; expression=Val{false})
    rhs_oop, rhs_iip = build(Fpoint, usym, psym)
    jac_oop, _ = build(Jpoint, usym, psym)
    ψarg = m == 0 ? [Symbolics.variable(:_noinput)] : ψsym
    Floc = nolag(F)
    _, local_rhs_iip = build(Floc, usym, ψarg, psym)
    local_jac_oop, _ = build(Symbolics.jacobian(Floc, usym), usym, ψarg, psym)
    Sloc = nolag(S)
    input_jac_oop, source_oop, source_iip, source_jac_oop = if m == 0
        nothing, nothing, nothing, nothing
    else
        build(Symbolics.jacobian(Floc, ψsym), usym, ψarg, psym)[1],
        build(Sloc, usym, psym)...,
        build(Symbolics.jacobian(Sloc, usym), usym, psym)[1]
    end
    diffusion_oop, _ = build(D, psym)

    delays = nothing
    if nd > 0
        taus_oop, _ = build(Num.(lags.taus), psym)
        drhs_oop, drhs_iip = build(Fdelay, usym, lagvec, psym)
        jac_now, _ = build(nolag(Symbolics.jacobian(Fdelay, usym)), usym, psym)
        jac_lag, _ = build(nolag(Symbolics.jacobian(Fdelay, lagvec)), usym, psym)
        _, dlocal_rhs_iip = build(F, usym, lagvec, ψarg, psym)
        dlocal_jac_now, _ = build(nolag(Symbolics.jacobian(F, usym)), usym, ψarg, psym)
        dlocal_jac_lag, _ = build(nolag(Symbolics.jacobian(F, lagvec)), usym, ψarg, psym)
        dinput_jac, dsource_iip, dsource_jac_now, dsource_jac_lag = if m == 0
            nothing, nothing, nothing, nothing
        else
            build(nolag(Symbolics.jacobian(F, ψsym)), usym, ψarg, psym)[1],
            build(S, usym, lagvec, psym)[2],
            build(nolag(Symbolics.jacobian(S, usym)), usym, psym)[1],
            build(nolag(Symbolics.jacobian(S, lagvec)), usym, psym)[1]
        end
        delays = DelayParts(
            lags.texts,
            taus_oop,
            drhs_oop,
            drhs_iip,
            jac_now,
            jac_lag,
            dlocal_rhs_iip,
            dlocal_jac_now,
            dlocal_jac_lag,
            dinput_jac,
            dsource_iip,
            dsource_jac_now,
            dsource_jac_lag,
        )
    end
    return Model(
        name,
        description,
        file,
        vars,
        pnames,
        defaults,
        inputs,
        diffusion,
        nonnegative,
        qs,
        record,
        eqs,
        rhs_oop,
        rhs_iip,
        jac_oop,
        local_rhs_iip,
        local_jac_oop,
        input_jac_oop,
        source_oop,
        source_iip,
        source_jac_oop,
        diffusion_oop,
        delays,
        space,
    )
end

"""
    check_kernel_signs(inputs; model = "")

Refuse a kernel that changes sign (the wizard hat). It is applied to the
models that ask for it with `nonnegative_kernels: true` in their `field`
section, such as models of several populations where the sign of a connection
belongs in its synaptic strength.
"""
function check_kernel_signs(inputs; model="")
    bad = [inp.name for inp in inputs if kernel_weight(inp.kernel) == 0.0]
    isempty(bad) && return nothing
    return error(
        "The file of model \"$model\" asks for non-negative kernels (field.nonnegative_kernels), " *
        "but $(join(bad, ", ")) would use a wizard hat, which changes sign. Use an exponential or gaussian kernel.",
    )
end

"""
    set_kernel!(m, kernel; input = "all")

Change the kernel of one field input (or of all of them). The hidden weight
parameter of the input changes with it; rebuild parameters afterwards with
[`model_params`](@ref) or call [`kernel_weights`](@ref) to update an
existing NamedTuple.
"""
function set_kernel!(m::Model, kernel; input="all")
    k = Symbol(kernel)
    k in KERNELS || error("Unknown kernel '$k'. Known: $(join(KERNELS, ", "))")
    old = [inp.kernel for inp in m.inputs]
    for inp in m.inputs
        if (input == "all" || String(inp.name) == String(input))
            inp.kernel = k
        end
    end
    try
        m.nonnegative_kernels && check_kernel_signs(m.inputs; model=m.name)
    catch
        foreach((inp, o) -> inp.kernel = o, m.inputs, old)
        rethrow()
    end
    return m
end

"""
    set_field_dimension!(m, d)

Put the neural field `m` on a line or ring (`d = 1`, the default) or on a
sheet (`d = 2`). Every field analysis (dispersion relation, regimes,
sampling) then uses the kernels of that dimension. In a parameter file:
`dimension = 2` in `[field]`.
"""
function set_field_dimension!(m::Model, d)
    d in (1, 2) || error("field.dimension must be 1 or 2, got $d")
    isempty(m.inputs) &&
        d == 2 &&
        error(
            "Model \"$(m.name)\" has no field inputs; for a 2D reaction–diffusion model set dimensions: 2 in its space section",
        )
    foreach(inp -> inp.dimension = d, m.inputs)
    return m
end

"Number of space dimensions of the neural field: 1 (line or ring) or 2 (sheet)."
field_dimension(m::Model) = isempty(m.inputs) ? 1 : m.inputs[1].dimension

"""
    kernel_weights(m, p)

`p` with the hidden weight parameter of every field input set to the total
weight of its current kernel.
"""
function kernel_weights(m::Model, p)
    isempty(m.inputs) && return p
    w = NamedTuple{Tuple(Symbol("weight_", inp.name) for inp in m.inputs)}(
        Tuple(kernel_weight(inp.kernel) for inp in m.inputs)
    )
    return merge(p, w)
end

"""
    diffusion_coefficients(m, p)

Diffusion coefficient of each variable (0 for variables without diffusion).
"""
diffusion_coefficients(m::Model, p) = m.diffusion_oop([x for x in values(p)])
