# model.jl
# The types a model is made of, and the functions that evaluate it: rhs, jacobian, quantities.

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

with kernel `w` of type `kernel` (one of `KERNELS`, or the model file's own `formula`) and spatial scale given by the parameter
`scale`, and the conduction speed given by the parameter `speed` (`nothing`
means instantaneous). For a spatially homogeneous state the input equals
`input_weight(input, p) * source`, which is what the point (mass) model uses.
`dimension` is the number of space dimensions the field lives in (1 or 2).
"""
mutable struct FieldInput
    name::Symbol
    source::String
    kernel::Symbol
    scale::Symbol
    speed::Union{Symbol,Nothing}
    dimension::Int               # 1: line or ring, 2: sheet (set_field_dimension!)
    formula::Union{Nothing,KernelFormula}   # of a kernel that is not built in
end
function FieldInput(name, source, kernel, scale, speed)
    return FieldInput(name, source, kernel, scale, speed, 1, nothing)
end

"""
    Quantity

Something computed from the variables of a model at one place and time, to
look at in a field simulation (`simulate_space.show`), such as the synchrony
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
- `inputs::Vector{FieldInput}`: the nonlocal inputs of a neural field
- `diffusion::Dict{Symbol,String}`: the diffusion coefficient of each variable that has one,
  from the `diffusion` section or from `laplacian(…)` in its own equation
- `cross_diffusion`, `advection`: whether an equation has the laplacian of another variable,
  and whether any has `dx(…)` and `dy(…)` (see [`diffusion_matrix`](@ref),
  [`advection_matrices`](@ref))
- `formulas::Dict{Symbol,KernelFormula}`: the kernels that the model file defines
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
    formulas::Dict{Symbol,KernelFormula}
    nonnegative_kernels::Bool
    quantities::Vector{Quantity}
    record::Vector{Symbol}
    equations::Vector{String}
    # compiled functions
    # (u, p) -> du                      point model
    rhs_oop::Any
    # (du, u, p) -> du                  point model
    rhs_iip::Any
    # (u, p) -> J                       exact Jacobian
    jac_oop::Any
    # (du, u, ψ, p)                     inputs given explicitly
    local_rhs_iip::Any
    # (u, ψ, p) -> ∂f/∂u at fixed inputs
    local_jac_oop::Any
    # (u, ψ, p) -> ∂f/∂ψ
    input_jac_oop::Any
    # (u, p) -> source values s(u)
    source_oop::Any
    # (s, u, p) -> s
    source_iip::Any
    # (u, p) -> ∂s/∂u
    source_jac_oop::Any
    # p -> coefficient of laplacian(u_j) in equation i, n × n
    diffusion_oop::Any
    # p -> coefficients of dx(u_j), then of dy(u_j), n × 2n
    advection_oop::Any
    cross_diffusion::Bool
    # (dx, dy)
    advection::NTuple{2,Bool}
    # DelayParts, or nothing for a model without delays
    delays::Any
    # SpaceSpec from the `space` section, or nothing
    space::Any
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
        m.cross_diffusion ? ", cross-diffusion" : "",
        any(m.advection) ? ", advection" : "",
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
