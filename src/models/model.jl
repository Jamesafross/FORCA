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
    DelayParts

The delays of a DDE model, compiled. `exprs` are the delay expressions as
written (`tau`, `2*tau` …); the delayed states are passed to the compiled
functions as one vector `lagged` = [u(t - τ₁); u(t - τ₂); …] (variable
order within each block). Build with [`load_model`](@ref).
"""
struct DelayParts
    exprs::Vector{String}
    # p -> [τ₁, τ₂, …]
    taus_oop::Function
    # (u, lagged, p) -> du        point model
    rhs_oop::Function
    # (du, u, lagged, p)
    rhs_iip::Function
    # (u, p) -> ∂f/∂u(t)          at a steady state (constant history)
    jac_now::Function
    # (u, p) -> [∂f/∂u(t-τ₁) … ]  n × (n·m), at a steady state
    jac_lag::Function
    # (du, u, lagged, ψ, p)       field inputs given explicitly
    local_rhs_iip::Function
    # (u, ψ, p)
    local_jac_now::Function
    # (u, ψ, p) -> n × (n·m)
    local_jac_lag::Function
    # (u, ψ, p) -> ∂f/∂ψ
    input_jac::Function
    # (s, u, lagged, p)
    source_iip::Function
    # (u, p)
    source_jac_now::Function
    # (u, p) -> n_inputs × (n·m)
    source_jac_lag::Function
end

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

`points` and `boundary` can be changed in the `space` section of the
settings file.
"""
struct SpaceSpec
    length::Union{Symbol,Float64}
    points::Int
    boundary::Symbol
    dims::Int
    boundary_values::Dict{Symbol,Float64}
    region::Union{Nothing,Region}
end

"""
    Model

A compiled model. Build it with [`load_model`](@ref). Fields:

- `name`, `description`, `file`
- `variables::Vector{StateVariable}`: the states, in order
- `parameter_names::Vector{Symbol}`: user parameters (YAML `parameters`),
  followed by one hidden weight parameter per field input
- `defaults::ParameterValues`: default value of every parameter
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
    defaults::ParameterValues{Float64}
    inputs::Vector{FieldInput}
    diffusion::Dict{Symbol,String}
    formulas::Dict{Symbol,KernelFormula}
    nonnegative_kernels::Bool
    quantities::Vector{Quantity}
    record::Vector{Symbol}
    equations::Vector{String}
    # compiled functions
    # (u, p) -> du                      point model
    rhs_oop::Function
    # (du, u, p) -> du                  point model
    rhs_iip::Function
    # (u, p) -> J                       exact Jacobian
    jac_oop::Function
    # (du, u, ψ, p)                     inputs given explicitly
    local_rhs_iip::Function
    # (u, ψ, p) -> ∂f/∂u at fixed inputs
    local_jac_oop::Function
    # (u, ψ, p) -> ∂f/∂ψ
    input_jac_oop::Function
    # (u, p) -> source values s(u)
    source_oop::Function
    # (s, u, p) -> s
    source_iip::Function
    # (u, p) -> ∂s/∂u
    source_jac_oop::Function
    # p -> coefficient of laplacian(u_j) in equation i, n × n
    diffusion_oop::Function
    # p -> coefficients of dx(u_j), then of dy(u_j), n × 2n
    advection_oop::Function
    cross_diffusion::Bool
    # (dx, dy)
    advection::NTuple{2,Bool}
    # nothing for a model without delays
    delays::Union{Nothing,DelayParts}
    # from the `space` section
    space::Union{Nothing,SpaceSpec}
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
`p` (from [`model_params`](@ref)). Writes into `du` and returns it.
"""
rhs!(du, u::AbstractVector, m::Model, p::Parameters) = (m.rhs_iip(du, u, p); du)

"Out-of-place right-hand side of the point model."
rhs(u::AbstractVector, m::Model, p::Parameters) = m.rhs_oop(u, p)

"""
    jacobian(u, m, p)

Exact Jacobian ∂f/∂u of the point model, from symbolic differentiation.
"""
jacobian(u::AbstractVector, m::Model, p::Parameters) = m.jac_oop(u, p)
