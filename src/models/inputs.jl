# inputs.jl
# The nonlocal inputs of a field model: checks of the kernels, and changing the kernel or the
# dimension of a model that is already loaded.

"""
    check_kernel_signs(inputs; model = "")

Refuse a kernel that changes sign (the wizard hat). It is applied to the
models that ask for it with `nonnegative_kernels: true` in their `field`
section, such as models of several populations where the sign of a connection
belongs in its synaptic strength.
"""
function check_kernel_signs(inputs; model="")
    bad = [
        inp.name for
        inp in inputs if isnothing(inp.formula) && kernel_weight(inp.kernel) == 0.0
    ]
    isempty(bad) && return nothing
    return error(
        "The file of model \"$model\" asks for non-negative kernels (field.nonnegative_kernels), " *
        "but $(join(bad, ", ")) would use a wizard hat, which changes sign. Use an exponential or gaussian kernel, or your own.",
    )
end

"""
    set_kernel!(m, kernel; input = "all")

Change the kernel of one field input (or of all of them) to a built-in one or one of the
model file's own. The hidden weight
parameter of the input changes with it; rebuild parameters afterwards with
[`model_params`](@ref) or call [`kernel_weights`](@ref) to update an
existing NamedTuple.
"""
function set_kernel!(m::Model, kernel; input="all")
    k = Symbol(kernel)
    _check_kernel_name(k, m.formulas)
    old = [(inp.kernel, inp.formula) for inp in m.inputs]
    for inp in m.inputs
        if (input == "all" || String(inp.name) == String(input))
            inp.kernel, inp.formula = k, formula_for_input(m.formulas, k)
        end
    end
    try
        m.nonnegative_kernels && check_kernel_signs(m.inputs; model=m.name)
    catch
        foreach((inp, o) -> (inp.kernel, inp.formula) = o, m.inputs, old)
        rethrow()
    end
    return m
end

"""
    set_field_dimension!(m, d)

Put the neural field `m` in one (`d = 1`, the default) or
two (`d = 2`) dimensions. Every field analysis (dispersion relation, regimes,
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

"Number of space dimensions of the neural field: 1 or 2."
field_dimension(m::Model) = isempty(m.inputs) ? 1 : m.inputs[1].dimension

"""
    kernel_weights(m, p)

`p` with the hidden weight parameter of every field input set to the total
weight of its current kernel.
"""
function kernel_weights(m::Model, p::Parameters)
    isempty(m.inputs) && return p
    w = NamedTuple{Tuple(Symbol("weight_", inp.name) for inp in m.inputs)}(
        Tuple(Float64(input_weight(inp, p)) for inp in m.inputs)
    )
    return merge(p, w)
end

"""
    diffusion_coefficients(m, p)

Diffusion coefficient of each variable (0 for variables without diffusion). An error for a
model with cross-diffusion, which has a matrix of them ([`diffusion_matrix`](@ref)).
"""
function diffusion_coefficients(m::Model, p::Parameters)
    m.cross_diffusion && error(
        "This does not work for a model with cross-diffusion (the laplacian of one variable in the equation of another)",
    )
    return diag(diffusion_matrix(m, p))
end

"""
    diffusion_matrix(m, p)

The matrix D of diffusion coefficients: equation i has Σⱼ Dᵢⱼ ∇²uⱼ.
"""
diffusion_matrix(m::Model, p::Parameters) = m.diffusion_oop([x for x in values(p)])

"""
    advection_matrices(m, p)

The matrices `(Cx, Cy)` of the coefficients of first derivatives in space: equation i has
Σⱼ Cxᵢⱼ ∂uⱼ/∂x + Cyᵢⱼ ∂uⱼ/∂y. A variable carried to the right at speed c has Cxᵢᵢ = -c.
"""
function advection_matrices(m::Model, p::Parameters)
    C, n = m.advection_oop([x for x in values(p)]), length(m.variables)
    return C[:, 1:n], C[:, (n + 1):end]
end

"Does model `m` have first derivatives in space (`dx`, `dy`)?"
has_advection(m::Model) = any(m.advection)

"Is anything in model `m` coupled in space: field inputs, or derivatives in space?"
function is_spatial(m::Model)
    return !isempty(m.inputs) ||
           !isempty(m.diffusion) ||
           m.cross_diffusion ||
           has_advection(m)
end
