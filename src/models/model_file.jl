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
#   field:        optional spatial structure: nonlocal inputs (kernels, built in or
#                 given as formulas, with conduction delays) and diffusion, for the field analysis
#   quantities:   optional quantities computed from the variables, for the plots of a field simulation
#   record:       optional list of variables shown along branches and in plots
#
# See docs/src/model_files.md for the full format.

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

    raw_parameters = get(y, "parameters", _YAMLDict())
    parameter_names = Symbol[Symbol(k) for k in keys(raw_parameters)]
    parameter_values = Float64[Float64(v) for v in values(raw_parameters)]
    variables = _read_variables(get(y, "variables", nothing), parameter_names, path)
    variable_names = [v.name for v in variables]

    field = get(y, "field", _YAMLDict())
    nonnegative = get(field, "nonnegative_kernels", false)
    nonnegative isa Bool ||
        error("field.nonnegative_kernels in $path must be true or false, not $nonnegative")
    formulas = _read_kernels(get(field, "kernels", nothing), parameter_names; nonnegative)
    inputs = _read_inputs(field, kernels, formulas, parameter_names)
    nonnegative && check_kernel_signs(inputs; model=name)
    # diffusion: top level (reaction–diffusion models) or under field
    raw_diffusion = merge(
        something(get(field, "diffusion", nothing), _YAMLDict()),
        get(y, "diffusion", _YAMLDict()),
    )
    diffusion = Dict{Symbol,String}(Symbol(k) => string(v) for (k, v) in raw_diffusion)
    for k in keys(diffusion)
        k in variable_names || error("Diffusion given for '$k', which is not a variable")
    end

    # hidden weight parameter for each input (its value follows the kernel)
    raw_names = copy(parameter_names)
    append!(parameter_names, [Symbol("weight_", inp.name) for inp in inputs])
    values_so_far = NamedTuple{Tuple(raw_names)}(Tuple(parameter_values))
    append!(parameter_values, [input_weight(inp, values_so_far) for inp in inputs])
    defaults = NamedTuple{Tuple(parameter_names)}(Tuple(parameter_values))

    equations = _read_equations(get(y, "equations", nothing), variable_names, path)
    record = Symbol.(get(y, "record", String.(variable_names[1:min(2, end)])))
    for r in record
        r in variable_names || error("record: '$r' is not a variable")
    end
    space = if haskey(y, "space")
        folder = dirname(abspath(path))
        _space_spec(y["space"], variable_names, parameter_names; folder)
    else
        nothing
    end

    return _compile(
        name,
        description,
        abspath(path),
        variables,
        parameter_names,
        defaults,
        inputs,
        diffusion,
        record,
        equations,
        get(y, "expressions", _YAMLDict());
        space,
        formulas,
        nonnegative,
        quantities=get(y, "quantities", _YAMLDict()),
    )
end

# The `variables` section: a mapping `name: range`, or a list of names
function _read_variables(raw, parameter_names, path)
    isnothing(raw) && error("Model file $path has no 'variables'")
    read_one(v::AbstractDict) = _variable(first(keys(v)), first(values(v)))
    read_one(v) = _variable(v, nothing)
    variables = if raw isa AbstractDict
        [_variable(k, v) for (k, v) in raw]
    else
        [read_one(v) for v in raw]
    end
    names = [v.name for v in variables]
    allunique(names) || error("Duplicate variable names in $path")
    clash = intersect(names, parameter_names)
    isempty(clash) ||
        error("Names used both as variable and parameter: $(join(clash, ", "))")
    return variables
end

# The `inputs` of the `field` section; `kernels` can replace the kernel of each
function _read_inputs(field, kernels, formulas, parameter_names)
    inputs = FieldInput[]
    for (name, spec) in something(get(field, "inputs", nothing), _YAMLDict())
        from_file = get(spec, "kernel", "exponential")
        kernel = Symbol(get(kernels, String(name), get(kernels, "all", from_file)))
        _check_kernel_name(kernel, formulas, " for input $name")
        speed = get(spec, "speed", nothing)
        input = FieldInput(
            Symbol(name),
            string(spec["source"]),
            kernel,
            Symbol(get(spec, "scale", "sigma")),
            isnothing(speed) ? nothing : Symbol(speed),
            1,
            formula_for_input(formulas, kernel),
        )
        push!(inputs, input)
    end
    for input in inputs
        input.scale in parameter_names || error(
            "Field input $(input.name): scale parameter '$(input.scale)' is not in parameters",
        )
        isnothing(input.speed) ||
            input.speed in parameter_names ||
            error(
                "Field input $(input.name): speed parameter '$(input.speed)' is not in parameters",
            )
    end
    return inputs
end

# The `equations` section as text, one for each variable, in the order of the variables
function _read_equations(raw, variable_names, path)
    isnothing(raw) && error("Model file $path has no 'equations'")
    equations = Dict(Symbol(k) => string(v) for (k, v) in raw)
    for v in variable_names
        haskey(equations, v) || error("No equation for variable '$v' in $path")
    end
    for k in keys(equations)
        k in variable_names || error("Equation given for '$k', which is not a variable")
    end
    return [equations[v] for v in variable_names]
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
