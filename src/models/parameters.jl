# parameters.jl
# The parameter values of a model, as functions take them.
#
# They are used like a named tuple (p.mu, p[1], merge), but the names are data, not part of the
# type as they are in a NamedTuple. All models then share one type, so that Julia compiles
# the continuation and the simulations once, and not again for every model with other names.

"""
    ParameterValues

The parameter values `p` of a model, from [`model_params`](@ref), in the order of the model's
parameters. Read one with `p.mu`, and make a changed copy with [`set_param`](@ref) or
`merge(p, (; mu=2.0))`: the values of `p` itself never change. `keys(p)` are the names,
`values(p)` the numbers and `NamedTuple(p)` both.

With a [`ParameterLine`](@ref) the second parameter of the line follows the first:
`set_param`, `merge` and BifurcationKit change both together.
"""
struct ParameterValues{T<:Real}
    names::Vector{Symbol}
    values::Vector{T}
    line::Union{Nothing,ParameterLine}
    function ParameterValues(
        names::Vector{Symbol}, values::Vector{T}, line=nothing
    ) where {T<:Real}
        length(names) == length(values) ||
            error("$(length(names)) parameter names for $(length(values)) values")
        return new{T}(names, values, line)
    end
end

# `p.name` is a parameter, which may be called "values" or "line": the fields are read with these
_names(p::ParameterValues) = getfield(p, :names)
_values(p::ParameterValues) = getfield(p, :values)
parameter_line(p::ParameterValues) = getfield(p, :line)

"The same values, of which the second parameter of `line` follows the first from now on."
function on_line(p::ParameterValues, line::ParameterLine)
    return ParameterValues(_names(p), _values(p), line)
end

_position(p::ParameterValues, name::Symbol) = findfirst(==(name), _names(p))
function _known_position(p::ParameterValues, name::Symbol)
    i = _position(p, name)
    isnothing(i) &&
        error("There is no parameter '$name'. There are: $(join(_names(p), ", "))")
    return i
end

Base.getproperty(p::ParameterValues, name::Symbol) = _values(p)[_known_position(p, name)]
Base.propertynames(p::ParameterValues) = Tuple(_names(p))
Base.@propagate_inbounds Base.getindex(p::ParameterValues, i::Integer) = _values(p)[i]
Base.getindex(p::ParameterValues, name::Symbol) = getproperty(p, name)
Base.length(p::ParameterValues) = length(_values(p))
Base.iterate(p::ParameterValues, state...) = iterate(_values(p), state...)
Base.eltype(::Type{ParameterValues{T}}) where {T} = T
Base.keys(p::ParameterValues) = Tuple(_names(p))
Base.values(p::ParameterValues) = copy(_values(p))
Base.haskey(p::ParameterValues, name::Symbol) = name in _names(p)
Base.NamedTuple(p::ParameterValues) = NamedTuple{keys(p)}(Tuple(_values(p)))

# Equal as named tuples are: the same names in the same order, with the same values
function Base.:(==)(p::ParameterValues, q::ParameterValues)
    return _names(p) == _names(q) && _values(p) == _values(q)
end
function Base.isequal(p::ParameterValues, q::ParameterValues)
    return _names(p) == _names(q) && isequal(_values(p), _values(q))
end
Base.hash(p::ParameterValues, h::UInt) = hash(_values(p), hash(_names(p), h))

Base.show(io::IO, p::ParameterValues) = print(io, "ParameterValues", NamedTuple(p))

# The values with number i replaced by v, and with it the one that follows it on a line. The
# new values can be of another type, such as the dual numbers of ForwardDiff
function _with_value(p::ParameterValues{T}, i::Int, v::S) where {T<:Real,S<:Real}
    x = Vector{promote_type(T, S)}(_values(p))
    x[i] = v
    line = parameter_line(p)
    if !isnothing(line) && _names(p)[i] == line.names[1]
        x[_known_position(p, line.names[2])] = second_value(line, v)
    end
    return ParameterValues(_names(p), x, line)
end

function Base.merge(p::ParameterValues, changes::AbstractVector{<:Pair{Symbol}})
    line = parameter_line(p)
    # the first parameter of a line last: the second follows it, whatever `changes` says
    moves(change) = !isnothing(line) && change.first == line.names[1]
    for (name, v) in sort(changes; by=moves)
        p = _with_value(p, _known_position(p, name), v)
    end
    return p
end
function Base.merge(p::ParameterValues, changes::NamedTuple)
    return merge(p, Pair{Symbol,Real}[name => v for (name, v) in pairs(changes)])
end
ConstructionBase.setproperties(p::ParameterValues, changes::NamedTuple) = merge(p, changes)

# Which parameter BifurcationKit varies: number `index`, called `name`. Like the names of
# ParameterValues, neither is part of the type, as the name is in the lens `@optic _.name`.
struct ParameterName
    name::Symbol
    index::Int
end
const ParameterLens = IndexLens{Tuple{ParameterName}}
Base.getindex(p::ParameterValues, n::ParameterName) = _values(p)[n.index]
Base.setindex(p::ParameterValues, v, n::ParameterName) = _with_value(p, n.index, v)
BK.get_lens_symbol(l::ParameterLens) = only(l.indices).name

"The parameter values of a model, as functions take them: see [`model_params`](@ref)."
const Parameters = ParameterValues
