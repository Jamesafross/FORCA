# line.jl
# One parameter that moves along a straight line in the plane of two
# (forca continue all | pattern | cycle --vary a,b --line a1,b1,a2,b2).
#
# The first parameter stays an ordinary continuation parameter, and the second is
# made to follow it: LinkedParameters holds the parameter values and changes the second
# whenever the first is set. Everything else (BifurcationKit, onset.jl, patterns/,
# cycles.jl, …) only sees one parameter that moves, kernels and conduction delays included.

"""
    ParameterLine(names, from, to)

The straight line from `from` to `to` (two values each) in the plane of the two parameters
`names`. The first is the one that is moved; the second is a function of it.
"""
struct ParameterLine
    names::NTuple{2,Symbol}
    from::NTuple{2,Float64}
    to::NTuple{2,Float64}
    function ParameterLine(names, from, to)
        names[1] == names[2] && error("A line needs two different parameters")
        all(isfinite, (from..., to...)) || error("The ends of a line must be finite")
        from[1] == to[1] &&
            error("$(names[1]) does not move along this line; name $(names[2]) first")
        return new(Tuple(Symbol.(names)), Tuple(Float64.(from)), Tuple(Float64.(to)))
    end
end

"Value of the second parameter of a [`ParameterLine`](@ref) where the first is `v`."
function second_value(l::ParameterLine, v::Real)
    return l.from[2] + (v - l.from[1]) * ((l.to[2] - l.from[2]) / (l.to[1] - l.from[1]))
end

"""
    LinkedParameters(values, line)

Parameter values (a NamedTuple) of which the second one of `line` follows the first:
[`set_param`](@ref) and BifurcationKit change both together. Otherwise it is used like the
NamedTuple.
"""
struct LinkedParameters{T<:NamedTuple}
    values::T
    line::ParameterLine
end

"The parameter values of a model, as functions take them: see [`model_params`](@ref)."
const Parameters = Union{NamedTuple,LinkedParameters}

_values(p::LinkedParameters) = getfield(p, :values)
Base.getproperty(p::LinkedParameters, name::Symbol) = getproperty(_values(p), name)
Base.propertynames(p::LinkedParameters) = propertynames(_values(p))
Base.getindex(p::LinkedParameters, i) = _values(p)[i]
Base.length(p::LinkedParameters) = length(_values(p))
Base.iterate(p::LinkedParameters, state...) = iterate(_values(p), state...)
Base.keys(p::LinkedParameters) = keys(_values(p))
Base.values(p::LinkedParameters) = values(_values(p))
Base.haskey(p::LinkedParameters, name) = haskey(_values(p), name)
_pvec(p::LinkedParameters) = _pvec(_values(p))

function Base.merge(p::LinkedParameters, changes::NamedTuple)
    line = getfield(p, :line)
    first, second = line.names
    if haskey(changes, first)
        changes = merge(
            changes, NamedTuple{(second,)}((second_value(line, changes[first]),))
        )
    end
    return LinkedParameters(merge(_values(p), changes), line)
end
ConstructionBase.setproperties(p::LinkedParameters, changes::NamedTuple) = merge(p, changes)

# The value of the first parameter at the point of the line nearest to (x, y), each
# parameter measured by how far it moves along the line, and whether (x, y) is on the line
function _nearest_on_line(l::ParameterLine, (x, y))
    dx, dy = l.to .- l.from
    t = dy == 0 ? (x - l.from[1]) / dx : ((x - l.from[1]) / dx + (y - l.from[2]) / dy) / 2
    v = l.from[1] + clamp(t, 0, 1) * dx
    close(a, b, d) = abs(a - b) <= 1e-4 * max(abs(d), 1e-4 * abs(b))
    return v, close(v, x, dx) && close(second_value(l, v), y, dy == 0 ? y : dy)
end

# "sigmaIE = 6.5" at the value v of the first parameter
_second_text(l::ParameterLine, v) = @sprintf("%s = %.6g", l.names[2], second_value(l, v))

"""
    continuation_line(cfg)

The [`ParameterLine`](@ref) of `line = [a1, b1, a2, b2]` in `[continuation]`, in the plane
of the two parameters of `vary = "a,b"`, or `nothing` without `line`.
"""
function continuation_line(cfg::AbstractDict)
    e = _section(cfg, "continuation")
    haskey(e, "line") || return nothing
    m = cfg["_model"]
    names = _names(get(e, "vary", ""))
    length(names) == 2 ||
        error("A line needs its two parameters: --vary a,b --line a1,b1,a2,b2")
    for nm in names
        is_parameter(m, nm) || error(
            "continuation.vary: '$nm' is not a parameter of model \"$(m.name)\" (it has $(join(user_parameters(m), ", ")))",
        )
    end
    ends = e["line"]
    ends isa AbstractVector && length(ends) == 4 && all(x -> x isa Real, ends) || error(
        "The line must be four numbers: $(names[1]) and $(names[2]) at its start, then at its end",
    )
    return ParameterLine(Tuple(names), (ends[1], ends[2]), (ends[3], ends[4]))
end
