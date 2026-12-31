# events.jl
# Fast, continuation-free location of bifurcations along one parameter,
# using steady states plus eigenvalues only, at the mass level (point-model
# Jacobian) or the field level (exact spectrum over wavenumbers). Used by the
# sensitivity scan, parameter sampling, field onset maps and the pipeline,
# where running BifurcationKit thousands of times would be too slow.

"""
    Event

A bifurcation found along a parameter: `type` (a [`Probe`](@ref) mode type
for a loss of stability, or `:fold` when two steady states appear or
disappear), parameter value `param`, frequency `ω`, critical wavenumber `k`
(field level) and the steady `state` there.
"""
struct Event
    type::Symbol
    param::Float64
    ω::Float64
    k::Float64
    state::Vector{Float64}
end

_state_distance(u, w) = maximum(abs, u .- w) / (1 + maximum(abs, u))

function _nearest_state(L::Level, p, name, v, u)
    pv = set_param(p, name, v)
    # follow the state by Newton from u first; search everything only if that fails
    w, ok = newton(L.model, pv, u; max_iter=L.settings.max_iter, tol=L.settings.tol)
    ok && _is_admissible(L.model, w) && _state_distance(u, w) < 0.2 && return w
    eqs = level_states(L, pv; hints=[u])
    isempty(eqs) && return nothing
    return eqs[argmin([_state_distance(u, w) for w in eqs])]
end

# Bisect a stability change of the state tracked from u between a and b.
function _bisect_stability(L::Level, p, name, a, b, u; steps=50)
    ua = _nearest_state(L, p, name, a, u)
    isnothing(ua) && return nothing
    sa = sign(level_probe(L, ua, set_param(p, name, a)).growth)
    ref, refb = ua, nothing
    for _ in 1:steps
        mid = (a + b) / 2
        um = _nearest_state(L, p, name, mid, ref)
        isnothing(um) && return nothing
        if sign(level_probe(L, um, set_param(p, name, mid)).growth) == sa
            a, ref = mid, um
        else
            b, refb = mid, um
        end
        abs(b - a) <= 1e-12 * (1 + abs(a)) && break
    end
    # classify with the unstable side, where the critical mode is growing
    u_unst, v_unst = sa > 0 ? (ref, a) : (something(refb, ref), b)
    pr = level_probe(L, u_unst, set_param(p, name, v_unst))
    return Event(pr.type, (a + b) / 2, pr.ω, pr.k, ref)
end

# Bisect a change in the number of steady states between a and b.
function _bisect_count(L::Level, p, name, a, b, hints; steps=50)
    na = length(level_states(L, set_param(p, name, a); hints))
    for _ in 1:steps
        mid = (a + b) / 2
        if length(level_states(L, set_param(p, name, mid); hints)) == na
            a = mid
        else
            b = mid
        end
        abs(b - a) <= 1e-12 * (1 + abs(a)) && break
    end
    eqs = level_states(L, set_param(p, name, a); hints)
    return Event(:fold, (a + b) / 2, 0.0, 0.0, isempty(eqs) ? Float64[] : eqs[end])
end

"""
    locate_events(level, p, name, prange; n = 300, steps = 50)

Every loss or gain of stability and every fold of steady states as
parameter `name` goes through `prange`. Steady states are found on an
`n`-point grid (each search also starts from the states of the previous grid
point) and tracked by nearest neighbour; every change of sign of the growth
rate, or of the number of states, is refined by bisection. At the field
level the growth rate is the maximum over wavenumbers, so Turing and
Turing–Hopf onsets are found too. Two events closer than one grid spacing
can be missed: raise `n`. Returns a vector of [`Event`](@ref) sorted by
parameter value.
"""
function locate_events(L::Level, p, name, prange; n=300, steps=50)
    vals = range(prange[1], prange[2]; length=n)
    data = Vector{Vector{Tuple{Vector{Float64},Float64}}}(undef, n)
    prev = Vector{Float64}[]
    for (i, v) in enumerate(vals)
        pv = set_param(p, name, v)
        sts = level_states(L, pv; hints=prev)
        data[i] = [(u, level_probe(L, u, pv).growth) for u in sts]
        prev = sts
    end
    events = Event[]
    for i in 1:(n - 1)
        if length(data[i]) != length(data[i + 1])
            hints = vcat(first.(data[i]), first.(data[i + 1]))
            push!(events, _bisect_count(L, p, name, vals[i], vals[i + 1], hints; steps))
        end
        isempty(data[i + 1]) && continue
        for (u, r) in data[i]
            j = argmin([_state_distance(u, w) for (w, _) in data[i + 1]])
            w, s = data[i + 1][j]
            _state_distance(u, w) > 0.2 && continue
            sign(r) == sign(s) && continue
            ev = _bisect_stability(L, p, name, vals[i], vals[i + 1], u; steps)
            isnothing(ev) || push!(events, ev)
        end
    end
    sort!(events; by=e -> e.param)
    out = Event[]   # drop duplicates (same crossing seen from two tracked states)
    for e in events
        any(
            f -> f.type == e.type && abs(f.param - e.param) < 1e-8 * (1 + abs(e.param)), out
        ) || push!(out, e)
    end
    return out
end

"""
    relocate_event(level, p, name, e, width; n = 40)

Find the event of the same type as `e` nearest to `e.param` within
`e.param ± width` (for slightly changed parameters `p`). Returns its
parameter value, or NaN if it has gone.
"""
function relocate_event(L::Level, p, name, e::Event, width; n=40)
    evs = locate_events(L, p, name, (e.param - width, e.param + width); n)
    same = filter(f -> f.type == e.type, evs)
    isempty(same) && return NaN
    return same[argmin([abs(f.param - e.param) for f in same])].param
end

"""
    write_events(path, name, events, m)

Save events as CSV: type, parameter value, k_c, ω_c and the steady state.
"""
function write_events(path, name, events, m::Model)
    open(path, "w") do io
        println(io, "type,$name,k_c,omega_c,", join(variable_names(m), ","))
        for ev in events
            st = isempty(ev.state) ? fill(NaN, n_variables(m)) : ev.state
            println(
                io,
                ev.type,
                ",",
                @sprintf("%.10g,%.6g,%.6g,", ev.param, ev.k, ev.ω),
                join((@sprintf("%.10g", x) for x in st), ","),
            )
        end
    end
    return path
end

"""
    read_events(path)

Read an events CSV written by [`write_events`](@ref).
"""
function read_events(path)
    lines = readlines(path)
    return [
        begin
            c = split(l, ',')
            Event(
                Symbol(c[1]),
                parse(Float64, c[2]),
                parse(Float64, c[4]),
                parse(Float64, c[3]),
                parse.(Float64, c[5:end]),
            )
        end for l in lines[2:end] if !isempty(strip(l))
    ]
end
