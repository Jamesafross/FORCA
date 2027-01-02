# results.jl
# A bifurcation diagram as plain data: a dictionary with every branch and every bifurcation,
# in the same layout for each kind of `forca continue`, and as one JSON file (results.json),
# so that it can be plotted or analysed elsewhere. The CSV files and figures of each command
# are written by the command itself.

const RESULTS_FILE = "results.json"
# goes up when the layout changes in a way that breaks programs that read it
const RESULTS_FORMAT = 2

const _Dict = OrderedDict{String,Any}

# name => values for each of `names`, with one column of `table` each
function _by_name(names, columns)
    return _Dict(string(n) => collect(Float64, c) for (n, c) in zip(names, columns))
end
function _state(m::Model, u::AbstractVector)
    return _Dict(String(n) => Float64(x) for (n, x) in zip(variable_names(m), u))
end
function _states(m::Model, us)
    return _by_name(variable_names(m), [[u[i] for u in us] for i in 1:n_variables(m)])
end

function _header(kind, m::Model, p::Parameters, parameters, ranges)
    d = _Dict(
        "format" => RESULTS_FORMAT,
        "kind" => kind,
        "model" => m.name,
        "variables" => String.(collect(variable_names(m))),
        "parameters" =>
            _Dict(String(n) => Float64(getproperty(p, n)) for n in user_parameters(m)),
    )
    for (key, name, range) in zip(("param", "param2"), parameters, ranges)
        d[key * "_name"] = String(name)
        d[key * "_range"] = collect(Float64, range)
    end
    foreach(key -> d[key] = _Dict(), ("points", "branches", "curves", "curve_points"))
    return d
end

# Names such as LPC1, LPC2, for points that have none, in the order they are added
function _add_numbered!(points, letters, fields)
    n = 1
    while haskey(points, "$letters$n")
        n += 1
    end
    return points["$letters$n"] = _Dict(fields)
end

const CYCLE_POINTS = Dict(
    :fold => ("LPC", "fold_of_cycles"),
    :pd => ("PD", "period_doubling"),
    :ns => ("NS", "neimark_sacker"),
    :bp => ("BPC", "branch_point_of_cycles"),
    :snic => ("SNIC", "snic"),
    :homoclinic => ("HOM", "homoclinic"),
)

# `q` is one of `named_cycles`
function _add_cycle!(d, m::Model, q)
    rec, name, c = recorded_variables(m), "cycle_$(q.name)", q.cycle
    d["branches"][name] = _Dict(
        "type" => "cycle",
        "from" => q.name,
        "param" => copy(c.values),
        "max" => _by_name(rec, eachcol(c.high)),
        "min" => _by_name(rec, eachcol(c.low)),
        "period" => copy(c.period),
        # cycles found by simulation (delay equations) have no multiplier
        "largest_multiplier" =>
            has_delays(m) ? fill(NaN, length(c.values)) : copy(c.multiplier),
        "stable" => collect(Bool, is_stable(c)),
    )
    # found by simulation: it starts at no bifurcation
    if !isnan(c.found_at)
        d["branches"][name]["from"] = "simulation"
        d["branches"][name]["found_at"] = c.found_at
        d["branches"][name]["closed"] = c.closed
    end
    if c.refined > 0
        d["branches"][name]["mesh_intervals"] = c.refined
    end
    if c.coarse
        d["branches"][name]["note"] = _describe_mesh(c)
    end
    isempty(c.abrupt) || (
        d["branches"][name]["abrupt_growth"] = map(c.abrupt) do a
            ends = [a.from, a.to]
            return _Dict(
                "type" => a.canard ? "canard_explosion" : "abrupt_growth",
                "param" => a.value,
                "param_range" => collect(extrema(c.values[(a.from):(a.to)])),
                "max" => _by_name(rec, eachcol(c.high[ends, :])),
                "min" => _by_name(rec, eachcol(c.low[ends, :])),
                "period" => c.period[ends],
            )
        end
    )
    for (i, e) in enumerate(c.events)
        d["points"][q.points[i]] = _Dict(
            "type" => CYCLE_POINTS[e.type][2],
            "branch" => name,
            "param" => e.value,
            "max" => _Dict(String(r) => x for (r, x) in zip(rec, e.high)),
            "min" => _Dict(String(r) => x for (r, x) in zip(rec, e.low)),
            # a period doubling whose cycles of twice the period were not followed
            (haskey(c.notes, i) ? ["note" => c.notes[i]] : [])...,
        )
    end
end

"""
    results_dict(res)

A bifurcation diagram as a dictionary of plain numbers, strings and vectors. `res` is what
[`explore`](@ref), [`continue_all`](@ref), [`two_parameter_curves`](@ref) or
[`explore_space`](@ref) returns, or the matching `run_…` function. The layout is the same
for all of them:

- `"model"`, `"variables"`, `"parameters"` (every value of the set), `"param_name"` and
  `"param_range"`, the parameter that was moved
  (`"param2_name"` and `"param2_range"` for a second one), and `"kind"`: `"steady-state"`, `"branches"`, `"two-par"` or `"space"`;
- `"points"`: every bifurcation by name, such as `"H1"`, each with its `"type"`, the
  `"branch"` it is on, `"param"`, and its `"state"`, or `"max"` and `"min"`;
- `"branches"`: every branch by name, such as `"steady_1"` or `"cycle_H1"`, the cycles that
  start at `H1` (`"cycle_PD1"`: those of twice the period that start at the period doubling
  `PD1`). Each has a `"type"` (`"steady"`, `"cycle"`, `"pattern"`
  or `"wave"`), and, point by point along it, `"param"` and `"stable"`. A steady branch has the state of every variable in `"values"`; the others have `"max"`
  and `"min"`, and `"from"`, the point they start at. Cycles also have their `"period"`, patterns and waves their `"wavenumber"` and a `"profile"`;
- `"curves"`: two-parameter curves by name, with `"type"`, `"param"` and `"param2"`. For
  `"steady-state"`, curve `"H1"` is the one through the point `H1`, and its
  `"points"` are all the points it goes through;
- `"curve_points"`: the codimension-two points by name, such as `"BT1"`, with `"type"`,
  `"param"`, `"param2"` and the curves they are `"on"`.

```julia
d = results_dict(res)
d["points"]["H1"]["param"]                   # where the first Hopf point is
d["branches"]["cycle_H1"]["period"]          # the period of the cycles that start there
```

[`save_results`](@ref) writes it to a JSON file and [`load_results`](@ref) reads it back.
"""
function results_dict(res::ContinuationResult)
    return haskey(res, :homogeneous) ? _space_dict(res) : _steady_state_dict(res)
end

const POINT_TYPES = Dict(
    :bp => "branch_point", :nd => "branch_point", :real => "branch_point"
)
_point_type(t::Symbol) = get(POINT_TYPES, t, String(t))

function _steady_state_dict(res)
    m, p, s1 = res.model, res.params, res.param1
    two = !isnothing(res.param2)
    d = _header(
        "steady-state",
        m,
        p,
        two ? (s1, res.param2) : (s1,),
        two ? (res.range1, res.range2) : (res.range1,),
    )
    names = _point_names(res)
    for (b, br) in enumerate(res.equilibria)
        values = if length(br.sol) == length(br.param)
            _states(m, [s.x for s in br.sol])
        else
            _by_name(recorded_variables(m), [getproperty(br, r) for r in recorded_variables(m)])
        end
        d["branches"]["steady_$b"] = _Dict(
            "type" => "steady",
            "param" => collect(Float64, br.param),
            "values" => values,
            "stable" => collect(Bool, br.stable),
        )
    end
    for ((b, i), name) in sort(
        collect(names); by=q -> (res.equilibria[q[1][1]].specialpoint[q[1][2]].param, q[2])
    )
        br = res.equilibria[b]
        sp = br.specialpoint[i]
        q = _Dict(
            "type" => _point_type(sp.type),
            "branch" => "steady_$b",
            "param" => Float64(sp.param),
            "state" => _state(m, sp.x),
        )
        if sp.type == :hopf
            q["omega"] = abs(imag(_hopf_eig(m, br, sp)))
        end
        d["points"][name] = q
    end
    foreach(q -> _add_cycle!(d, m, q), _named_orbits(res))
    two || return d
    p2 = Float64(getproperty(p, res.param2))
    for (type, curves) in (("fold", res.folds), ("hopf", res.hopfs))
        xs, ys = [collect(Float64, getproperty(cv, s1)) for cv in curves],
        [collect(Float64, cv.param) for cv in curves]
        points = [name => q["param"] for (name, q) in d["points"] if q["type"] == type]
        through = _points_on_curves(points, xs, ys, p2)
        keys_ = [
            isempty(names) ? "$(type)_curve_$c" : first(names) for
            (c, names) in enumerate(through)
        ]
        for (key, names, x, y) in zip(keys_, through, xs, ys)
            d["curves"][key] = _Dict(
                "type" => type, "points" => names, "param" => x, "param2" => y
            )
        end
        for q in res.codim2_points
            q.on == Symbol(type) && !isempty(keys_) || continue
            c = argmin([_polyline_distance(x, y, q.p1, q.p2) for (x, y) in zip(xs, ys)])
            _add_numbered!(
                d["curve_points"],
                point_label(string(q.type)),
                [
                    "type" => string(q.type),
                    "param" => Float64(q.p1),
                    "param2" => Float64(q.p2),
                    "on" => [keys_[c]],
                ],
            )
        end
    end
    for (c, sw) in enumerate(res.switched)
        d["curves"]["switched_$c"] = _Dict(
            "type" => "switched",
            "from" => point_label(string(sw.from)),
            "param" => collect(Float64, getproperty(sw.curve, s1)),
            "param2" => collect(Float64, sw.curve.param),
        )
    end
    return d
end

# The names of the one-parameter bifurcations (name => value) that each two-parameter curve
# (xs, ys) goes through at p2, the value of the second parameter in the set. Each point goes
# to the curve closest to it.
function _points_on_curves(points, xs, ys, p2)
    through = [String[] for _ in xs]
    isempty(xs) && return through
    for (name, v) in points
        distances = [_polyline_distance(x, y, v, p2) for (x, y) in zip(xs, ys)]
        minimum(distances) < 1e-3 * (1 + abs(v) + abs(p2)) &&
            push!(through[argmin(distances)], name)      # as _curve_contains
    end
    return through
end

function _space_dict(res)
    m, G, r = res.model, res.G, String(res.model.record[1])
    d = _header("space", m, res.params, (res.param1,), (res.range1,))
    column(br, part) = _Dict(r => collect(Float64, getproperty(br, Symbol(r, part))))
    start(pt) = something(
        findfirst(
            q -> q["type"] == "branch_point" && q["param"] == pt.from.param, d["points"]
        ),
        "",
    )
    function add!(name, type, br, more...)
        d["branches"][name] = _Dict(
            "type" => type,
            more...,
            "param" => collect(Float64, br.param),
            "mean" => column(br, "_mean"),
            "max" => column(br, "_max"),
            "min" => column(br, "_min"),
            "stable" => collect(Bool, br.stable),
        )
        for sp in br.specialpoint
            sp.type in (:fold, :hopf, :bp, :nd) || continue
            _add_numbered!(
                d["points"],
                Dict(:fold => "F", :hopf => "H", :bp => "B", :nd => "B")[sp.type],
                [
                    "type" => _point_type(sp.type),
                    "branch" => name,
                    "param" => Float64(sp.param),
                    "double" => sp.type == :nd,
                ],
            )
        end
    end
    foreach(((b, br),) -> add!("steady_$b", "steady", br), enumerate(res.homogeneous))
    for (i, pt) in enumerate(res.patterns)
        sol, n = pt.branch.sol[end], G.grid.n_points
        place = grid_coordinates(G, set_param(res.params, res.param1, sol.p))
        axes_ = if G.grid.dims == 1
            ["x" => collect(Float64, place)]
        else
            ["x" => collect(Float64, place[1]), "y" => collect(Float64, place[2])]
        end
        profile = _Dict(
            "param" => Float64(sol.p),
            axes_...,
            "values" => _by_name(
                variable_names(m), [sol.x[((v - 1) * n + 1):(v * n)] for v in 1:G.n]
            ),
        )
        add!("pattern_$i", "pattern", pt.branch, "from" => start(pt), "profile" => profile)
    end
    return d
end

function results_dict(found::BranchMap)
    m, nm = found.model, found.name
    d = _header("branches", m, found.params, (nm,), (found.range,))
    l = found.line
    isnothing(l) || (
        d["line"] = _Dict(
            "names" => String.(collect(l.names)),
            "from" => collect(l.from),
            "to" => collect(l.to),
        )
    )
    for (b, br) in enumerate(found.branches)
        d["branches"]["steady_$b"] = _Dict(
            "type" => "steady",
            "param" => copy(br.values),
            "values" => _states(m, br.states),
            "growth" => copy(br.growths),
            "stable" => collect(Bool, br.growths .< 0),
        )
    end
    for f in found.followed
        o = f.point.onset
        q = _Dict(
            "type" => _point_type(o.type),
            "branch" => "steady_$(f.point.branch)",
            "param" => o.param,
            "state" => _state(m, o.state),
            "unstable_side" => o.unstable_above ? "above" : "below",
        )
        if o.k > 0
            q["wavenumber"] = o.k
        end
        if o.ω > 0
            q["omega"] = o.ω
        end
        d["points"][f.point.name] = q
    end
    for f in found.followed
        isnothing(f.pattern) || _add_pattern!(d, m, f.pattern, found.set, f.point.name)
    end
    foreach(q -> _add_cycle!(d, m, q), named_cycles(found))
    foreach(w -> _add_wave!(d, m, found.params, w.second, found.set, w.first), found.waves)
    isnothing(l) ||
        foreach(q -> q["param2"] = second_value(l, q["param"]), values(d["points"]))
    isnothing(l) ||
        foreach(b -> b["param2"] = second_value.(Ref(l), b["param"]), values(d["branches"]))
    d["warnings"] = String.(branch_warnings(found))
    return d
end

function _add_pattern!(d, m::Model, br::PatternBranch, v0, from)
    names, name, pts = variable_names(m), "pattern_$from", br.points
    extreme(f) =
        _by_name(names, [[f(view(q.U, :, i)) for q in pts] for i in eachindex(names)])
    b = _Dict(
        "type" => "pattern",
        "from" => from,
        "wavenumber" => br.k,
        "param" => [q.param for q in pts],
        "max" => extreme(maximum),
        "min" => extreme(minimum),
        "growth" => [q.growth for q in pts],
        "stable" => pattern_is_stable(br),
    )
    near = _stable_pattern_near(br, v0)
    if !isnothing(near)
        x, U = _whole_wavelength(br, near)
        b["profile"] = _Dict(
            "param" => near.param, "x" => x, "values" => _by_name(names, eachcol(U))
        )
    end
    d["branches"][name] = b
    for f in br.folds
        q = pts[findfirst(q -> q.param == f, pts)]
        _add_numbered!(
            d["points"],
            "PF",
            [
                "type" => "fold_of_patterns",
                "branch" => name,
                "param" => f,
                "max" => _state(m, vec(maximum(q.U; dims=1))),
                "min" => _state(m, vec(minimum(q.U; dims=1))),
            ],
        )
    end
end

function _add_wave!(d, m::Model, p::Parameters, br::WaveBranch, v0, from)
    name, pts = "wave_$from", br.points
    rec = [
        (r, a) for r in recorded_variables(m) for
        a in findall(==(variable_index(m, r)), br.split.core)
    ]
    range_of(q) = [_wave_extrema(q, a) for (_, a) in rec]
    ranges = range_of.(pts)
    column(j) = _by_name(first.(rec), [[e[i][j] for e in ranges] for i in eachindex(rec)])
    at(q, j) = _Dict(String(r) => e[j] for ((r, _), e) in zip(rec, range_of(q)))
    b = _Dict(
        "type" => "wave",
        "from" => from,
        "wavenumber" => br.k,
        "param" => [q.param for q in pts],
        "speed" => [q.speed for q in pts],
        "max" => column(2),
        "min" => column(1),
        "growth" => [q.growth for q in pts],
        "local_growth" => [isfinite(q.lock) ? q.lock : NaN for q in pts],
        "stable" => collect(Bool, wave_is_stable(br)),
    )
    near = _wave_near(br, v0)
    if !isnothing(near)
        U = wave_profile(m, p, br, near)
        b["profile"] = _Dict(
            "param" => near.param,
            "x" => [(i - 1) * 2π / br.k / size(U, 1) for i in axes(U, 1)],
            "values" => _by_name(variable_names(m), eachcol(U)),
        )
    end
    d["branches"][name] = b
    for f in br.folds
        q = pts[findfirst(q -> q.param == f, pts)]
        _add_numbered!(
            d["points"],
            "WF",
            [
                "type" => "fold_of_waves",
                "branch" => name,
                "param" => f,
                "speed" => q.speed,
                "max" => at(q, 2),
                "min" => at(q, 1),
            ],
        )
    end
    for c in br.changes
        q = if c.kind == :unlock
            ("WU", "neighbours_unlock")
        else
            ("WS", "wave_stability_change")
        end
        _add_numbered!(
            d["points"],
            q[1],
            [
                "type" => q[2],
                "branch" => name,
                "param" => c.param,
                "speed" => c.speed,
                (isnan(c.ω) ? [] : ["omega" => c.ω])...,
            ],
        )
    end
end

results_dict(map::TwoParMap) = results_dict([map])

# One map, or one for a line and one for a sheet (`both`): each curve, point and grid of
# regions then says its dimension
function results_dict(maps::AbstractVector{TwoParMap})
    first_ = first(maps)
    d = _header("two-par", first_.model, first_.params, first_.names, first_.ranges)
    d["regions"] = _Dict[]
    d["warnings"] = reduce(vcat, [map.warnings for map in maps])
    for map in maps
        dim = "dimension" => map.dimension
        key(name) = length(maps) > 1 ? "$(name)_$(map.dimension)d" : name
        for c in map.curves
            d["curves"][key(c.name)] = _Dict(
                "type" => _point_type(c.type),
                dim,
                "param" => [q.p[1] for q in c.points],
                "param2" => [q.p[2] for q in c.points],
                "wavenumber" => [q.k for q in c.points],
                "omega" => [q.ω for q in c.points],
                "ends" => copy(c.ends),
            )
        end
        for q in map.points
            _add_numbered!(
                d["curve_points"],
                q.label,
                [
                    "type" => q.label,
                    "description" => q.name,
                    dim,
                    "param" => q.p[1],
                    "param2" => q.p[2],
                    "wavenumber" => q.k,
                    "omega" => q.ω,
                    "on" => key.(q.curves),
                ],
            )
        end
        rg = map.regions
        isnothing(rg) && continue
        # the region of each cell by name: a row for each value of the second parameter
        push!(
            d["regions"],
            _Dict(
                dim,
                "names" => String.(rg.names),
                "param" => collect(Float64, rg.xs),
                "param2" => collect(Float64, rg.ys),
                "region" =>
                    [[String(rg.names[k]) for k in row] for row in eachrow(rg.index)],
            ),
        )
    end
    return d
end

# --------------------------------------------------------------------------
# JSON

# JSON has no NaN or infinity: NaN becomes null, and an infinite number the string "Inf" or
# "-Inf"
_to_json(x::AbstractFloat) =
    if isnan(x)
        nothing
    elseif isinf(x)
        (x > 0 ? "Inf" : "-Inf")
    else
        x
    end
_to_json(x::AbstractDict) = _Dict(k => _to_json(v) for (k, v) in x)
function _to_json(x::AbstractVector{<:AbstractFloat})
    return all(isfinite, x) ? x : Any[_to_json(v) for v in x]
end
_to_json(x::AbstractVector) = Any[_to_json(v) for v in x]
_to_json(x) = x

_from_json(x::AbstractDict) = _Dict(String(k) => _from_json(v) for (k, v) in x)
_from_json(x::AbstractString) =
    if x == "Inf"
        Inf
    elseif x == "-Inf"
        -Inf
    else
        String(x)
    end
function _from_json(x::AbstractVector)
    v = Any[_from_json(y) for y in x]
    !isempty(v) &&
        all(y -> y isa Union{Nothing,Real} && !(y isa Bool), v) &&
        return Float64[something(y, NaN) for y in v]
    return identity.(v)
end
_from_json(x) = x

"""
    save_results(res, path = "results.json")

Write a bifurcation diagram, every branch and every bifurcation, to one JSON file. `res` is
as for [`results_dict`](@ref), which says what is in it, or such a dictionary. Returns the
path. `forca continue` does this by itself, in the folder of its results. JSON has no NaN
and no infinity: they are written as `null` and `"Inf"`, and [`load_results`](@ref) turns
them back.
"""
function save_results(d::AbstractDict, path=RESULTS_FILE)
    # a line for each entry, and for each branch, point and curve: small enough, and still
    # readable
    line(v) =
        if v isa AbstractDict && !isempty(v) && all(x -> x isa AbstractDict, values(v))
            "{\n    " *
            join((JSON.json(k) * ": " * JSON.json(x) for (k, x) in v), ",\n    ") *
            "\n  }"
        else
            JSON.json(v)
        end
    open(path, "w") do io
        return print(
            io,
            "{\n  ",
            join((JSON.json(k) * ": " * line(v) for (k, v) in _to_json(d)), ",\n  "),
            "\n}\n",
        )
    end
    return path
end
save_results(res, path=RESULTS_FILE) = save_results(results_dict(res), path)

"""
    load_results(path)

Read a bifurcation diagram saved by [`save_results`](@ref) or by `forca continue`: `path` is
the JSON file, or the folder of the results. Returns the dictionary described at
[`results_dict`](@ref).
"""
function load_results(path::AbstractString)
    file = isdir(path) ? joinpath(path, RESULTS_FILE) : path
    isfile(file) || error(
        "No $file. Every `forca continue` writes one; run it again if these results are from an older version",
    )
    return _from_json(JSON.parse(read(file, String)))
end

# At the end of a command: the file, and where everything is
function _save_results_file(res, dir)
    save_results(res, joinpath(dir, RESULTS_FILE))
    return println(
        "Saved results in ",
        dir,
        "\n($RESULTS_FILE there has every branch and bifurcation in one file)",
    )
end
