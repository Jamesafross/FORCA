# results.jl
# A bifurcation diagram as plain data: a dictionary with every branch and every bifurcation,
# in the same layout for each kind of `forca continue`, and as one JSON file (results.json),
# so that it can be plotted or analysed elsewhere. The CSV files and figures of each command
# are written by the command itself.

const RESULTS_FILE = "results.json"
# goes up when the layout changes in a way that breaks programs that read it
const RESULTS_FORMAT = 1

const _Dict = OrderedDict{String,Any}

# name => values for each of `names`, with one column of `table` each
function _by_name(names, columns)
    return _Dict(String(n) => collect(Float64, c) for (n, c) in zip(names, columns))
end
_state(m::Model, u) = _Dict(String(n) => Float64(x) for (n, x) in zip(variable_names(m), u))
function _states(m::Model, us)
    return _by_name(variable_names(m), [[u[i] for u in us] for i in 1:n_variables(m)])
end

function _header(kind, m::Model, p, parameters, ranges)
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
    foreach(key -> d[key] = _Dict[], ("branches", "points", "curves", "curve_points"))
    return d
end

# Names such as LPC1, LPC2, for points that have none, in the order they are added
function _add_numbered!(points, letters, fields)
    n =
        count(
            q ->
                startswith(q["name"], letters) &&
                all(isdigit, chopprefix(q["name"], letters)),
            points,
        ) + 1
    return push!(points, _Dict("name" => "$letters$n", fields...))
end

const CYCLE_POINTS = Dict(
    :fold => ("LPC", "fold_of_cycles"),
    :pd => ("PD", "period_doubling"),
    :ns => ("NS", "neimark_sacker"),
    :bp => ("BPC", "branch_point_of_cycles"),
    :snic => ("SNIC", "snic"),
    :homoclinic => ("HOM", "homoclinic"),
)

function _add_cycle!(d, m::Model, c::CycleBranch, from)
    rec, name = recorded_variables(m), "cycle_$from"
    push!(
        d["branches"],
        _Dict(
            "name" => name,
            "type" => "cycle",
            "from" => from,
            "param" => copy(c.values),
            "max" => _by_name(rec, eachcol(c.high)),
            "min" => _by_name(rec, eachcol(c.low)),
            "period" => copy(c.period),
            # cycles found by simulation (delay equations) have no multiplier
            "largest_multiplier" =>
                has_delays(m) ? fill(NaN, length(c.values)) : copy(c.multiplier),
            "stable" => collect(Bool, is_stable(c)),
        ),
    )
    for e in c.events
        letters, type = CYCLE_POINTS[e.type]
        _add_numbered!(
            d["points"],
            letters,
            [
                "type" => type,
                "branch" => name,
                "param" => e.value,
                "max" => _Dict(String(r) => x for (r, x) in zip(rec, e.high)),
                "min" => _Dict(String(r) => x for (r, x) in zip(rec, e.low)),
            ],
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
- `"branches"`: one dictionary per branch, with `"name"`, `"type"` (`"steady"`, `"cycle"`,
  `"pattern"` or `"wave"`), and, point by point along it, `"param"`
  and `"stable"`. A steady branch has the state of every variable in `"values"`; the others have `"max"` and `"min"`, and `"from"`, the point they start at.
  Cycles also have their `"period"`, patterns and waves their `"wavenumber"` and a `"profile"`;
- `"points"`: every bifurcation, with `"name"` (such as `"H1"`), `"type"`, `"branch"`,
  `"param"` and its `"state"`, or `"max"` and `"min"`;
- `"curves"`: two-parameter curves, with `"name"`, `"type"`, `"param"` and `"param2"`;
- `"curve_points"`: the codimension-two points, with `"type"`, `"param"` and `"param2"`.

```julia
d = results_dict(res)
hopf = [q["param"] for q in d["points"] if q["type"] == "hopf"]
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
        push!(
            d["branches"],
            _Dict(
                "name" => "steady_$b",
                "type" => "steady",
                "param" => collect(Float64, br.param),
                "values" => values,
                "stable" => collect(Bool, br.stable),
            ),
        )
    end
    for ((b, i), name) in sort(
        collect(names); by=q -> (res.equilibria[q[1][1]].specialpoint[q[1][2]].param, q[2])
    )
        br = res.equilibria[b]
        sp = br.specialpoint[i]
        q = _Dict(
            "name" => name,
            "type" => _point_type(sp.type),
            "branch" => "steady_$b",
            "param" => Float64(sp.param),
            "state" => _state(m, sp.x),
        )
        if sp.type == :hopf
            q["omega"] = abs(imag(_hopf_eig(m, br, sp)))
        end
        push!(d["points"], q)
    end
    for o in res.orbits
        from = only(
            name for ((b, i), name) in names if res.equilibria[b].specialpoint[i] === o.from
        )
        _add_cycle!(d, m, o.branch, from)
    end
    two || return d
    for (type, letter, curves) in (("fold", "F", res.folds), ("hopf", "H", res.hopfs)),
        (c, cv) in enumerate(curves)

        push!(
            d["curves"],
            _Dict(
                "name" => "$(letter)_$c",
                "type" => type,
                "param" => collect(Float64, getproperty(cv, s1)),
                "param2" => collect(Float64, cv.param),
            ),
        )
    end
    for (c, sw) in enumerate(res.switched)
        push!(
            d["curves"],
            _Dict(
                "name" => "from_$(uppercase(String(sw.from)))_$c",
                "type" => "switched",
                "param" => collect(Float64, getproperty(sw.curve, s1)),
                "param2" => collect(Float64, sw.curve.param),
            ),
        )
    end
    for q in res.codim2_points
        push!(
            d["curve_points"],
            _Dict(
                "type" => point_label(string(q.type)),
                "param" => Float64(q.p1),
                "param2" => Float64(q.p2),
                "on" => [String(q.on)],
            ),
        )
    end
    return d
end

function _space_dict(res)
    m, G, r = res.model, res.G, String(res.model.record[1])
    d = _header("space", m, res.params, (res.param1,), (res.range1,))
    column(br, part) = _Dict(r => collect(Float64, getproperty(br, Symbol(r, part))))
    start(pt) = (
        i=findfirst(
            q -> q["type"] == "branch_point" && q["param"] == pt.from.param, d["points"]
        );
        isnothing(i) ? "" : d["points"][i]["name"]
    )
    function add!(name, type, br, more...)
        push!(
            d["branches"],
            _Dict(
                "name" => name,
                "type" => type,
                more...,
                "param" => collect(Float64, br.param),
                "mean" => column(br, "_mean"),
                "max" => column(br, "_max"),
                "min" => column(br, "_min"),
                "stable" => collect(Bool, br.stable),
            ),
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
        push!(
            d["branches"],
            _Dict(
                "name" => "steady_$b",
                "type" => "steady",
                "param" => copy(br.values),
                "values" => _states(m, br.states),
                "growth" => copy(br.growths),
                "stable" => collect(Bool, br.growths .< 0),
            ),
        )
    end
    for f in found.followed
        o = f.point.onset
        q = _Dict(
            "name" => f.point.name,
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
        push!(d["points"], q)
    end
    for f in found.followed
        isnothing(f.pattern) || _add_pattern!(d, m, f.pattern, found.set, f.point.name)
        isnothing(f.cycle) || _add_cycle!(d, m, f.cycle, f.point.name)
    end
    foreach(w -> _add_wave!(d, m, found.params, w.second, found.set, w.first), found.waves)
    isnothing(l) || foreach(q -> q["param2"] = second_value(l, q["param"]), d["points"])
    isnothing(l) ||
        foreach(b -> b["param2"] = second_value.(Ref(l), b["param"]), d["branches"])
    d["warnings"] = String.(branch_warnings(found))
    return d
end

function _add_pattern!(d, m::Model, br::PatternBranch, v0, from)
    names, name, pts = variable_names(m), "pattern_$from", br.points
    extreme(f) =
        _by_name(names, [[f(view(q.U, :, i)) for q in pts] for i in eachindex(names)])
    b = _Dict(
        "name" => name,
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
    push!(d["branches"], b)
    for f in br.folds
        q = pts[findfirst(q -> q.param == f, pts)]
        _add_numbered!(
            d["points"],
            "PF",
            [
                "type" => "fold_of_patterns",
                "branch" => name,
                "param" => f,
                "max" => _state(m, maximum(q.U; dims=1)),
                "min" => _state(m, minimum(q.U; dims=1)),
            ],
        )
    end
end

function _add_wave!(d, m::Model, p, br::WaveBranch, v0, from)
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
        "name" => name,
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
    push!(d["branches"], b)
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
        for c in map.curves
            push!(
                d["curves"],
                _Dict(
                    "name" => c.name,
                    "type" => _point_type(c.type),
                    dim,
                    "param" => [q.p[1] for q in c.points],
                    "param2" => [q.p[2] for q in c.points],
                    "wavenumber" => [q.k for q in c.points],
                    "omega" => [q.ω for q in c.points],
                    "ends" => copy(c.ends),
                ),
            )
        end
        for q in map.points
            push!(
                d["curve_points"],
                _Dict(
                    "type" => q.label,
                    "description" => q.name,
                    dim,
                    "param" => q.p[1],
                    "param2" => q.p[2],
                    "wavenumber" => q.k,
                    "omega" => q.ω,
                    "on" => copy(q.curves),
                ),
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
        if v isa AbstractVector && !isempty(v) && all(x -> x isa AbstractDict, v)
            "[\n    " * join(JSON.json.(v), ",\n    ") * "\n  ]"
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
function load_results(path)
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
