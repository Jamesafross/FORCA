# output.jl
# What forca continue two-par prints and saves, and the command itself.

const END_WORDS = Dict(
    "edge" => "the edge of the box",
    "closed" => "a closed loop",
    "fold" => "a fold of the uniform state",
    "BT" => "a Bogdanov–Takens point",
    "Lifshitz" => "a Lifshitz point (k → 0)",
    "becomes Turing" => "waves turning static (ω → 0)",
    "becomes Hopf" => "waves turning uniform (k → 0)",
    "meets Turing" => "the Turing curve (degenerate Turing point)",
    "lost" => "a point where it could not be followed",
    "max_points" => "the most points allowed",
)

function describe_two_par(io::IO, map::TwoParMap)
    a, b = map.names
    where_ = if map.dimension == 1
        " on a line (1D)"
    elseif map.dimension == 2
        " on a sheet (2D)"
    else
        ""
    end
    @printf(
        io,
        "Onset curves of the uniform state in %s ∈ [%.6g, %.6g] and %s ∈ [%.6g, %.6g]%s; the set is at (%.6g, %.6g).\n",
        a,
        map.ranges[1]...,
        b,
        map.ranges[2]...,
        where_,
        map.set...
    )
    isempty(map.curves) && println(io, "  No onset in this box.")
    for c in map.curves
        x = extrema(q.p[1] for q in c.points)
        y = extrema(q.p[2] for q in c.points)
        @printf(
            io,
            "  %-4s %-28s %4d points, %s %.5g to %.5g, %s %.5g to %.5g; ends: %s\n",
            c.name,
            get(TYPE_NAMES, c.type, "fold of static patterns"),
            length(c.points),
            a,
            x...,
            b,
            y...,
            join(unique(END_WORDS[e] for e in c.ends), " and ")
        )
    end
    rg = map.regions
    if !isnothing(rg)
        println(io, "Regions (share of the box):")
        for (k, name) in enumerate(rg.names)
            @printf(
                io,
                "  %-45s %5.1f %%\n",
                name,
                100 * count(==(k), rg.index) / length(rg.index)
            )
        end
        "Bistability" in rg.names &&
            map.dimension == 2 &&
            println(
                io,
                "  (on a sheet, straight stripes can break up into spots or holes a little before their fold, so bistability can end a little sooner)",
            )
    end
    isempty(map.points) || println(io, "Codimension-two points:")
    for q in sort(map.points; by=q -> q.p)
        @printf(
            io, "  %-5s %s = %.8g, %s = %.8g  %s", q.label, a, q.p[1], b, q.p[2], q.name
        )
        q.k > 0 && @printf(io, ", k = %.4g", q.k)
        q.ω > 0 && @printf(io, ", ω = %.4g", q.ω)
        println(io, "  (on ", join(q.curves, ", "), ")")
    end
    return _print_warnings(io, map.warnings)
end

function save_two_par(maps, dir)
    a, b = maps[1].names
    write_csv(
        joinpath(dir, "curves.csv"),
        ["dimension", "curve", "type", a, b, "k", "omega"],
        (
            (map.dimension, c.name, c.type, sig.(q.p, 12)..., sig(q.k, 8), sig(q.ω, 8)) for
            map in maps for c in map.curves for q in c.points
        ),
    )
    write_csv(
        joinpath(dir, "points.csv"),
        ["dimension", "label", "name", a, b, "k", "omega", "curves"],
        (
            (
                map.dimension,
                q.label,
                quoted(q.name),
                sig.(q.p, 12)...,
                sig(q.k, 8),
                sig(q.ω, 8),
                join(q.curves, " "),
            ) for map in maps for q in map.points
        ),
    )
    named = filter(map -> !isnothing(map.regions), maps)
    if !isempty(named)
        write_csv(
            joinpath(dir, "regions.csv"),
            ["dimension", a, b, "region"],
            (
                (map.dimension, sig(x, 8), sig(y, 8), r.names[r.index[i, j]]) for
                map in named for r in (map.regions,) for (i, y) in enumerate(r.ys) for
                (j, x) in enumerate(r.xs)
            ),
        )
        write_csv(
            joinpath(dir, "region_labels.csv"),
            ["dimension", a, b, "region", "style"],
            (
                (map.dimension, sig(x, 8), sig(y, 8), name, style) for map in named for
                (x, y, name, style) in map.regions.labels
            ),
        )
    end
    return write_csv(joinpath(dir, "set.csv"), [a, b], [sig.(maps[1].set, 12)])
end

# Range of the two parameters: continuation.range / range2, else as `forca onset`
function _two_par_range(cfg::AbstractDict, key, name, v0)
    e = _section(cfg, "continuation")
    r = get(e, key, nothing)
    if isnothing(r) && key == "range" && get(e, "param1", "") == name
        r = get(e, "range1", nothing)
    end
    if isnothing(r) && key == "range2" && get(e, "param2", "") != name
        r = nothing
    end
    isnothing(r) && return _onset_range(cfg, name, v0; section="")
    length(r) == 2 || error("continuation.$key must be two numbers: lo,hi")
    lo, hi = Float64.(minmax(r...))
    lo <= v0 <= hi ||
        error("The set has $name = $v0, outside continuation.$key = [$lo, $hi]")
    return (lo, hi)
end

"""
    run_two_par(cfg)

`forca continue two-par`: the onset curves of the set's uniform state in two
parameters (`continuation.vary = "a,b"`, default `param1` and `param2`), over
`range` and `range2`, with their codimension-two points. `both = true` follows
them on a line and on a sheet. Saves results.json ([`save_results`](@ref)), curves.csv,
points.csv, summary.txt and diagram.png / .pdf in results/<name>/continue-two-par/.
"""
function run_two_par(cfg::AbstractDict)
    e = _section(cfg, "continuation")
    haskey(e, "line") && error("--line goes with forca continue all, pattern or cycle")
    vary = _names(get(e, "vary", ""))
    if length(vary) == 1
        vary = [vary[1], String(get(e, "param2", ""))]
    end
    if isempty(vary)
        vary = [String(get(e, "param1", "")), String(get(e, "param2", ""))]
    end
    length(vary) == 2 && all(!isempty, vary) && vary[1] != vary[2] || error(
        "Which two parameters? Give --vary a,b (or param1 and param2 in [continuation])"
    )
    both = Bool(get(e, "both", false))
    step = Float64(get(e, "curve_step", 0.02))
    max_points = Int(get(e, "max_points", 500))
    patterns = Bool(get(e, "patterns", true))
    maps = map(both ? [1, 2] : [0]) do d
        if d > 0
            isempty(cfg["_model"].inputs) &&
                error("continuation.both needs a neural field model")
            if !haskey(cfg, "field")
                cfg["field"] = Dict{String,Any}()
            end
            cfg["field"]["dimension"] = d
            set_field_dimension!(cfg["_model"], d)
            println(d == 1 ? "\nOn a line (1D):" : "\nOn a sheet (2D):")
        end
        m, p, L, u = load_set(cfg, "continuation")
        for nm in vary
            is_parameter(m, nm) ||
                error("continuation.vary: '$nm' is not a parameter of model \"$(m.name)\"")
        end
        ranges = [
            _two_par_range(cfg, key, nm, Float64(getproperty(p, Symbol(nm)))) for
            (key, nm) in zip(("range", "range2"), vary)
        ]
        # a PDE domain, or a field of given length, has only the wavenumbers that fit in it
        continuous_k =
            isnothing(m.space) &&
            Float64(get(_section(cfg, "field"), "domain_length", 0.0)) <= 0
        dim = d > 0 ? d : (isempty(m.inputs) ? 0 : field_dimension(m))
        println("Finding where to start: onsets along lines of the box")
        flush(stdout)
        mp = two_parameter_curves(
            L,
            p,
            u,
            vary,
            ranges...;
            step,
            max_points,
            continuous_k,
            dimension=dim,
            patterns,
        )
        println()
        describe_two_par(stdout, mp)
        return mp
    end
    dir = results_dir(cfg, "continue-two-par")
    open(
        io -> foreach(mp -> (describe_two_par(io, mp); println(io)), maps),
        joinpath(dir, "summary.txt"),
        "w",
    )
    save_two_par(maps, dir)
    foreach(
        ext -> save_plot(:two_par, (; maps), joinpath(dir, "diagram.$ext")), ("png", "pdf")
    )
    _save_results_file(maps, dir)
    return maps
end
