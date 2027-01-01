# diagram.jl
# The whole diagram: every curve that starts inside the box, and the points on them.

# With wavenumbers that vary continuously, a coarser grid of them finds the same onsets
# (each is solved for exactly, between grid points too) in a fraction of the time, which
# matters on a sheet
function _fewer_wavenumbers(P::_Plane)
    L, field = P.L, P.L.field
    P.continuous_k && !isnothing(field) && length(field.ks) > 100 || return P
    ks = field.ks
    fewer = FieldSettings(unique(vcat(ks[1:cld(length(ks), 75):end], ks[end])))
    return _Plane(
        Level(L.name, L.model, L.settings, fewer), P.p, P.names, P.lo, P.width, true
    )
end

# Starting points: onsets along lines of the box, with the state followed to each line
function _seeds(box::_Plane, X0, u0::AbstractVector; n_steps=100)
    out = Tuple{Symbol,Vector{Float64},Vector{Float64},Probe}[]
    P = _fewer_wavenumbers(box)
    # (the other lines only look for curves that the first misses, in coarser steps)
    function along(i, X, u; n_steps=n_steps ÷ 2)
        q = _params(P, X)
        rng = (P.lo[i], P.lo[i] + P.width[i])
        for o in
            find_onsets(P.L, q, P.names[i], u, rng; n_steps, continuous_k=P.continuous_k)
            Y = copy(X)
            Y[i] = (o.param - P.lo[i]) / P.width[i]
            push!(out, (o.type, Y, o.state, Probe(0.0, o.type, o.ω, o.k)))
        end
    end
    along(1, X0, u0; n_steps)
    along(2, X0, u0)
    # more lines along the first parameter, at other values of the second: the state carried
    # there in small steps
    for y in (0.1, 0.5, 0.9)
        X, u = copy(X0), u0
        steps = max(1, ceil(Int, abs(y - X0[2]) / 0.01))
        for s in 1:steps
            X[2] = X0[2] + (y - X0[2]) * s / steps
            w = _follow_state(P.L, _params(P, X), u)
            if isnothing(w)
                u = nothing
                break
            end
            u = w
        end
        isnothing(u) || along(1, X, u)
    end
    return out
end

_near_curve(Xs, X; tol=0.02) = any(Y -> norm(Y .- X) < tol, Xs)

"""
    two_parameter_curves(level, p, u, names, range1, range2; step = 0.02, max_points = 500, continuous_k = true, dimension = 0)

Follow every onset of the uniform steady state `u` of set `p` as a curve in the
plane of parameters `names` over `range1` × `range2`. `step` is the largest step
along a curve, as a fraction of the box; `max_points` the most points per curve
and direction. Returns a [`TwoParMap`](@ref).
"""
function two_parameter_curves(
    L::Level,
    p::Parameters,
    u::AbstractVector,
    names,
    range1,
    range2;
    step=0.02,
    max_points=500,
    continuous_k=true,
    dimension=0,
    patterns=true,
)
    lo = (range1[1], range2[1])
    width = (range1[2] - range1[1], range2[2] - range2[1])
    P = _Plane(L, p, (String(names[1]), String(names[2])), lo, width, continuous_k)
    set = (
        Float64(getproperty(p, Symbol(names[1]))), Float64(getproperty(p, Symbol(names[2])))
    )
    X0 = _scale(P, set)
    curves, points = _follow_onsets(P, X0, u; step, max_points)
    pattern_side, unresolved, warnings = Dict{String,Vector{Float64}}(), String[], String[]
    # (static patterns are followed for neural fields; a PDE model's patterns by forca
    # continue)
    if patterns && !isempty(L.model.inputs)
        pattern_side, unresolved, warnings = _add_pattern_folds!(
            curves, points, P, set; step, max_points
        )
    end
    println("Naming the regions between the curves")
    flush(stdout)
    regions = _regions(P, X0, u, curves, pattern_side, unresolved)
    return TwoParMap(
        P.names,
        (Tuple(range1), Tuple(range2)),
        set,
        dimension,
        curves,
        points,
        regions,
        warnings,
        P.L.model,
        p,
    )
end

# Every onset curve of the uniform state, each from the first seed on it, and the
# codimension-two points on them: `(curves, points)`
function _follow_onsets(P::_Plane, X0, u::AbstractVector; step, max_points)
    curves, points = OnsetCurve[], Codim2Point[]
    traced = Dict{Symbol,Vector{Vector{Float64}}}()
    counts = Dict{Symbol,Int}()
    for (type, X, state, near) in _seeds(P, X0, u)
        type in (:turing, :hopf, :turing_hopf, :real, :fold) || continue
        _near_curve(get(traced, type, Vector{Float64}[]), X) && continue
        counts[type] = get(counts, type, 0) + 1
        name = TWO_PAR_LETTERS[type] * string(counts[type])
        start = _unscale(P, X)
        println(
            "Following $name ($(TYPE_NAMES[type])) from $(P.names[1]) = $(@sprintf("%.6g", start[1])), $(P.names[2]) = $(@sprintf("%.6g", start[2]))",
        )
        flush(stdout)
        follow = type == :fold ? _whole_fold_curve : _whole_onset_curve
        Xs, peaks, curve_points, ends = follow(P, type, X, state; step, max_points, near)
        isempty(curve_points) && continue
        append!(get!(traced, type, Vector{Float64}[]), Xs)
        curve = OnsetCurve(type, name, curve_points, ends)
        push!(curves, curve)
        _add_crossings!(points, P, curve, Xs, peaks)
        type == :fold && _add_cusps!(points, curve, Xs)
        for (ending, pt) in zip(ends, (first(curve_points), last(curve_points)))
            haskey(END_POINTS, ending) || continue
            label, long = END_POINTS[ending]
            _add_point!(points, Codim2Point(label, long, pt.p, pt.k, pt.ω, [name]))
        end
    end
    return curves, points
end

# A curve followed both ways from X, as one: `(Xs, peaks, points, ends)`, with Xs in the
# scaled plane and the peaks of _peak_at at each. `near`: the Probe of the mode at X.
function _whole_onset_curve(P::_Plane, type, X, u::AbstractVector; step, max_points, near)
    fwd, peaks_fwd, end_fwd = _follow_onset(P, type, X, u, 1; step, max_points, near)
    bwd, peaks_bwd, end_bwd = if end_fwd == "closed"
        (Vector{Float64}[], Any[], "closed")
    else
        _follow_onset(P, type, X, u, -1; step, max_points, near)
    end
    # both start at X: it is taken once
    Xs = isempty(bwd) ? fwd : vcat(reverse(bwd), fwd[2:end])
    peaks = isempty(bwd) ? peaks_fwd : vcat(reverse(peaks_bwd), peaks_fwd[2:end])
    points = [_point(X, P, r) for (X, r) in zip(Xs, peaks)]
    return Xs, peaks, points, [end_bwd, end_fwd]
end

# The same for a fold of the uniform state (which needs no `near`)
function _whole_fold_curve(P::_Plane, _type, X, u::AbstractVector; step, max_points, near)
    fwd, states_fwd, end_fwd = _follow_fold(P, X, u, 1; step, max_points)
    bwd, states_bwd, end_bwd = if end_fwd == "closed"
        (Vector{Float64}[], Vector{Float64}[], "closed")
    else
        _follow_fold(P, X, u, -1; step, max_points)
    end
    Xs = vcat(reverse(bwd), fwd[2:end])
    states = vcat(reverse(states_bwd), states_fwd[2:end])
    if isempty(Xs)
        Xs, states = fwd, states_fwd
    end
    points = [CurvePoint(_unscale(P, X), 0.0, 0.0, w) for (X, w) in zip(Xs, states)]
    peaks = map(zip(Xs, states)) do (X, w)
        return (
            status=:ok,
            g=0.0,
            probe=Probe(0.0, :fold, 0.0, 0.0),
            u=w,
            peaks=mode_peaks(P.L, w, _params(P, X); P.continuous_k),
        )
    end
    return Xs, peaks, points, [end_bwd, end_fwd]
end

# Codimension-two points where the onset of another kind of mode crosses the curve: that
# mode grows at one of two neighbouring points and not at the other
function _add_crossings!(points, P::_Plane, curve::OnsetCurve, Xs, peaks)
    type = curve.type
    own = type == :fold ? :real : type
    for i in 1:(length(Xs) - 1)
        here, next = peaks[i], peaks[i + 1]
        (isnothing(here.peaks) || isnothing(next.peaks)) && continue
        others_here, others_next = _others(here.peaks, own), _others(next.peaks, own)
        for other in union(keys(others_here), keys(others_next))
            other == type && continue
            type == :fold && other == :real && continue
            grows_here = get(others_here, other, -Inf) > 0
            grows_next = get(others_next, other, -Inf) > 0
            grows_here == grows_next && continue
            X, k, ω = _crossing(P, type, other, Xs[i], here, Xs[i + 1], next)
            a, b = sort(
                [TWO_PAR_LETTERS[type], TWO_PAR_LETTERS[other]];
                by=l -> findfirst(==(l), LETTER_ORDER),
            )
            pair = Set([type, other])
            label = pair == Set([:fold, :hopf]) ? "ZH" : "$a/$b"
            name = get(CROSSING_NAMES, pair, "$a meets $b")
            _add_point!(
                points, Codim2Point(label, name, _unscale(P, X), k, ω, [curve.name])
            )
        end
    end
    return points
end

# Cusps: where a fold curve turns back in the plane (two folds meet)
function _add_cusps!(points, curve::OnsetCurve, Xs)
    for i in 2:(length(Xs) - 1)
        before, after = Xs[i] .- Xs[i - 1], Xs[i + 1] .- Xs[i]
        lengths = norm(before) * norm(after)
        lengths > 0 && dot(before, after) < -0.5 * lengths || continue
        cusp = Codim2Point(
            "CP", "cusp (two folds meet)", curve.points[i].p, 0.0, 0.0, [curve.name]
        )
        _add_point!(points, cusp)
    end
    return points
end

# The far edge of bistability: the folds of the static patterns from each Turing curve,
# added to `curves`, and the points where they meet it, to `points`. Returns the side of each
# fold that has the pattern, the Turing curves whose pattern could not be followed, and
# warnings
function _add_pattern_folds!(curves, points, P::_Plane, set; step, max_points)
    pattern_side = Dict{String,Vector{Float64}}()
    unresolved, warnings = String[], String[]
    n_folds = 0
    for turing in filter(c -> c.type == :turing, curves)
        found, wavenumber, problem = try
            _pattern_fold_curves(P, turing, set[2]; step, max_points)
        catch err
            err isa ErrorException || rethrow()
            (Any[], _ -> NaN, NOT_STARTED * err.msg)
        end
        if !isempty(problem)
            push!(unresolved, turing.name)
            push!(warnings, "$(turing.name): $problem")
        end
        for (Xs, Us, ends, side) in found
            n_folds += 1
            name = "PF$n_folds"
            fold_points = map(zip(Xs, Us)) do (X, U)
                values = _unscale(P, X)
                return CurvePoint(values, wavenumber(values[2]), 0.0, U[1, :])
            end
            push!(curves, OnsetCurve(:pattern_fold, name, fold_points, ends))
            pattern_side[name] = side
            for (ending, pt) in zip(ends, (first(fold_points), last(fold_points)))
                if ending in ("lost", "max_points")
                    push!(warnings, _short_fold_warning(P, name, ending, pt))
                elseif ending == "meets Turing"
                    degenerate = Codim2Point(
                        "DT",
                        "degenerate Turing: the onset turns from sub- to supercritical",
                        pt.p,
                        pt.k,
                        0.0,
                        [name, turing.name],
                    )
                    _add_point!(points, degenerate)
                end
            end
        end
    end
    return pattern_side, unresolved, warnings
end

function _short_fold_warning(P::_Plane, name, ending, pt)
    advice = ending == "lost" ? "Try a smaller --curve-step." : "Raise --max-points."
    return @sprintf(
        "%s: the saddle-node of the pattern was followed only to %s = %.6g, %s = %.6g, so the edge of Bistability may be wrong beyond it. ",
        name,
        P.names[1],
        pt.p[1],
        P.names[2],
        pt.p[2]
    ) * advice
end

# Add a codimension-two point, or the curve to one already there (the same crossing seen
# from the other curve)
function _add_point!(points, q::Codim2Point)
    for (i, o) in enumerate(points)
        if o.label == q.label && all(abs.(o.p .- q.p) .<= 1e-3 .* (1 .+ abs.(o.p)))
            points[i] = Codim2Point(
                o.label, o.name, o.p, o.k, o.ω, unique(vcat(o.curves, q.curves))
            )
            return points
        end
    end
    return push!(points, q)
end
