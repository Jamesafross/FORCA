# two_par.jl
# Onset curves in the plane of two parameters, their regions and labels.

# Pastel fills of the regions of a two-parameter diagram; a name not listed takes the next
# spare colour
const REGION_COLORS = Dict(
    "Uniform state" => "#eceef2",
    "Steady state stable" => "#eceef2",
    "Bistability" => "#b3dcc0",
    "Perhaps bistable" => "#dfeee2",
    "Turing" => "#f8d982",
    "Bulk oscillation" => "#b9d3f0",
    "Oscillation (Hopf)" => "#b9d3f0",
    "Turing + bulk oscillation" => "#e9a594",
    "Waves" => "#d2bfe8",
    "Steady state unstable" => "#f6cfae",
    "uniform state gone" => "#ffffff",
    "steady state gone" => "#ffffff",
)
const SPARE_REGION_COLORS = (
    "#a8dcd6", "#e6b8d6", "#d6dca2", "#c9c9c9", "#f3c49b", "#bfb3d9", "#9fc7e0", "#e3d6a6"
)
# a name without a colour of its own takes the spare colour that goes with its numeral (VIII
# the first)
function _region_fill(name, numeral)
    haskey(REGION_COLORS, name) && return REGION_COLORS[name]
    i = something(findfirst(==(numeral[name]), Forca._MORE_NUMERALS), 1)
    return SPARE_REGION_COLORS[mod1(i, length(SPARE_REGION_COLORS))]
end

# Onset curves in two parameters (forca continue two-par), one panel for each number of
# dimensions
const CURVE_STYLES = Dict(
    :turing => :solid,
    :hopf => :dash,
    :turing_hopf => :dashdot,
    :fold => :solid,
    :real => :dot,
    :pattern_fold => :dot,
)
const CURVE_LABELS = Dict(
    :turing => "Turing",
    :hopf => "Hopf",
    :turing_hopf => "Turing–Hopf",
    :fold => "saddle-node",
    :real => "branch point",
    :pattern_fold => "saddle-node of patterns",
)
const GREEK = (
    "alpha",
    "beta",
    "gamma",
    "delta",
    "epsilon",
    "zeta",
    "eta",
    "theta",
    "iota",
    "kappa",
    "lambda",
    "mu",
    "nu",
    "xi",
    "pi",
    "rho",
    "sigma",
    "tau",
    "phi",
    "chi",
    "psi",
    "omega",
    "Gamma",
    "Delta",
    "Theta",
    "Lambda",
    "Xi",
    "Pi",
    "Sigma",
    "Phi",
    "Psi",
    "Omega",
)
# A parameter name as a formula: etaE => η_E, sigmaIE => σ_IE, Du => D_u, a => a
function _tex_name(name)
    g = findfirst(l -> startswith(name, l), sort(collect(GREEK); by=length, rev=true))
    head, rest = if isnothing(g)
        (name[1:1], name[2:end])
    else
        (
            "\\" * sort(collect(GREEK); by=length, rev=true)[g],
            name[(length(sort(collect(GREEK); by=length, rev=true)[g]) + 1):end],
        )
    end
    return isempty(rest) ? "\$" * head * "\$" : "\$" * head * "_{" * rest * "}\$"
end
# Where to put a short label in a two-parameter panel: the candidate farthest from the
# curves, the region numerals, the set and the labels already placed (in box-scaled
# coordinates, the text taken as a box of its own size)
struct _LabelPlacer
    lo::Tuple{Float64,Float64}
    span::Tuple{Float64,Float64}
    obstacles::Vector{Tuple{Float64,Float64}}
    boxes::Vector{NTuple{4,Float64}}      # centre and half size of numerals and labels
end
function _LabelPlacer(map, rg)
    lo = (map.ranges[1][1], map.ranges[2][1])
    span = (map.ranges[1][2] - lo[1], map.ranges[2][2] - lo[2])
    sc(x, y) = ((x - lo[1]) / span[1], (y - lo[2]) / span[2])
    obstacles = Tuple{Float64,Float64}[]
    # curves densely enough that no gap hides a line
    for c in map.curves, k in 1:(length(c.points) - 1)
        a, b = sc(c.points[k].p...), sc(c.points[k + 1].p...)
        m = max(1, ceil(Int, hypot((b .- a)...) / 0.005))
        append!(obstacles, [a .+ (b .- a) .* (j / m) for j in 0:(m - 1)])
    end
    # the set: keep labels off it, so nobody reads them as its name
    boxes = [(sc(map.set...)..., 0.03, 0.03)]
    append!(boxes, [(sc(q.p...)..., 0.012, 0.012) for q in map.points])
    if !isnothing(rg)
        for (x, y, name, style) in rg.labels
            u, v = sc(x, y)
            if style == :arrow
                right = u < 0.5
                push!(boxes, (u + (right ? 0.11 : -0.11), v, 0.04, 0.025))
                append!(obstacles, [(u + (right ? 1 : -1) * t, v) for t in 0:0.01:0.08])
            else
                push!(boxes, (u, v, 0.04, 0.025))
            end
        end
    end
    return _LabelPlacer(lo, span, obstacles, boxes)
end
# The same for a one-parameter diagram: `lines` as lists of points (x, y), and the marked
# `points`
function _line_label_placer(xr, yr, lines, points)
    lo, span = Float64.((xr[1], yr[1])), Float64.((xr[2] - xr[1], yr[2] - yr[1]))
    sc((x, y)) = ((x - lo[1]) / span[1], (y - lo[2]) / span[2])
    obstacles = Tuple{Float64,Float64}[]
    for l in lines, k in 1:(length(l) - 1)
        a, b = sc(l[k]), sc(l[k + 1])
        m = max(1, ceil(Int, hypot((b .- a)...) / 0.005))
        append!(obstacles, [a .+ (b .- a) .* (j / m) for j in 0:(m - 1)])
    end
    return _LabelPlacer(lo, span, obstacles, [(sc(q)..., 0.008, 0.012) for q in points])
end
_half_size(label) = (0.0095 * length(label) + 0.006, 0.02)
# Candidates are (x, y, distance, direction): direction an angle in degrees around a point,
# or with `along` a curve, ±1 for the side of the curve at that point
function _place!(
    P::_LabelPlacer, label, cands; along=nothing, room=0.02, near=0.06, overlap=0.0
)
    hw, hh = _half_size(label)
    best, best_score, best_far = (0.0, 0.0), -Inf, false
    for (x, y, r, dir) in cands
        u, v = (x - P.lo[1]) / P.span[1], (y - P.lo[2]) / P.span[2]
        if isnothing(along)
            du, dv = cosd(dir), sind(dir)
        else
            i = argmin([hypot(q.p[1] - x, q.p[2] - y) for q in along.points])
            j0, j1 = max(i - 1, 1), min(i + 1, length(along.points))
            tu = (along.points[j1].p[1] - along.points[j0].p[1]) / P.span[1]
            tv = (along.points[j1].p[2] - along.points[j0].p[2]) / P.span[2]
            nt = hypot(tu, tv)
            nt == 0 && continue
            du, dv = -dir * tv / nt, dir * tu / nt
        end
        # the box touches the point at distance r, whatever the direction
        cu = u + du * (r + hw * abs(du))
        cv = v + dv * (r + hh * abs(dv))
        (cu - hw < 0.01 || cu + hw > 0.99 || cv - hh < 0.01 || cv + hh > 0.99) && continue
        score = minimum(
            o -> hypot(max(abs(o[1] - cu) - hw, 0), max(abs(o[2] - cv) - hh, 0) * 1.4),
            P.obstacles;
            init=1.0,
        )
        for (bu, bv, bw, bh) in P.boxes
            score = min(
                score,
                hypot(max(abs(bu - cu) - hw - bw, 0), max(abs(bv - cv) - hh - bh, 0) * 1.4),
            )
        end
        if score <= 0
            score = -overlap
        end
        # enough room is enough: then nearer the point, and nearer the middle of a curve
        score =
            min(score, room) - 0.25 * r -
            (isnothing(along) ? 0.0 : 0.02 * abs(_fraction(along, x, y) - 0.5))
        if score > best_score
            (best, best_score, best_far) = ((cu, cv), score, r > near)
        end
    end
    best_score == -Inf && return ((cands[1][1], cands[1][2]), false)
    push!(P.boxes, (best..., hw, hh))
    return ((P.lo[1] + best[1] * P.span[1], P.lo[2] + best[2] * P.span[2]), best_far)
end
function _fraction(c, x, y)
    nearest = argmin([hypot(q.p[1] - x, q.p[2] - y) for q in c.points])
    return (nearest - 1) / max(length(c.points) - 1, 1)
end
# A short line from a point to its label, stopping at the edge of the label
function _leader(P::_LabelPlacer, (x, y), (lx, ly), label)
    hw, hh = _half_size(label)
    u, v = (x - P.lo[1]) / P.span[1], (y - P.lo[2]) / P.span[2]
    lu, lv = (lx - P.lo[1]) / P.span[1], (ly - P.lo[2]) / P.span[2]
    t = 1 - min(hw / max(abs(lu - u), 1e-9), hh / max(abs(lv - v), 1e-9), 1)
    s0 = 0.015 / max(hypot(lu - u, lv - v), 1e-9)       # clear of the marker
    a, b = (u + (lu - u) * s0, v + (lv - v) * s0), (u + (lu - u) * t, v + (lv - v) * t)
    return [P.lo[1] + a[1] * P.span[1], P.lo[1] + b[1] * P.span[1]],
    [P.lo[2] + a[2] * P.span[2], P.lo[2] + b[2] * P.span[2]]
end
function _curve_look(kind)
    return (;
        color=kind == :pattern_fold ? "#2a78d6" : get(TYPE_COLORS, kind, :black),
        ls=get(CURVE_STYLES, kind, :solid),
        lw=2,
    )
end

# The regions as coloured cells, the axes and the curves of one panel
function _curves_panel(map, kinds, fill_of)
    rg = map.regions
    pl = if isnothing(rg)
        plot()
    else
        heatmap(
            rg.xs,
            rg.ys,
            rg.index;
            c=cgrad(
                [
                    fill_of[nm] for
                    nm in (length(rg.names) == 1 ? [rg.names; rg.names] : rg.names)
                ],
                max(length(rg.names), 2);
                categorical=true,
            ),
            clims=(0.5, max(length(rg.names), 2) + 0.5),
            colorbar=false,
            label="",
        )
    end
    plot!(
        pl;
        xlims=map.ranges[1],
        ylims=map.ranges[2],
        framestyle=:box,
        xlabel=_tex_name(map.names[1]),
        ylabel=_tex_name(map.names[2]),
        fontfamily="Computer Modern",
        guidefontsize=12,
        tickfontsize=9,
        legend=:outertop,
        legend_columns=min(2, length(kinds) + 1),
        legendfontsize=8,
        grid=false,
        foreground_color_legend=nothing,
        title=map.dimension == 0 ? "" : "$(map.dimension)D",
        titlefontsize=12,
    )
    foreach(
        kind -> plot!(pl, [NaN], [NaN]; _curve_look(kind)..., label=CURVE_LABELS[kind]),
        kinds,
    )
    for c in map.curves
        plot!(
            pl,
            [q.p[1] for q in c.points],
            [q.p[2] for q in c.points];
            _curve_look(c.type)...,
            label="",
        )
    end
    return pl
end

# Curve names and codim-2 labels go where they are farthest from every line, numeral and
# marker
function _name_curves!(pl, map)
    place = _LabelPlacer(map, map.regions)
    for q in map.points
        scatter!(pl, [q.p[1]], [q.p[2]]; color=:white, msc=:black, msw=1.2, ms=5, label="")
        (x, y), far = _place!(
            place,
            q.label,
            [(q.p[1], q.p[2], r, a) for r in (0.05, 0.08, 0.11, 0.14) for a in 0:30:330],
        )
        far && plot!(
            pl,
            _leader(place, (q.p[1], q.p[2]), (x, y), q.label)...;
            color=:gray25,
            lw=0.6,
            label="",
        )
        annotate!(pl, x, y, text(q.label, 9, :center, "Computer Modern"))
    end
    for c in map.curves
        n = length(c.points)
        cands = [
            (c.points[i].p[1], c.points[i].p[2], 0.015, side) for
            i in unique(clamp.(round.(Int, n .* (0.1:0.05:0.9)), 1, n)) for side in (-1, 1)
        ]
        (x, y), _ = _place!(place, c.name, cands; along=c)
        annotate!(
            pl, x, y, text(c.name, 9, :center, _curve_look(c.type).color, "Computer Modern")
        )
    end
    return pl
end

# A numeral in every region, with an arrow from outside where it does not fit
function _name_regions!(pl, map, numeral)
    w = map.ranges[1][2] - map.ranges[1][1]
    for (x, y, name, style) in map.regions.labels
        if style == :arrow
            # outside the region, towards the middle of the plot, with an arrow to
            # it
            right = x < map.ranges[1][1] + w / 2
            xt = x + (right ? 1 : -1) * 0.08w
            plot!(pl, [xt, x], [y, y]; color=:gray25, lw=0.8, label="")
            scatter!(
                pl,
                [x],
                [y];
                marker=right ? :ltriangle : :rtriangle,
                ms=3.5,
                color=:gray25,
                msw=0,
                label="",
            )
            annotate!(
                pl,
                xt,
                y,
                text(
                    (right ? " " : "") * numeral[name] * (right ? "" : " "),
                    10,
                    right ? :left : :right,
                    :gray15,
                    "Computer Modern",
                ),
            )
        else
            annotate!(
                pl, x, y, text(numeral[name], 10, :center, :gray15, "Computer Modern")
            )
        end
    end
    return pl
end

function figure(::Val{:two_par}, d)
    kinds = unique(c.type for map in d.maps for c in map.curves)
    numeral, names = Forca.region_numerals(
        unique(
            reduce(
                vcat,
                [map.regions.names for map in d.maps if !isnothing(map.regions)];
                init=String[],
            ),
        ),
    )
    fill_of = Dict(name => _region_fill(name, numeral) for name in names)
    panels = map(d.maps) do map
        pl = _curves_panel(map, kinds, fill_of)
        _name_curves!(pl, map)
        scatter!(
            pl,
            [map.set[1]],
            [map.set[2]];
            color=:black,
            ms=5,
            msc=:white,
            msw=1,
            label="the set",
        )
        isnothing(map.regions) && return pl
        _name_regions!(pl, map, numeral)
        # every panel lists every region, so that the panels are equally high
        for name in names
            scatter!(
                pl,
                [NaN],
                [NaN];
                marker=:square,
                ms=6,
                msw=0.5,
                color=fill_of[name],
                label=numeral[name] * "  " * name,
            )
        end
        return pl
    end
    return plot(
        panels...;
        layout=(1, length(panels)),
        size=(560 * length(panels), 560),
        margin=4Plots.mm,
        dpi=200,
    )
end
