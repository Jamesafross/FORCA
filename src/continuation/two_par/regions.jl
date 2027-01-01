# regions.jl
# What grows in each region between the curves, and where to write its name.
#
# The curves cut the box into regions. On a grid of cells, the cells that a curve passes
# through are walls; the rest falls into connected regions, and each is named by the linear
# stability of the uniform state at one point inside it (as far from the walls as possible),
# the state followed there from the set. Where nothing grows, a region next to a pattern
# fold, on the side where the pattern exists, is bistable; next to a Turing curve in
# `unresolved`, whose pattern was not followed to its fold, it is only perhaps bistable.

const REGION_WORDS = Dict(
    :turing => "Turing",
    :hopf => "bulk oscillation",
    :turing_hopf => "waves",
    :real => "uniform state unstable (k = 0)",
    :short_wave => "short waves",
)

function _region_name(P::_Plane, X0, u0::AbstractVector, X, near_pf, pattern_side, unknown)
    # the state, followed from the set in small steps (straight, else round a corner)
    function walk(path)
        u = u0
        for (A, B) in zip(path[1:(end - 1)], path[2:end])
            h0 = min(1.0, 0.005 / max(norm(B .- A), 1e-12))
            t, h = 0.0, h0
            while t < 1
                tn = min(t + h, 1.0)
                w = _follow_state(P.L, _params(P, A .+ (B .- A) .* tn), u)
                # it changes fast here: smaller steps, or it is gone
                if isnothing(w)
                    h /= 2
                    h < 1e-3 * h0 && return nothing
                    continue
                end
                t, u, h = tn, w, min(2h, h0)
            end
        end
        return u
    end
    u = walk([X0, X])
    if isnothing(u)
        u = walk([X0, [X[1], X0[2]], X])
    end
    if isnothing(u)
        u = walk([X0, [X0[1], X[2]], X])
    end
    point = isnothing(P.L.field)
    isnothing(u) && return point ? "steady state gone" : "uniform state gone"
    # the uniform (k = 0) mode grows also when Re λ rises from k = 0 to a larger peak
    # elsewhere
    peaks = _peaks_with_uniform(P.L, u, _params(P, X); continuous_k=P.continuous_k)
    return _region_word(
        peaks,
        point,
        () -> any(((pf, Xs),) -> _same_side(Xs, X, pattern_side[pf]), near_pf),
        () -> unknown,
    )
end

# One numeral for each region name, the same in every figure and in the app (app/diagram.py
# has a copy): a figure without a region skips its numeral. Other names take VIII, IX, ...
# in alphabetical order among the names of that figure.
const REGION_NUMERALS = [
    "Uniform state" => "I",
    "Steady state stable" => "I",
    "Bistability" => "II",
    "Perhaps bistable" => "II?",
    "Turing" => "III",
    "Turing + bulk oscillation" => "IV",
    "Bulk oscillation" => "V",
    "Oscillation (Hopf)" => "V",
    "Waves" => "VI",
    "Steady state unstable" => "VII",
]
const _MORE_NUMERALS = (
    "VIII", "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI", "XVII", "XVIII", "XIX", "XX"
)
"""
    region_numerals(names) -> Dict

The Roman numeral of each region name (`REGION_NUMERALS`), and the names in the order of
their numerals.
"""
function region_numerals(names)
    fixed = Dict(REGION_NUMERALS)
    others = sort(unique(filter(n -> !haskey(fixed, n), collect(names))))
    out = Dict(n => fixed[n] for n in names if haskey(fixed, n))
    foreach(((i, n),) -> out[n] = _MORE_NUMERALS[min(i, end)], enumerate(others))
    rank(n) =
        if haskey(fixed, n)
            findfirst(p -> p.first == n, REGION_NUMERALS)
        else
            length(REGION_NUMERALS) + findfirst(==(n), others)
        end
    return out, sort(unique(collect(names)); by=rank)
end

# The name of a region from the modes that grow there; `bistable()` says if a stable pattern
# is there too, `unknown()` if one may be, because the pattern's branch stopped too soon to
# tell
function _region_word(peaks, point, bistable, unknown=() -> false)
    grows = [
        t for t in (:turing, :hopf, :turing_hopf, :real, :short_wave) if
        haskey(peaks, t) && peaks[t].growth > 1e-9
    ]
    if isempty(grows)
        bistable() && return "Bistability"
        !point && unknown() && return "Perhaps bistable"
        return point ? "Steady state stable" : "Uniform state"
    end
    point && return :hopf in grows ? "Oscillation (Hopf)" : "Steady state unstable"
    name = join([REGION_WORDS[t] for t in grows], " + ")
    return uppercase(name[1:1]) * name[2:end]
end

# The peaks of the growth of the uniform state, with the uniform (k = 0) mode itself when it
# grows
function _peaks_with_uniform(L::Level, u::AbstractVector, p::Parameters; continuous_k=true)
    peaks = mode_peaks(L, u, p; continuous_k, sign_only=true)
    λ0 = _leading(L, u, p, 0.0)
    if real(λ0) > 1e-9 && !haskey(peaks, :hopf) && !haskey(peaks, :real)
        t0 = _is_complex(λ0) ? :hopf : :real
        peaks[t0] = Probe(real(λ0), t0, abs(imag(λ0)), 0.0)
    end
    return peaks
end

# Whether points X and Y are on the same side of the polyline Xs (each judged at its nearest
# segment)
function _same_side(Xs, X, Y)
    function side(Z)
        best, sgn = Inf, 0.0
        for i in 1:(length(Xs) - 1)
            A, B = Xs[i], Xs[i + 1]
            d = B .- A
            L2 = dot(d, d)
            L2 > 0 || continue
            t = clamp(dot(Z .- A, d) / L2, 0, 1)
            dist = norm(A .+ t .* d .- Z)
            if dist < best
                (best, sgn) = (dist, sign(d[1] * (Z[2] - A[2]) - d[2] * (Z[1] - A[1])))
            end
        end
        return sgn
    end
    return side(X) == side(Y)
end

# The four cells next to cell (i, j) of an n × n grid
function _neighbours(i, j, n)
    return Iterators.filter(
        ((x, y),) -> 1 <= x <= n && 1 <= y <= n,
        ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)),
    )
end

# The plane as n × n cells (row = second parameter): 0, or the number of the curve that
# passes through the cell. `scaled` are the points of each curve
function _walls(scaled, n)
    wall = zeros(Int, n, n)
    cell(x) = clamp(floor(Int, x * n) + 1, 1, n)
    for (c, Xs) in enumerate(scaled), i in 1:(length(Xs) - 1)
        A, B = Xs[i], Xs[i + 1]
        m = max(1, ceil(Int, 4n * norm(B .- A)))
        for j in 0:m
            Z = A .+ (B .- A) .* (j / m)
            wall[cell(Z[2]), cell(Z[1])] = c
        end
    end
    return wall
end

# The connected patches between the walls: the number of the patch of each cell (0: wall),
# and how many cells each has
function _patches(wall)
    n = size(wall, 1)
    patch, sizes = zeros(Int, n, n), Int[]
    for j in 1:n, i in 1:n
        (wall[i, j] == 0 && patch[i, j] == 0) || continue
        push!(sizes, 0)
        c = length(sizes)
        stack = [(i, j)]
        patch[i, j] = c
        while !isempty(stack)
            a, b = pop!(stack)
            sizes[c] += 1
            for (x, y) in _neighbours(a, b, n)
                wall[x, y] == 0 && patch[x, y] == 0 || continue
                patch[x, y] = c
                push!(stack, (x, y))
            end
        end
    end
    return patch, sizes
end

# Steps from each cell to the nearest wall
function _wall_distance(wall)
    n = size(wall, 1)
    distance = fill(typemax(Int), n, n)
    queue = Tuple{Int,Int}[]
    for j in 1:n, i in 1:n
        if wall[i, j] != 0
            distance[i, j] = 0
            push!(queue, (i, j))
        end
    end
    head = 1
    while head <= length(queue)
        a, b = queue[head]
        head += 1
        for (x, y) in _neighbours(a, b, n)
            distance[x, y] > distance[a, b] + 1 || continue
            distance[x, y] = distance[a, b] + 1
            push!(queue, (x, y))
        end
    end
    return distance
end

# Where the name of patch `c` is written, from its roomiest cell `best`: across the patch if
# it fits there (a letter is about 1/80 of the plot), else turned along it, else outside
# with an arrow to it
function _label_place(P::_Plane, patch, c, best)
    n = size(patch, 1)
    row, column = best[1], best[2]
    left, right = column, column
    while left > 1 && patch[row, left - 1] == c
        left -= 1
    end
    while right < n && patch[row, right + 1] == c
        right += 1
    end
    low, high = row, row
    while low > 1 && patch[low - 1, column] == c
        low -= 1
    end
    while high < n && patch[high + 1, column] == c
        high += 1
    end
    width, height = (right - left + 1) / n, (high - low + 1) / n
    need = 0.05          # a Roman numeral
    if width >= need
        return _unscale(P, [(left + right - 1) / 2n, (row - 0.5) / n]), :across
    end
    how = height >= need && width >= 0.035 ? :turned : :arrow
    return _unscale(P, [(column - 0.5) / n, (low + high - 1) / 2n]), how
end

# Cells with no region (0: walls and tiny patches) take the one next to them
function _fill_gaps(index)
    n = size(index, 1)
    for _ in 1:n
        any(==(0), index) || break
        new = copy(index)
        for j in 1:n, i in 1:n
            index[i, j] == 0 || continue
            for (x, y) in _neighbours(i, j, n)
                if index[x, y] != 0
                    new[i, j] = index[x, y]
                    break
                end
            end
        end
        index = new
    end
    return index
end

# What grows where, between the curves (`regions` of a TwoParMap): the plane is cut into
# n × n cells, the curves are walls, and each patch of at least `min_cells` cells between them
# is named from what is stable at its roomiest cell (_region_name)
function _regions(
    P::_Plane,
    X0,
    u0::AbstractVector,
    curves,
    pattern_side,
    unresolved=String[];
    n::Int=200,
    min_cells=30,
)
    scaled = [[_scale(P, q.p) for q in c.points] for c in curves]
    wall = _walls(scaled, n)
    patch, sizes = _patches(wall)
    distance = _wall_distance(wall)
    names, index = String[], zeros(Int, n, n)
    labels = Tuple{Float64,Float64,String,Symbol}[]
    pattern_folds = [
        (c.name, scaled[i]) for (i, c) in enumerate(curves) if c.type == :pattern_fold
    ]
    # largest first: a name is written once, in its largest patch
    for c in sortperm(sizes; rev=true)
        sizes[c] >= min_cells || continue
        cells = findall(==(c), patch)
        room(I) = min(distance[I], I[1], I[2], n + 1 - I[1], n + 1 - I[2])
        best = cells[argmax(room.(cells))]
        X = [(best[2] - 0.5) / n, (best[1] - 0.5) / n]
        # the curves this patch touches
        touching = Set{Int}()
        for I in cells, (x, y) in _neighbours(I[1], I[2], n)
            wall[x, y] != 0 && push!(touching, wall[x, y])
        end
        touched = [curves[i].name for i in touching]
        folds_here = [(name, Xs) for (name, Xs) in pattern_folds if name in touched]
        doubtful = any(in(unresolved), touched)
        name = _region_name(P, X0, u0, X, folds_here, pattern_side, doubtful)
        k = findfirst(==(name), names)
        if isnothing(k)
            push!(names, name)
            k = length(names)
        end
        index[cells] .= k
        if !any(l -> l[3] == name, labels)
            place, how = _label_place(P, patch, c, best)
            push!(labels, (place..., name, how))
        end
    end
    xs = [P.lo[1] + (j - 0.5) / n * P.width[1] for j in 1:n]
    ys = [P.lo[2] + (i - 0.5) / n * P.width[2] for i in 1:n]
    return (; xs, ys, index=_fill_gaps(index), names, labels)
end
