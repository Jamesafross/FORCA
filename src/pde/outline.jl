# outline.jl
# Map-shaped domains for PDE models: an outline file (closed curves of x, y
# points) and the grid cells that lie inside it.

"""
    Region(rings; file = "")

A region of the plane bounded by closed curves: each ring is a vector of
`(x, y)` corners. A point is inside if it lies within an odd number of
rings, so a ring inside another one is a hole (a lake) and separate rings
are separate islands. `x0`, `y0` is the lower left corner of the box around
it, `width` and `height` its sides.
"""
struct Region
    file::String
    rings::Vector{Vector{NTuple{2,Float64}}}
    x0::Float64
    y0::Float64
    width::Float64
    height::Float64
end

function Region(rings; file="")
    curves = [[(Float64(x), Float64(y)) for (x, y) in ring] for ring in rings]
    isempty(curves) && error("A region needs at least one ring")
    all(r -> length(r) >= 3, curves) ||
        error("Every ring of a region needs at least 3 points")
    xs, ys = [q[1] for r in curves for q in r], [q[2] for r in curves for q in r]
    x0, y0 = minimum(xs), minimum(ys)
    return Region(file, curves, x0, y0, maximum(xs) - x0, maximum(ys) - y0)
end

function Base.show(io::IO, r::Region)
    return print(
        io,
        "Region(",
        length(r.rings),
        " ring(s), ",
        round(r.width; sigdigits=4),
        " × ",
        round(r.height; sigdigits=4),
        ")",
    )
end

"Longest side of the box around a region."
region_size(r::Region) = max(r.width, r.height)

"""
    read_region(file)

Read a [`Region`](@ref) from a CSV file with the columns `ring,x,y`: the
corners of each closed curve in order, `ring` being its number. Lines that
start with `#` are comments. The unit of x and y is the unit of length of
the model.
"""
function read_region(file::AbstractString)
    isfile(file) || error("Region file not found: $file")
    rings, names = Vector{NTuple{2,Float64}}[], String[]
    header = false
    for (i, line) in enumerate(eachline(file))
        (isempty(strip(line)) || startswith(line, '#')) && continue
        cells = strip.(split(line, ','))
        if !header
            cells == ["ring", "x", "y"] || error("$file: the first line should be ring,x,y")
            header = true
            continue
        end
        x, y = length(cells) == 3 ? tryparse.(Float64, cells[2:3]) : (nothing, nothing)
        (isnothing(x) || isnothing(y)) &&
            error("$file, line $i: expected a ring number, x and y")
        if isempty(names) || names[end] != cells[1]
            cells[1] in names &&
                error("$file, line $i: the points of ring $(cells[1]) are not together")
            push!(names, cells[1])
            push!(rings, NTuple{2,Float64}[])
        end
        push!(rings[end], (x, y))
    end
    return Region(rings; file=abspath(file))
end

"""
    region_cells(r::Region, n)

Square cells over the box around `r`, `n` along its longest side. Returns
`(h, land)`: the side of a cell and a matrix (first index along x) that is 0
where the centre of a cell is outside `r` and the number of its piece of
land elsewhere. Cells inside the same rings have the same number, so two
islands stay apart even where the water between them is narrower than a cell.
"""
function region_cells(r::Region, n)
    h = region_size(r) / n
    shape = (max(1, ceil(Int, r.width / h - 1e-9)), max(1, ceil(Int, r.height / h - 1e-9)))
    within = [Int[] for _ in 1:shape[1], _ in 1:shape[2]]       # the rings around each cell
    crossings = Float64[]
    for (k, ring) in enumerate(r.rings), j in 1:shape[2]
        y = r.y0 + (j - 0.5) * h
        empty!(crossings)
        for a in eachindex(ring)
            (x1, y1), (x2, y2) = ring[a], ring[mod1(a + 1, length(ring))]
            (y1 > y) == (y2 > y) || push!(crossings, x1 + (y - y1) * (x2 - x1) / (y2 - y1))
        end
        sort!(crossings)
        for c in 1:2:(length(crossings) - 1), i in 1:shape[1]
            crossings[c] < r.x0 + (i - 0.5) * h <= crossings[c + 1] &&
                push!(within[i, j], k)
        end
    end
    numbers = Dict{Vector{Int},Int}()
    land = [isodd(length(w)) ? get!(numbers, w, length(numbers) + 1) : 0 for w in within]
    return h, land
end
