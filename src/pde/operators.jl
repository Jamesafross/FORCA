# operators.jl
# Derivatives in space on a grid, all made of two: the gradient, from the grid points to the
# faces halfway between neighbours, and the divergence, from the faces back to the points.
#
#   diffusion    ∇·(D ∇u)   div * (D * (grad * u))
#   the Laplacian    ∇²u    div * grad * u
#   advection    ∂u/∂x      div * (u on the faces across x)
#
# What goes through a face leaves one point and enters the next, so nothing is made or lost
# on the way, and a wall that nothing crosses is simply a face that is left out: that is the
# no-flux boundary, for the sum of diffusion and advection. (The central difference applied
# twice would also give a second derivative, but one that does not see ripples from one
# point to the next.)
#
# The value of u on a face is a choice. The mean of its two neighbours makes ripples behind
# a steep front; the value upstream smears the front out. Taken here: the parabola through
# the two neighbours and one more point upstream (third-order upwind), which damps
# only the ripples that the grid cannot resolve.

"""
    Operators

The gradient and the divergence of a grid, as sparse matrices. `grad` takes values at the
points to the slopes at the faces between them, and `div` takes what flows through the faces
to what each point gains; the Laplacian is `div * grad`. Next to a wall with a fixed value
`w` (Dirichlet) the slope is `grad * u + w * grad_wall`. `from` and `to` are the points on
the two sides of each face (0: the wall) and `along` its direction: 1 for x, 2 for y.
`before` and `after` are the next points beyond those two (0: none there, -1: the wall is the
next grid point).
"""
struct Operators
    grad::SparseMatrixCSC{Float64,Int}
    grad_wall::Vector{Float64}
    div::SparseMatrixCSC{Float64,Int}
    from::Vector{Int}
    to::Vector{Int}
    before::Vector{Int}
    after::Vector{Int}
    along::Vector{Int}
    h::Float64
    # is the wall half a spacing away from the nearest point (cells), or a whole one?
    half_cells::Bool
end

"""
    Operators(cells, shape, h, boundary; dims, half_cells = false, joined = (a, b) -> true)

The operators of the grid points at the places `cells` of a rectangle of `shape` points a
distance `h` apart. Two neighbours are coupled if `joined` says so; where a point has no
neighbour there is a wall, or the other end of the rectangle if the `boundary` is
`:periodic`. With `half_cells` each point is the centre of a cell and the wall is the side of
the cell; otherwise a `:neumann` wall goes through the outermost points, and a `:dirichlet`
one lies one spacing beyond them.
"""
function Operators(cells, shape, h, boundary; dims, half_cells=false, joined=(a, b) -> true)
    number = zeros(Int, shape)
    number[cells] .= eachindex(cells)
    places = CartesianIndices(shape)
    # the neighbour of point a, `step` points further along an axis: 0 for a wall
    function neighbour(a, axis, step)
        c = Tuple(places[cells[a]])
        i = c[axis] + step
        if boundary == :periodic
            i = mod1(i, shape[axis])
        end
        1 <= i <= shape[axis] || return 0
        next = Base.setindex(c, i, axis)
        b = number[next...]
        return b > 0 && joined(places[cells[a]], CartesianIndex(next)) ? b : 0
    end
    from, to, before, after, along = (Int[] for _ in 1:5)
    wall_is_point = boundary == :dirichlet && !half_cells
    beyond(a, axis, step) =
        if a == 0
            0
        else
            b = neighbour(a, axis, step)
            b == 0 && wall_is_point ? -1 : b
        end
    function add_face!(a, b, axis)
        push!(from, a)
        push!(to, b)
        push!(before, beyond(a, axis, -1))
        push!(after, beyond(b, axis, 1))
        return push!(along, axis)
    end
    G, V = (Int[], Int[], Float64[]), (Int[], Int[], Float64[])
    add!(M, i, j, v) = (push!(M[1], i); push!(M[2], j); push!(M[3], v))
    grad_wall = Float64[]
    for axis in 1:dims, a in eachindex(cells)
        left, right = neighbour(a, axis, -1), neighbour(a, axis, 1)
        # the width of the strip that belongs to this point
        width = (left == 0 || right == 0) && boundary == :neumann && !half_cells ? h / 2 : h
        # faces to the right, and those at a wall on the left; each is counted once
        for (b, side) in ((left, -1), (right, 1))
            b == 0 && boundary != :dirichlet && continue
            if side == 1 || b == 0
                side == 1 ? add_face!(a, b, axis) : add_face!(0, a, axis)
                face = length(from)
                distance = b == 0 && half_cells ? h / 2 : h
                add!(G, face, a, -side / distance)
                b > 0 && add!(G, face, b, side / distance)
                push!(grad_wall, b == 0 ? side / distance : 0.0)
                add!(V, a, face, side / width)
                if b > 0
                    edge = neighbour(b, axis, 1) == 0 && boundary == :neumann && !half_cells
                    add!(V, b, face, -side / (edge ? h / 2 : h))
                end
            end
        end
    end
    n_faces, n = length(from), length(cells)
    return Operators(
        sparse(G..., n_faces, n),
        grad_wall,
        sparse(V..., n, n_faces),
        from,
        to,
        before,
        after,
        along,
        h,
        half_cells,
    )
end

"""
    laplacian_matrix(O::Operators)

`(lap, wall)`: ∇²u = lap * u + w * wall on the grid, with `w` the value at a Dirichlet wall.
"""
laplacian_matrix(O::Operators) = (O.div * O.grad, O.div * O.grad_wall)

"""
    derivative_matrix(O::Operators, axis, direction; free_exit = false)

`(M, wall)`: the derivative along `axis` (1: x, 2: y) of something carried in `direction`
(1: towards larger values, -1: towards smaller ones) is M * u + w * wall, with `w` the value
at a Dirichlet wall. With `free_exit` the wall has no say where the flow leaves through it:
what is only carried, and does not diffuse, can't know what is there.
"""
function derivative_matrix(O::Operators, axis, direction; free_exit=false)
    rows, cols, vals = Int[], Int[], Float64[]
    wall = zeros(length(O.from))
    function add!(face, point, v)
        v == 0 && return nothing
        if point > 0
            push!(rows, face)
            push!(cols, point)
            push!(vals, v)
        else
            wall[face] += v
        end
        return nothing
    end
    for face in findall(==(axis), O.along)
        a, b, far = if direction > 0
            O.from[face], O.to[face], O.before[face]
        else
            O.to[face], O.from[face], O.after[face]
        end
        # from upstream to downstream: far, a | b
        if b == 0 && free_exit
            weights = far > 0 ? (-1 / 2, 3 / 2, 0.0) : (0.0, 1.0, 0.0)
        elseif (a == 0 || b == 0) && O.half_cells
            weights = a == 0 ? (0.0, 1.0, 0.0) : (0.0, 0.0, 1.0)
        elseif far != 0
            weights = (-1 / 6, 5 / 6, 2 / 6)
        else
            weights = (0.0, 1 / 2, 1 / 2)
        end
        foreach((point, v) -> add!(face, point, v), (far, a, b), weights)
    end
    on_faces = sparse(rows, cols, vals, length(O.from), size(O.div, 1))
    return O.div * on_faces, O.div * wall
end
