# space.jl
# Reaction–diffusion PDEs (and spatially extended DDEs) on a grid: the
# method of lines.
#
# A model with a `space` section lives on [0, L] (or the square [0, L]²):
#
#   ∂u_i/∂t = f_i(u, u(t - τ₁), …) + Σ_j (D_ij ∇²u_j + Cx_ij ∂u_j/∂x + Cy_ij ∂u_j/∂y)
#
# with the reaction terms f and the derivatives in space from `equations`
# (`laplacian`, `dx`, `dy`), the D_ii also from `diffusion`, and the boundary
# condition from `space.boundary`:
#
#   neumann    no flux: nothing crosses the wall, neither by diffusion nor by advection
#              (grid includes the boundary points). Without advection: ∂u/∂n = 0
#   periodic   a ring / torus
#   dirichlet  u = boundary value   (grid holds the interior points only)
#
# ∇² is the standard second-order finite-difference Laplacian, made of a gradient
# and a divergence like the other derivatives (operators.jl). They are built on the
# unit domain and scaled by 1/L² or 1/L, so the domain length L can be a parameter
# (and be continued like any other). `space.region` gives a map-shaped domain
# instead: the square cells inside an outline (outline.jl). The grid
# system is an ODE (or DDE) of size n × points, with an exact sparse
# Jacobian assembled from the model's symbolic local Jacobian, so it can be
# continued with BifurcationKit (homogeneous states, Turing bifurcations,
# branches of patterns) and simulated with the same parameter file.

"""
    SpaceGrid

Finite-difference grid of a PDE model: `dims` (1 or 2), domain length `L`,
points per side `n_side`, total points `n_points`, `boundary`, coordinates
`x` (and `y` in 2D, as vectors over all points), the gradient and the divergence
(`operators`, see [`Operators`](@ref)), the Laplacian `lap` made of them
(sparse) and, for Dirichlet conditions, `lap_boundary`: the vector that adds
the boundary value's contribution (∇²u = lap·u + value·lap_boundary).

On a map-shaped domain the points are the centres of the square cells inside
it: `shape` is the size of the rectangle of cells around it, `cells` the
place of each point in that rectangle, and `region` the outline (`nothing`
otherwise). [`grid_image`](@ref) puts values back on the rectangle.
"""
struct SpaceGrid
    dims::Int
    L::Float64
    n_side::Int
    n_points::Int
    boundary::Symbol
    x::Vector{Float64}
    y::Vector{Float64}
    operators::Operators
    lap::SparseMatrixCSC{Float64,Int}
    lap_boundary::Vector{Float64}
    shape::NTuple{2,Int}
    cells::Vector{Int}
    region::Union{Nothing,Region}
end

function SpaceGrid(dims, L, n_side, boundary, x, y, operators::Operators)
    lap, lap_boundary = laplacian_matrix(operators)
    return SpaceGrid(
        dims,
        L,
        n_side,
        length(x),
        boundary,
        x,
        y,
        operators,
        lap,
        lap_boundary,
        (n_side, dims == 1 ? 1 : n_side),
        collect(1:length(x)),
        nothing,
    )
end

"Is the grid a map-shaped part of its rectangle?"
is_masked(g::SpaceGrid) = g.n_points < prod(g.shape) || !isnothing(g.region)

# Positions of N points along [0, L] and the distance between them
function _points_1d(L, N, boundary)
    h = L / (
        if boundary == :periodic
            N
        elseif boundary == :neumann
            N - 1
        else
            N + 1
        end
    )
    first_point = boundary == :dirichlet ? 1 : 0        # interior points only
    return ((0:(N - 1)) .+ first_point) .* h, h
end

"""
    SpaceGrid(L, n_side; boundary = :neumann, dims = 1)

Grid of `n_side` points per side on [0, L] (or [0, L]²).
"""
function SpaceGrid(L, n_side; boundary=:neumann, dims=1)
    boundary in BOUNDARIES || error("boundary must be one of $(join(BOUNDARIES, ", "))")
    n_side >= 3 || error("A grid needs at least 3 points per side")
    x1, h = _points_1d(Float64(L), n_side, boundary)
    shape = (n_side, dims == 1 ? 1 : n_side)           # x varies fastest
    operators = Operators(1:prod(shape), shape, h, boundary; dims)
    xs = repeat(x1, shape[2])
    ys = dims == 1 ? zeros(n_side) : repeat(x1; inner=n_side)
    return SpaceGrid(dims, L, n_side, boundary, xs, ys, operators)
end

"""
    SpaceGrid(land::AbstractMatrix, h; boundary = :neumann, x0 = 0, y0 = 0)
    SpaceGrid(region::Region, n_side; boundary = :neumann, unit = 1)

Grid of the square cells (side `h`) where `land` is not 0 or false, first
index along x, with the lower left corner at (`x0`, `y0`). Neighbouring cells
exchange with each other if they have the same number in `land`; every other
side of a cell is boundary: nothing crosses it (`:neumann`), or the value
there is fixed (`:dirichlet`). What leaves one cell enters the next, so with
`:neumann` diffusion conserves the total exactly.

For a [`Region`](@ref) the cells are those of [`region_cells`](@ref),
`n_side` along its longest side; lengths are divided by `unit`.
"""
function SpaceGrid(
    land::AbstractMatrix{<:Integer},
    h::Real;
    boundary=:neumann,
    x0=0.0,
    y0=0.0,
    region=nothing,
)
    boundary in (:neumann, :dirichlet) || error(
        "The boundary of a map-shaped domain must be neumann or dirichlet, got $boundary",
    )
    cells = findall(!iszero, land)
    isempty(cells) && error("No grid cell lies inside the domain: use more points")
    places = LinearIndices(land)[cells]
    operators = Operators(
        places,
        size(land),
        Float64(h),
        boundary;
        dims=2,
        half_cells=true,
        joined=(a, b) -> land[a] == land[b],
    )
    lap, lap_boundary = laplacian_matrix(operators)
    xs = [x0 + (c[1] - 0.5) * h for c in cells]
    ys = [y0 + (c[2] - 0.5) * h for c in cells]
    n_side = maximum(size(land))
    return SpaceGrid(
        2,
        n_side * h,
        n_side,
        length(cells),
        boundary,
        xs,
        ys,
        operators,
        lap,
        lap_boundary,
        size(land),
        places,
        region,
    )
end

function SpaceGrid(region::Region, n_side::Integer; boundary=:neumann, unit::Real=1.0)
    n_side >= 3 || error("A grid needs at least 3 points per side")
    h, land = region_cells(region, n_side)
    return SpaceGrid(
        land, h / unit; boundary, x0=region.x0 / unit, y0=region.y0 / unit, region
    )
end

"""
    space_grid(m, p; points = nothing, boundary = nothing, dimensions = nothing)

The grid of PDE model `m` on the unit domain (the Laplacian is scaled by
1/L² at run time, see [`domain_length`](@ref)), from the model's `space` section; `points`,
`boundary` and `dimensions` override it (from the `[space]` section of the parameter file).
"""
function space_grid(
    m::Model, p::Parameters; points=nothing, boundary=nothing, dimensions=nothing
)
    sp = m.space
    isnothing(sp) && error("Model \"$(m.name)\" has no `space` section")
    dims = something(dimensions, sp.dims)
    dims in (1, 2) || error("space.dimensions must be 1 or 2, got $dims")
    region = sp.region
    isnothing(region) || dims == 2 || error("space: a region is 2D")
    isnothing(region) || return SpaceGrid(
        region,
        something(points, sp.points);
        boundary=Symbol(something(boundary, sp.boundary)),
        unit=region_size(region),
    )
    return SpaceGrid(
        1.0,
        something(points, sp.points);
        boundary=Symbol(something(boundary, sp.boundary)),
        dims,
    )
end

function space_grid(cfg::AbstractDict, p=model_params(cfg))
    s = _section(cfg, "space")
    return space_grid(
        cfg["_model"],
        p;
        points=get(s, "points", nothing),
        boundary=get(s, "boundary", nothing),
        dimensions=get(s, "dimensions", nothing),
    )
end

"Whether `m` is a PDE: it has a `space` section, and no inputs through kernels."
is_pde(m::Model) = !isnothing(m.space) && isempty(m.inputs)

"Domain length of a PDE model at parameters `p`."
function domain_length(m::Model, p::Parameters)
    L = m.space.length
    return L isa Symbol ? getproperty(p, L) : L
end

"""
    GridModel

A PDE model on its grid: the right-hand side and exact sparse Jacobian of
the method-of-lines system. State layout: variable-major, each variable's
values at every grid point (`n_points` values) in turn.
"""
struct GridModel
    model::Model
    grid::SpaceGrid
    n::Int
    bvals::Vector{Float64}    # Dirichlet boundary value of each variable
    # derivatives along x and y for the two directions of flow, see _derivative_on
    slopes::Dict{Tuple{Int,Int,Bool},Tuple{SparseMatrixCSC{Float64,Int},Vector{Float64}}}
end
function GridModel(m::Model, g::SpaceGrid, n, bvals)
    slopes = Dict(
        (axis, direction, free_exit) =>
            derivative_matrix(g.operators, axis, direction; free_exit) for
        axis in 1:2 if m.advection[axis] for direction in (-1, 1) for
        free_exit in (false, true)
    )
    return GridModel(m, g, n, bvals, slopes)
end

"""
    grid_model(m, g::SpaceGrid)

The method-of-lines system of PDE model `m` on grid `g`. Models with
nonlocal field inputs are refused: simulate those on a ring with
`make sim MODE=space`.
"""
function grid_model(m::Model, g::SpaceGrid)
    isempty(m.inputs) || error(
        "Model \"$(m.name)\" has nonlocal field inputs: grids support local reaction–diffusion " *
        "models; use the ring simulation (make sim MODE=space) and the field analysis for neural fields",
    )
    m.advection[2] &&
        g.dims == 1 &&
        error("Model \"$(m.name)\" uses dy, which needs 2D: set space.dimensions to 2")
    bv = [
        get(
            m.space === nothing ? Dict{Symbol,Float64}() : m.space.boundary_values,
            v.name,
            0.0,
        ) for v in m.variables
    ]
    return GridModel(m, g, n_variables(m), bv)
end

n_unknowns(G::GridModel) = G.n * G.grid.n_points
_blk(G::GridModel, i) = ((i - 1) * G.grid.n_points + 1):(i * G.grid.n_points)

"Grid state with every variable equal to `u` (a homogeneous state)."
function homogeneous_grid_state(G::GridModel, u::AbstractVector)
    return reduce(vcat, [fill(Float64(u[i]), G.grid.n_points) for i in 1:G.n])
end

"Values of variable `i` (index or name) on the grid."
grid_values(G::GridModel, U::AbstractVector, i::Integer) = view(U, _blk(G, i))
function grid_values(G::GridModel, U::AbstractVector, name)
    return grid_values(G, U, variable_index(G.model, name))
end

"Grid coordinates scaled to the domain length at parameters `p`: `x` (1D) or `(x, y)` (2D)."
function grid_coordinates(G::GridModel, p::Parameters)
    return (
        L=domain_length(G.model, p);
        G.grid.dims == 1 ? G.grid.x .* L : (G.grid.x .* L, G.grid.y .* L)
    )
end

"""
    grid_image(G, v, p)

The values `v` of one variable on a 2D grid as a picture: `(xs, ys, V)` with
the coordinates along each side and `V[i, j]` at (`xs[i]`, `ys[j]`), `NaN`
outside a map-shaped domain.
"""
function grid_image(G::GridModel, v, p::Parameters)
    g = G.grid
    x, y = grid_coordinates(G, p)
    V = fill(NaN, g.shape)
    V[g.cells] .= v
    side(coords, index) = (
        a=argmin(index);
        b=argmax(index);
        h=index[b] > index[a] ? (coords[b] - coords[a]) / (index[b] - index[a]) : 1.0;
        (i -> coords[a] + (i - index[a]) * h)
    )
    at = CartesianIndices(g.shape)[g.cells]
    return side(x, getindex.(at, 1)).(1:g.shape[1]),
    side(y, getindex.(at, 2)).(1:g.shape[2]),
    V
end

# The derivatives in space on the grid, one at a time: calls f(i, j, a, M, wall) for every
# term a (M * u_j + value of u_j at the wall * wall) of equation i
function _spatial_terms(f, G::GridModel, p::Parameters)
    g, L = G.grid, domain_length(G.model, p)
    D = diffusion_matrix(G.model, p)
    for j in 1:G.n, i in 1:G.n
        iszero(D[i, j]) || f(i, j, D[i, j] / L^2, g.lap, g.lap_boundary)
    end
    has_advection(G.model) || return nothing
    for (axis, C) in enumerate(advection_matrices(G.model, p)), j in 1:G.n, i in 1:G.n
        a = C[i, j] / L
        iszero(a) && continue
        if i == j
            # a ∂u/∂x with a < 0 carries u to the right
            f(i, j, a, G.slopes[axis, a < 0 ? 1 : -1, iszero(D[i, i])]...)
        else
            # the slope of another variable has no direction of flow: the mean of both
            f(i, j, a / 2, G.slopes[axis, 1, false]...)
            f(i, j, a / 2, G.slopes[axis, -1, false]...)
        end
    end
end

function _add_spatial_terms!(dU, U::AbstractVector, G::GridModel, p::Parameters)
    _spatial_terms(G, p) do i, j, a, M, wall
        r = _blk(G, i)
        mul!(view(dU, r), M, view(U, _blk(G, j)), a, 1.0)
        if G.bvals[j] != 0
            @views dU[r] .+= (a * G.bvals[j]) .* wall
        end
    end
    return dU
end

# What the grid is too coarse for: (variable, spacing, largest spacing that will do) for each
# variable whose advection beats its diffusion over one spacing. Its thinnest layers, D/|c|
# wide, then lie between two points.
function coarse_advection(G::GridModel, p::Parameters)
    has_advection(G.model) || return Tuple{Symbol,Float64,Float64}[]
    h = G.grid.operators.h * domain_length(G.model, p)
    D, (Cx, Cy) = diffusion_matrix(G.model, p), advection_matrices(G.model, p)
    speeds = [hypot(Cx[i, i], Cy[i, i]) for i in 1:G.n]
    return [
        (v.name, h, 2D[i, i] / speeds[i]) for
        (i, v) in enumerate(G.model.variables) if D[i, i] > 0 && speeds[i] * h > 2D[i, i]
    ]
end

function _warn_coarse_advection(G::GridModel, p::Parameters)
    for (name, h, enough) in coarse_advection(G, p)
        points = ceil(Int, G.grid.n_side * h / enough)
        @warn "The grid is coarse for the advection of $name: steep fronts and layers at a wall can be thinner than its spacing of $(sig(h, 3)), and then overshoot. To resolve them use a spacing below $(sig(enough, 3)), about $points points per side (space.points)"
    end
end

"""
    grid_rhs!(dU, U, G, p; lagged = nothing)

Right-hand side of the PDE on its grid. For a model with delays,
`lagged[j]` is the grid state a delay τⱼ ago (default: the current state,
which is what steady states see).
"""
function grid_rhs!(dU, U::AbstractVector, G::GridModel, p::Parameters; lagged=nothing)
    m, P, n = G.model, G.grid.n_points, G.n
    u = zeros(eltype(U), n)
    du = zeros(eltype(dU), n)
    dl = m.delays
    nd = has_delays(m) ? length(delay_values(m, p)) : 0
    lag = zeros(
        isnothing(lagged) ? eltype(U) : promote_type(eltype(U), map(eltype, lagged)...),
        n * nd,
    )
    @inbounds for x in 1:P
        for i in 1:n
            u[i] = U[(i - 1) * P + x]
        end
        if nd == 0
            m.rhs_iip(du, u, p)
        else
            for j in 1:nd, i in 1:n
                lag[(j - 1) * n + i] = isnothing(lagged) ? u[i] : lagged[j][(i - 1) * P + x]
            end
            dl.rhs_iip(du, u, lag, p)
        end
        for i in 1:n
            dU[(i - 1) * P + x] = du[i]
        end
    end
    return _add_spatial_terms!(dU, U, G, p)
end

grid_rhs(U::AbstractVector, G::GridModel, p::Parameters) = grid_rhs!(similar(U), U, G, p)

# Block-diagonal sparse matrix from one n×n (or n×nm-block) local matrix per point
function _pointwise(G::GridModel, blocks)
    P, n = G.grid.n_points, G.n
    I_, J_, V_ = Int[], Int[], Float64[]
    sizehint!(I_, P * n * n)
    sizehint!(J_, P * n * n)
    sizehint!(V_, P * n * n)
    for x in 1:P
        B = blocks[x]
        for a in 1:n, b in 1:n
            v = B[a, b]
            v == 0 && continue
            push!(I_, (a - 1) * P + x)
            push!(J_, (b - 1) * P + x)
            push!(V_, v)
        end
    end
    return sparse(I_, J_, V_, n * P, n * P)
end

function _point_state(G::GridModel, U::AbstractVector, x)
    return [U[(i - 1) * G.grid.n_points + x] for i in 1:G.n]
end

"""
    grid_jacobian(U, G, p)

Exact sparse Jacobian of the grid system at `U` (for a DDE: at constant
history, i.e. the sum of the instantaneous and delayed parts).
"""
function grid_jacobian(U::AbstractVector, G::GridModel, p::Parameters)
    m = G.model
    J = _pointwise(G, [jacobian(_point_state(G, U, x), m, p) for x in 1:G.grid.n_points])
    return J + _spatial_matrix(G, p)
end

# The derivatives in space as one sparse matrix for the whole grid state
function _spatial_matrix(G::GridModel, p::Parameters)
    P = G.grid.n_points
    rows, cols, vals = Int[], Int[], Float64[]
    _spatial_terms(G, p) do i, j, a, M, _
        r, c, v = findnz(M)
        append!(rows, r .+ (i - 1) * P)
        append!(cols, c .+ (j - 1) * P)
        return append!(vals, a .* v)
    end
    return sparse(rows, cols, vals, G.n * P, G.n * P)
end

"""
    grid_delay_system(U, G, p)

Linearisation of a grid DDE about the steady state `U`: `(J₀, Js, τs)`,
sparse, with the derivatives in space in J₀.
"""
function grid_delay_system(U::AbstractVector, G::GridModel, p::Parameters)
    m, n = G.model, G.n
    τs = delay_values(m, p)
    P = G.grid.n_points
    states = [_point_state(G, U, x) for x in 1:P]
    J0 = _pointwise(G, [m.delays.jac_now(u, p) for u in states]) + _spatial_matrix(G, p)
    lagjs = [m.delays.jac_lag(u, p) for u in states]
    Js = [
        _pointwise(G, [L[:, ((j - 1) * n + 1):(j * n)] for L in lagjs]) for
        j in eachindex(τs)
    ]
    return J0, Js, τs
end

"""
    grid_newton(G, p, U0; max_iter = 50, tol = 1e-10)

Newton's method for a steady state of the grid system from `U0`, with the
sparse exact Jacobian and backtracking. Returns `(U, converged)`.
"""
function grid_newton(
    G::GridModel, p::Parameters, U0::AbstractVector; max_iter=50, tol=1e-10
)
    U = float.(copy(U0))
    f = grid_rhs(U, G, p)
    nf = norm(f, Inf)
    for _ in 1:max_iter
        nf <= tol * (1 + norm(U, Inf)) && return U, true
        δ = try
            grid_jacobian(U, G, p) \ f
        catch
            return U, false
        end
        t = 1.0
        improved = false
        for _ in 1:20
            Un = U .- t .* δ
            fn = grid_rhs(Un, G, p)
            nfn = norm(fn, Inf)
            if isfinite(nfn) && nfn < (1 - 1e-4 * t) * nf
                U, f, nf, improved = Un, fn, nfn, true
                break
            end
            t /= 2
        end
        improved || break
    end
    return U, nf <= tol * (1 + norm(U, Inf))
end

"""
    grid_steady_states(G, p; settings = SteadyStateSettings())

Steady states of the grid system that start from the homogeneous steady
states of the point model (exact for Neumann and periodic boundaries; for
Dirichlet boundaries, and for walls with advection towards them, Newton then bends them).
"""
function grid_steady_states(G::GridModel, p::Parameters; settings=SteadyStateSettings())
    out = Vector{Vector{Float64}}()
    for u in find_steady_states(G.model, p; settings)
        U, ok = grid_newton(G, p, homogeneous_grid_state(G, u))
        ok &&
            !any(W -> maximum(abs, W .- U) < 1e-6 * (1 + maximum(abs, U)), out) &&
            push!(out, U)
    end
    return out
end

"""
    grid_modes(g::SpaceGrid, L; k_max = Inf)

Wavenumbers of the Laplacian eigenfunctions a domain of length `L`
supports, in the continuum: nπ/L for Neumann (cos) and Dirichlet (sin,
n ≥ 1), 2πn/L for periodic; in 2D, |k| over all pairs (n₁, n₂). A
map-shaped domain has no such formula: its lowest modes are computed on a
coarse grid, and above those, where the modes lie close together, evenly
spaced wavenumbers up to the shortest wave of the grid stand in for them.
"""
function grid_modes(g::SpaceGrid, L; k_max=Inf)
    is_masked(g) && return filter(<=(k_max), _masked_modes(g) ./ L)
    step = g.boundary == :periodic ? 2π / L : π / L
    nmax = g.boundary == :periodic ? g.n_side ÷ 2 : g.n_side - 1
    n0 = g.boundary == :dirichlet ? 1 : 0
    ks1 = [n * step for n in n0:nmax]
    ks = if g.dims == 1
        ks1
    else
        sort(unique(round.([hypot(a, b) for a in ks1 for b in ks1]; digits=12)))
    end
    return filter(<=(k_max), ks)
end

# Wavenumbers of a map-shaped grid, in the grid's own unit of length
function _masked_modes(g::SpaceGrid)
    coarse = g
    if g.n_points > 1500
        isnothing(g.region) && error(
            "The modes of a mask with more than 1500 cells are not computed: give k_max and domain_length in [field]",
        )
        n = max(3, floor(Int, g.n_side * sqrt(1000 / g.n_points)))
        coarse = SpaceGrid(g.region, n; boundary=g.boundary, unit=region_size(g.region))
    end
    ks = sqrt.(max.(0.0, -eigvals(Symmetric(Matrix(coarse.lap)))))
    # one zero mode per island: round-off leaves them near 0
    ks[ks .< 1e-5 * maximum(ks)] .= 0.0
    ks = sort(unique(round.(ks; digits=9)))
    coarse === g && return ks
    # a wave needs several cells to be right: trust the coarse grid up to a quarter of its
    # shortest one
    trusted = filter(<=(π * coarse.n_side / 4), ks)
    return vcat(trusted, range(last(trusted), π * g.n_side; length=200)[2:end])
end

"""
    grid_spectrum(U, G, p; nev = 10, delay_settings = DelaySpectrumSettings())

Rightmost eigenvalues of the grid system at the steady state `U` (dense
eigenvalues for an ODE; collocation + Newton for a DDE).
"""
function grid_spectrum(
    U::AbstractVector,
    G::GridModel,
    p::Parameters;
    nev=10,
    delay_settings=DelaySpectrumSettings(),
)
    if has_delays(G.model)
        J0, Js, τs = grid_delay_system(U, G, p)
        λ, _ = delay_eigen(Matrix(J0), Matrix.(Js), τs; settings=delay_settings, nev)
        return λ[1:min(nev, end)]
    end
    λ = eigvals(Matrix(grid_jacobian(U, G, p)))
    return sort(λ; by=real, rev=true)[1:min(nev, end)]
end
