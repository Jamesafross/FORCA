# edges.jl
# Absorbing edges for field simulations (`simulate_field.boundary = "absorbing"`).
#
# The simulations work in Fourier space, which is periodic. An open domain is
# therefore simulated inside a larger periodic one: a strip of width `w` is added
# outside each edge, in which activity is damped to the uniform steady state u*
# before it can come round to the other side. With depth s = 0 at the edge and
# s = 1 at the far end of the strip, and χ = sin²(πs/2),
#
#   du/dt = (1 - χ) f(u, ψ) - χ r (u - u*)
#
# in the strip: the model's own equations fade out while a pull towards u* fades
# in. At the far end only the pull is left, however strong the coupling is. The
# rate r is the fastest rate of the model at u*, so the strip does not make the
# equations stiffer. The domain itself obeys the unchanged equations; it sees a
# surrounding tissue that rests at u*, through the same kernels and delays.

"""
    AbsorbingEdges

The strips around a domain with absorbing edges: `points` grid points and a
length `width` on every side, the weight `keep` = 1 - χ of the model's own
equations and the damping rate `pull` = χr at every point of the enlarged
grid, the resting state `rest`, and `inside`, the points that belong to the
domain. Built by [`absorbing_edges`](@ref).
"""
struct AbsorbingEdges
    points::Int
    width::Float64
    keep::Vector{Float64}
    pull::Vector{Float64}
    rest::Vector{Float64}
    inside::Vector{Int}
end

"Boundary conditions of a field simulation (`simulate_field.boundary`)."
const FIELD_BOUNDARIES = ("periodic", "absorbing")

function field_boundary(sc::AbstractDict)
    b = String(get(sc, "boundary", "periodic"))
    b in FIELD_BOUNDARIES ||
        error("simulate_field.boundary must be \"periodic\" or \"absorbing\", got \"$b\"")
    return b
end

"""
    absorbing_edges(u, m, p, sc, L, n; dims = 1)

The [`AbsorbingEdges`](@ref) of a domain of length `L` with `n` points per side
in `dims` dimensions, damping towards the steady state `u`; `nothing` if
`simulate_field.boundary` is `"periodic"`. `edge_width` is the width of the
strips, in the units of x; `"auto"` is 5 times the longest kernel scale (a
tenth of the domain for a model without kernels).
"""
function absorbing_edges(
    u::AbstractVector, m::Model, p::Parameters, sc::AbstractDict, L, n; dims=1
)
    field_boundary(sc) == "periodic" && return nothing
    h, w = L / n, get(sc, "edge_width", "auto")
    w isa Number ||
        w == "auto" ||
        error("simulate_field.edge_width must be a length or \"auto\", got \"$w\"")
    w isa Number && w <= 0 && error("simulate_field.edge_width must be above 0, got $w")
    σ = isempty(m.inputs) ? 0.0 : maximum(_scales(m, p))
    width = w isa Number ? Float64(w) : max(5σ, isempty(m.inputs) ? L / 10 : 0.0)
    points = max(2, ceil(Int, width / h - 1e-9))
    # activity at one edge reaches the other through the kernels as exp(-2 width / σ)
    points * h < 3σ &&
        @warn "edge_width = $(round(points * h, sigdigits = 3)) is short for the longest kernel scale ($σ): waves are partly reflected, and the two edges still feel each other. Use at least $(3σ)"
    depth(i) =
        if i <= points
            (points + 1 - i) / points
        elseif i > points + n
            (i - points - n) / points
        else
            0.0
        end
    χ1 = [sin(π / 2 * depth(i))^2 for i in 1:(n + 2points)]
    in1 = (points + 1):(points + n)
    keep, inside = if dims == 1
        1 .- χ1, collect(in1)
    else
        vec([(1 - a) * (1 - b) for a in χ1, b in χ1]),
        vec(LinearIndices((n + 2points, n + 2points))[in1, in1])
    end
    nv = n_variables(m)
    rate = maximum(abs, eigvals(field_matrix(u, m, p, 0.0)[1:nv, 1:nv]))
    return AbsorbingEdges(
        points, points * h, keep, rate .* (1 .- keep), collect(Float64, u), inside
    )
end

# damp the derivatives `du` of the grid variables in the strips
absorb!(du, y, ::Nothing) = du
function absorb!(du, y, e::AbsorbingEdges)
    N = length(e.keep)
    @inbounds for (i, rest) in enumerate(e.rest)
        o = (i - 1) * N
        @simd for x in 1:N
            du[o + x] = e.keep[x] * du[o + x] - e.pull[x] * (y[o + x] - rest)
        end
    end
    return du
end

# The domain of length L with n points per side, with the strips: (length, points)
enlarged(::Nothing, L, n) = (L, n)
enlarged(e::AbsorbingEdges, L, n) = (L + 2e.width, n + 2e.points)

# Positions in the enlarged domain, measured from the start of the domain itself
domain_positions(::Nothing, axis) = axis.x
domain_positions(e::AbsorbingEdges, axis) = axis.x .- e.width

# A field on the domain, continued by zero into the strips
in_strips(::Nothing, field) = field
function in_strips(e::AbsorbingEdges, field)
    out = zeros(length(e.keep))
    out[e.inside] .= field
    return out
end

# Indices of `slots` (numbers of variables) at the points of the domain, in a state on N
# points
function domain_indices(::Nothing, slots, N)
    return reduce(vcat, [((s - 1) * N + 1):(s * N) for s in slots])
end
function domain_indices(e::AbsorbingEdges, slots, N)
    return reduce(vcat, [(s - 1) * N .+ e.inside for s in slots])
end

"""
    add_open_mode!(y, F, e::AbsorbingEdges, x, v, k, a)

Add `a·Re(v e^{ikx})` to the model variables in the state `y`, fading out in the
strips; `x` is the position of every point of the enlarged grid. The start of a
run with `perturb = "eigenvector"` and absorbing edges.
"""
function add_open_mode!(y, F, e::AbsorbingEdges, x, v, k::Real, a)
    N = length(e.keep)
    for i in eachindex(e.rest)
        y[((i - 1) * N + 1):(i * N)] .+= a .* e.keep .* real.(v[i] .* cis.(k .* x))
    end
    return equilibrate_delays!(y, F)
end

boundary_name(e) = isnothing(e) ? "periodic" : "absorbing"

function describe_edges(e, side)
    isnothing(e) && return nothing
    @printf(
        "Absorbing edges: outside each edge a strip of width %.4g (%d points%s, not shown) damps activity to the steady state\n",
        e.width,
        e.points,
        side
    )
end
