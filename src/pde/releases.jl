# releases.jl
# Putting more of a variable somewhere on the grid of a PDE model during a
# run: animals let go, a chemical added, a patch infected.

"""
    Release(variable, at, t; radius = 0, amount = nothing, value = nothing, name = "")

At time `t`, change `variable` within `radius` of the place `at` (a number in
1D, `[x, y]` in 2D). `amount` adds that much in total, spread evenly (its
integral over the domain rises by `amount`); `value` sets the variable there
to `value`. With a small radius it is the single grid point nearest to `at`.
"""
struct Release
    variable::Symbol
    at::Vector{Float64}
    t::Float64
    radius::Float64
    amount::Union{Nothing,Float64}
    value::Union{Nothing,Float64}
    name::String
end

function Release(variable, at, t; radius=0.0, amount=nothing, value=nothing, name="")
    isnothing(amount) == isnothing(value) &&
        error("A release needs an amount (to add) or a value (to set), not both")
    return Release(
        Symbol(variable), at isa Number ? [at] : collect(at), t, radius, amount, value, name
    )
end

# One [[simulate_space.releases]] table of a parameter file
function Release(d::AbstractDict)
    known = ("variable", "at", "t", "radius", "amount", "value", "name")
    for k in keys(d)
        k in known ||
            error("Unknown setting '$k' of a release. Known: $(join(known, ", "))")
    end
    for k in ("variable", "at", "t")
        haskey(d, k) || error("A release needs `$k`")
    end
    return Release(
        d["variable"],
        d["at"],
        d["t"];
        radius=get(d, "radius", 0.0),
        amount=get(d, "amount", nothing),
        value=get(d, "value", nothing),
        name=get(d, "name", ""),
    )
end

"""
    point_sizes(G, p)

The length (1D) or area (2D) that each grid point stands for, so that
`sum(point_sizes(G, p) .* v)` is the integral of `v` over the domain.
"""
function point_sizes(G::GridModel, p::Parameters)
    g, L = G.grid, domain_length(G.model, p)
    is_masked(g) && return fill((L * g.L / g.n_side)^2, g.n_points)
    n = g.n_side
    side = if g.boundary == :periodic
        fill(L / n, n)
    else
        fill(L / (g.boundary == :neumann ? n - 1 : n + 1), n)
    end
    if g.boundary == :neumann
        side[[1, end]] ./= 2
    end
    return g.dims == 1 ? side : kron(side, side)
end

"Grid points that a release changes: those within its radius, or else the nearest one."
function release_points(r::Release, G::GridModel, p::Parameters)
    dims = G.grid.dims
    length(r.at) == dims || error("Release $(r.name): `at` needs $dims coordinate(s)")
    coords = grid_coordinates(G, p)
    distance = if dims == 1
        abs.(coords .- r.at[1])
    else
        hypot.(coords[1] .- r.at[1], coords[2] .- r.at[2])
    end
    inside = findall(<=(r.radius), distance)
    isempty(inside) || return inside
    nearest = argmin(distance)
    spacing = domain_length(G.model, p) / G.grid.n_side
    distance[nearest] <= 3 * spacing || error(
        "Release $(r.name) at $(r.at) is outside the domain: the nearest grid point is $(round(distance[nearest], sigdigits = 3)) away",
    )
    return [nearest]
end

function release!(U::AbstractVector, r::Release, G::GridModel, p::Parameters)
    points = release_points(r, G, p)
    v = grid_values(G, U, r.variable)
    if isnothing(r.amount)
        v[points] .= r.value
    else
        v[points] .+= r.amount / sum(point_sizes(G, p)[points])
    end
    return U
end

# A callback that carries out the releases when their time comes, and those times
function release_callback(releases, G::GridModel)
    times = sort(unique([r.t for r in releases]))
    due(U, t, integrator) = t in times
    function let_go!(integrator)
        for r in releases
            r.t == integrator.t && release!(integrator.u, r, G, integrator.p)
        end
    end
    return ODE.DiscreteCallback(due, let_go!; save_positions=(false, false)), times
end

"""
    SpaceRunSettings

Settings of a PDE simulation from the `[simulate_space]` section of the
parameter file: `t_start = 0`, `releases` (a list of [`Release`](@ref)s),
`gif = false`, `gif_frames = 150`, `gif_fps = 15`, `show` (the variables to
draw, default the first two of `record`) and `colors` (a colour gradient for
each of them).
"""
Base.@kwdef struct SpaceRunSettings
    t_start::Float64 = 0.0
    releases::Vector{Release} = Release[]
    gif::Bool = false
    gif_frames::Int = 150
    gif_fps::Int = 15
    show::Vector{Symbol} = Symbol[]
    colors::Vector{Symbol} = Symbol[]
end

"Settings that `[simulate_space]` accepts for a PDE model."
const PDE_SIM_KEYS = (
    "t_end",
    "save_every",
    "which_state",
    "initial",
    "perturb",
    "amplitude",
    "seed",
    "mode",
    String.(fieldnames(SpaceRunSettings))...,
)

# [simulate_space] for a model that reads the settings `known`; `others` are those that only
# `other_kind` of model reads. A parameter file may hold both, for use with several models:
# what this model does not read is left out. Typed for this run, it is an error, as is a
# setting that no model has.
function space_sim_section(cfg::AbstractDict, known, others, other_kind)
    s = _section(cfg, "simulate_space")
    unknown = setdiff(keys(s), known, others)
    isempty(unknown) || error(
        "Unknown [simulate_space] setting(s): $(join(sort(collect(unknown)), ", ")). Known: $(join(known, ", "))",
    )
    name = cfg["_model"].name
    for k in setdiff(keys(s), known)
        any(startswith("simulate_space.$k="), cfg["_overrides"]) &&
            error("$k is a setting for $other_kind, which model \"$name\" is not")
    end
    return filter(((k, _),) -> k in known, s)
end

# The settings of a PDE simulation that are not in SpaceRunSettings: those of [simulate],
# replaced by the ones in [simulate_space]
function pde_sim_settings(cfg::AbstractDict)
    return merge(
        _section(cfg, "simulate"),
        space_sim_section(cfg, PDE_SIM_KEYS, FIELD_SIM_KEYS, "a neural field"),
    )
end

function space_run_settings(cfg::AbstractDict)
    s = space_sim_section(cfg, PDE_SIM_KEYS, FIELD_SIM_KEYS, "a neural field")
    symbols(x) = Symbol[Symbol(v) for v in (x isa AbstractVector ? x : [x])]
    d = SpaceRunSettings()
    return SpaceRunSettings(;
        t_start=get(s, "t_start", d.t_start),
        releases=Release.(get(s, "releases", [])),
        gif=get(s, "gif", d.gif),
        gif_frames=get(s, "gif_frames", d.gif_frames),
        gif_fps=get(s, "gif_fps", d.gif_fps),
        show=symbols(get(s, "show", d.show)),
        colors=symbols(get(s, "colors", d.colors)),
    )
end
