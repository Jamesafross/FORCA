# space_continuation.jl
# Continuation and simulation of PDE models on their grid.
#
#   explore_space: homogeneous branches in param1 → Turing (branch) points
#   detected by BifurcationKit → branches of patterned states from each of
#   them (automatic branch switching), with stability of every state.
#   simulate_space: the method-of-lines system in time, from a kicked
#   homogeneous state, with the same settings file.

"""
    SpaceSettings

Settings for PDE models from the `space` section of the settings file:
`points`, `boundary` and `dimensions` (override the model file), `max_patterns = 4`
(pattern branches followed from Turing points), `max_steps_pattern = 400`
and `ds_pattern = 0.01` (their continuation), `nev = 12` (eigenvalues
tracked along branches).
"""
Base.@kwdef struct SpaceSettings
    points::Union{Nothing,Int} = nothing
    boundary::Union{Nothing,String} = nothing
    dimensions::Union{Nothing,Int} = nothing
    max_patterns::Int = 4
    max_steps_pattern::Int = 400
    ds_pattern::Float64 = 0.01
    nev::Int = 12
end

function space_settings(cfg::AbstractDict)
    s = _section(cfg, "space")
    kw = Dict{Symbol,Any}()
    for k in ("points", "dimensions", "max_patterns", "max_steps_pattern", "nev")
        if haskey(s, k)
            kw[Symbol(k)] = Int(s[k])
        end
    end
    if haskey(s, "boundary")
        kw[:boundary] = String(s["boundary"])
    end
    if haskey(s, "ds_pattern")
        kw[:ds_pattern] = Float64(s["ds_pattern"])
    end
    return SpaceSettings(; kw...)
end

"Mean, maximum and minimum of the first record variable over the grid."
function grid_recorder(G::GridModel)
    r = G.model.record[1]
    i = variable_index(G.model, r)
    kmean, kmax, kmin = Symbol(r, "_mean"), Symbol(r, "_max"), Symbol(r, "_min")
    return function (U, p; k...)
        v = grid_values(G, U, i)
        return NamedTuple{(kmean, kmax, kmin)}((sum(v) / length(v), maximum(v), minimum(v)))
    end
end

"""
    grid_bifurcation_problem(G, U0, p, name)

BifurcationKit problem for the PDE on its grid (sparse exact Jacobian). For
a spatially extended DDE the steady states are the same; their stability
comes from the eigenvalue solver set in the continuation options.
"""
function grid_bifurcation_problem(G::GridModel, U0::AbstractVector, p::Parameters, name)
    m = G.model
    lens = param_lens(m, name)
    F!(dU, U, q) = grid_rhs!(dU, U, G, q)
    return BifurcationProblem(
        F!,
        U0,
        p,
        lens;
        J=(U, q) -> grid_jacobian(U, G, q),
        record_from_solution=grid_recorder(G),
        inplace=true,
    )
end

function _grid_opts(G::GridModel, prange, s::ContinuationSettings, sp::SpaceSettings)
    nev = min(sp.nev, n_unknowns(G))
    o = ContinuationPar(;
        p_min=prange[1],
        p_max=prange[2],
        ds=clamp(s.ds, s.dsmin, s.dsmax),
        dsmin=s.dsmin,
        dsmax=s.dsmax,
        max_steps=s.max_steps,
        detect_bifurcation=3,
        n_inversion=8,
        nev=nev,
        tol_stability=1e-8,
        # the default 1e-12 is below the round-off of the Laplacian on fine grids
        newton_options=NewtonPar(; tol=1e-10),
    )
    if has_delays(G.model)
        eig = DelayEig(
            (U, q) -> grid_delay_system(U, G, q),
            DelaySpectrumSettings(; n_nodes=min(s.delay_nodes, 16), n_polish=nev + 4),
        )
        o = with_eigsolver(o, eig)
    end
    return o
end

"""
    explore_space(m, p; param1, range1, settings, space, steady)

Continuation of PDE model `m` on its grid: every homogeneous steady state
is continued in `param1` over `range1`; the Turing bifurcations along them
(branch points where a patterned state appears) are detected, and the
branches of patterns that start there are followed (up to
`space.max_patterns`). Returns a NamedTuple with the grid model `G`, the
`homogeneous` branches, the `patterns` (each with the point it starts
from) and the `turing_points`. The branches start at the value of `param1` in `p`, or at the
nearest end of `range1` if that lies outside.
"""
function explore_space(
    m::Model,
    p::Parameters;
    param1,
    range1,
    settings=ContinuationSettings(),
    space=SpaceSettings(),
    steady=SteadyStateSettings(),
)
    G = grid_model(
        m,
        space_grid(
            m, p; points=space.points, boundary=space.boundary, dimensions=space.dimensions
        ),
    )
    _warn_coarse_advection(G, p)
    s1 = Symbol(param1)
    opts = _grid_opts(G, range1, settings, space)
    # a branch has to start inside the range
    v0 = Float64(getproperty(p, s1))
    start = clamp(v0, extrema(range1)...)
    if start != v0
        @info "$s1 = $v0 is outside its range $(range1): the branches start at $s1 = $start"
        p = set_param(p, s1, start)
    end
    homog = Any[]
    for U0 in grid_steady_states(G, p; settings=steady)
        br = _try("homogeneous branch") do
            return continuation(
                grid_bifurcation_problem(G, U0, p, s1),
                PALC(),
                opts;
                bothside=Val(true),
                normC=norminf,
                callback_newton=NewtonContracts(; rate=settings.newton_rate),
                verbosity=settings.verbosity,
            )
        end
        isnothing(br) || push!(homog, br)
    end
    patterns = Any[]
    turing = Any[]
    popts = ContinuationPar(
        opts;
        ds=min(space.ds_pattern, settings.dsmax),
        max_steps=space.max_steps_pattern,
        n_inversion=6,
    )
    for br in homog, (i, sp) in pairs(br.specialpoint)
        sp.type in (:bp, :nd) || continue
        push!(turing, (type=sp.type, param=sp.param))
        (sp.type == :bp && length(patterns) < space.max_patterns) || continue
        pb = _try("pattern branch from $s1 = $(sp.param)") do
            return continuation(
                br,
                i,
                popts;
                δp=0.005,
                ampfactor=1.0,
                normC=norminf,
                callback_newton=NewtonContracts(; rate=settings.newton_rate),
                verbosity=settings.verbosity,
                bothside=Val(true),
            )
        end
        isnothing(pb) || push!(patterns, (from=sp, branch=pb))
    end
    any(t -> t.type == :nd, turing) &&
        !has_advection(m) &&
        @info "Some Turing points are double (periodic or 2D domains have pairs of modes): their patterns are not followed. Use boundary = \"neumann\" in 1D to follow them."
    return (;
        model=m,
        G,
        params=p,
        param1=s1,
        range1,
        homogeneous=homog,
        patterns,
        turing_points=turing,
    )
end

"""
    summarize_space(res; io = stdout)

Plain-text summary of [`explore_space`](@ref): Turing points on the
homogeneous branches and the pattern branches followed from them.
"""
function summarize_space(res; io=stdout)
    s1 = res.param1
    G = res.G
    println(
        io,
        "Grid: $(G.grid.dims)D, $(G.grid.n_side) points per side, $(G.grid.boundary) boundary, ",
        "$(n_unknowns(G)) unknowns",
    )
    println(
        io,
        "== Steady-state branches (homogeneous unless the boundary is Dirichlet",
        has_advection(G.model) ? ", or a wall stops the flow): " : "): ",
        length(res.homogeneous),
    )
    for (b, br) in enumerate(res.homogeneous), sp in br.specialpoint
        sp.type in (:fold, :hopf, :bp, :nd) || continue
        # a new branch need not be a Turing pattern from a state that is not uniform, and
        # never is one with advection
        name = if sp.type in (:bp, :nd)
            (
                if G.grid.boundary == :dirichlet || has_advection(G.model)
                    "branch point"
                else
                    "Turing (pattern) point"
                end
            ) * (sp.type == :nd ? ", double" : "")
        elseif sp.type == :hopf
            "Hopf"
        else
            "fold"
        end
        println(io, "  branch $b: $name at $s1 = $(round(sp.param, sigdigits = 6))")
    end
    has_advection(G.model) &&
        G.grid.boundary == :periodic &&
        println(
            io,
            "  Patterns move in a model with advection, so they start at Hopf points. Follow one with forca continue wave (1D).",
        )
    println(io, "== Pattern branches: ", length(res.patterns))
    for (i, pt) in enumerate(res.patterns)
        br = pt.branch
        r = Symbol(G.model.record[1], "_max")
        println(
            io,
            "  pattern $i from $s1 = $(round(pt.from.param, sigdigits = 6)): $(length(br.param)) points, ",
            "$s1 ∈ [$(round(minimum(br.param), sigdigits = 4)), $(round(maximum(br.param), sigdigits = 4))], ",
            "stable at $(count(br.stable)) of them",
        )
        shown = Float64[]
        for sp in br.specialpoint
            sp.type in (:fold, :hopf, :bp) || continue
            # the branch passes through its own starting point twice (both sides): skip it
            abs(sp.param - pt.from.param) < 1e-4 * (1 + abs(sp.param)) && continue
            any(x -> abs(x - sp.param) < 1e-4 * (1 + abs(x)), shown) && continue
            push!(shown, sp.param)
            println(
                io,
                "      $(sp.type == :bp ? "branch point (secondary pattern)" : string(sp.type)) at $s1 = $(round(sp.param, sigdigits = 6))",
            )
        end
    end
end

"""
    save_space_continuation(res, dir)

Write `branches.csv` (kind, branch, param, mean / max / min of the first
record variable, stable), `special_points.csv` and `patterns.csv` (the
profile of every variable at the end of each pattern branch).
"""
function save_space_continuation(res, dir)
    G, m = res.G, res.model
    r = m.record[1]
    cols = (Symbol(r, "_mean"), Symbol(r, "_max"), Symbol(r, "_min"))
    kinds = (
        ("homogeneous", res.homogeneous), ("pattern", [pt.branch for pt in res.patterns])
    )
    write_csv(
        joinpath(dir, "branches.csv"),
        ["kind", "branch", res.param1, cols..., "stable"],
        (
            (kind, b, br.param[i], (getproperty(br, c)[i] for c in cols)..., br.stable[i])
            for (kind, brs) in kinds for (b, br) in enumerate(brs) for
            i in eachindex(br.param)
        ),
    )
    write_csv(
        joinpath(dir, "special_points.csv"),
        ["kind", "branch", "type", res.param1],
        (
            (kind, b, sp.type, sp.param) for (kind, brs) in kinds for
            (b, br) in enumerate(brs) for
            sp in br.specialpoint if sp.type in (:fold, :hopf, :bp, :nd)
        ),
    )
    ends = [pt.branch.sol[end] for pt in res.patterns]
    places = [grid_coordinates(G, set_param(res.params, res.param1, s.p)) for s in ends]
    write_csv(
        joinpath(dir, "patterns.csv"),
        ["pattern", res.param1, _axes(G)..., variable_names(m)...],
        (
            (i, s.p, _place(G, places[i], x)..., _values_at(G, s.x, x)...) for
            (i, s) in enumerate(ends) for x in 1:G.grid.n_points
        ),
    )
    return dir
end

# Columns of a table with a row for every grid point: the names of the axes, where the point
# `x` is, and the variables there
_axes(G::GridModel) = G.grid.dims == 1 ? ["x"] : ["x", "y"]
function _place(G::GridModel, coords, x)
    return G.grid.dims == 1 ? (coords[x],) : (coords[1][x], coords[2][x])
end
function _values_at(G::GridModel, U::AbstractVector, x)
    return (U[(v - 1) * G.grid.n_points + x] for v in 1:G.n)
end

"""
    run_space_continuation(cfg)

`make continue` for a PDE model: [`explore_space`](@ref) with the
`continuation` (`param1`, `range1`) and `space` sections; saves
summary.txt, results.json ([`save_results`](@ref)), the CSV files and (with Plots)
patterns.png in results/<name>/continuation/.
"""
function run_space_continuation(cfg::AbstractDict)
    m, p = cfg["_model"], model_params(cfg)
    e = _section(cfg, "continuation")
    haskey(e, "param1") || error("continuation needs param1 and range1")
    res = explore_space(
        m,
        p;
        param1=e["param1"],
        range1=Tuple(Float64.(e["range1"])),
        settings=continuation_settings(cfg),
        space=space_settings(cfg),
        steady=steady_state_settings(cfg),
    )
    dir = results_dir(cfg, "continuation")
    summarize_space(res)
    open(io -> summarize_space(res; io), joinpath(dir, "summary.txt"), "w")
    save_space_continuation(res, dir)
    ylims = get(_section(cfg, "diagram"), "ylims", nothing)
    look = (; ylims, colors=diagram_colors(cfg))
    save_plot(:space_atlas, (; res..., look...), joinpath(dir, "patterns.png"))
    println()
    _save_results_file(res, dir)
    return res
end

# --------------------------------------------------------------------------
# Simulation

# The homogeneous steady state chosen by `which_state`, and the grid state to
# start from: that state, bent to the boundary values if they are fixed, or to the walls that
# stop the flow in a model with advection
function _steady_grid_start(G::GridModel, m, p::Parameters, sc::AbstractDict, steady)
    states = find_steady_states(m, p; settings=steady)
    isempty(states) && error("No homogeneous steady state for these parameters")
    g = G.grid
    bent = g.boundary == :dirichlet || (has_advection(m) && g.boundary != :periodic)
    probes = if isempty(no_wavenumbers(m, g))
        fs = FieldSettings(grid_modes(g, domain_length(m, p)))
        [field_probe(u, m, p, fs) for u in states]
    else
        println("Without space:")
        [mass_probe(u, m, p) for u in states]
    end
    describe_states(m, states, probes)
    i = pick_state(states, probes, get(sc, "which_state", 1))
    u = states[i]
    println("Using steady state $i")
    U0 = homogeneous_grid_state(G, u)
    if bent
        # the homogeneous state is not steady at the boundary: start from the steady profile
        U1, ok = grid_newton(G, p, U0)
        if ok
            (U0=U1; println("Starting from the steady profile between the walls"))
        else
            @warn "No steady profile found near the homogeneous state; starting from the homogeneous state"
        end
    end
    return u, U0
end

"""
    simulate_space(m, p, sc; space = SpaceSettings(), steady = SteadyStateSettings(), run = SpaceRunSettings())

Simulate PDE model `m` on its grid from a homogeneous steady state (chosen
by `which_state`) kicked by `perturb`: `"random"` (default; every grid
value moved by amplitude × N(0, 1) × (1 + |value|)), `"cos"` (the Neumann
or periodic mode number `mode`), or `"none"`. With `initial` (a list of
numbers or a table, as for the point model) it starts from those values at
every grid point instead, and `perturb` defaults to `"none"`. The
[`Release`](@ref)s of `run` add to a variable on the way. Integrates from `run.t_start` to
`t_end` with Tsit5 (or DelayDiffEq's method of steps for a DDE, with the steady state as
history). Returns a NamedTuple with the solution `sol`, grid model `G`, steady state `u` and
the coordinates.
"""
function simulate_space(
    m::Model,
    p::Parameters,
    sc::AbstractDict;
    space=SpaceSettings(),
    steady=SteadyStateSettings(),
    run=SpaceRunSettings(),
)
    G = grid_model(
        m,
        space_grid(
            m, p; points=space.points, boundary=space.boundary, dimensions=space.dimensions
        ),
    )
    _warn_coarse_advection(G, p)
    given = initial_setting(sc) != "steady_state"
    if given
        u = initial_state(m, p, sc)
        U0 = homogeneous_grid_state(G, u)
        println(
            "Starting from ",
            join(
                ("$n = $(round(x, sigdigits = 4))" for (n, x) in zip(variable_names(m), u)),
                ", ",
            ),
            " at every point",
        )
    else
        u, U0 = _steady_grid_start(G, m, p, sc, steady)
    end
    Uss = copy(U0)
    _perturb_grid!(U0, G, sc; default=given ? "none" : "random")
    t_start, t_end = run.t_start, Float64(get(sc, "t_end", 200.0))
    t_end > t_start || error("t_end ($t_end) must be after t_start ($t_start)")
    _describe_space_grid(G.grid, domain_length(m, p))
    releases = sort(run.releases; by=r -> r.t)
    for r in releases
        t_start <= r.t <= t_end || error(
            "Release $(r.name) at t = $(r.t) is outside the run, t = $t_start to $t_end"
        )
        # a place outside the domain is an error now, not half way
        release_points(r, G, p)
        r.t == t_start && release!(U0, r, G, p)
    end
    letting_go, tstops = release_callback(filter(r -> r.t > t_start, releases), G)
    label = t_start == 0 ? "t =" : "time since the start:"
    sol = with_progress(label, t_end - t_start) do bar
        options = (;
            saveat=Float64(get(sc, "save_every", 0.5)),
            tstops,
            callback=ODE.CallbackSet(letting_go, progress_callback(bar, t_start)),
            abstol=1e-8,
            reltol=1e-6,
        )
        return _integrate_grid(G, p, U0, Uss, (t_start, t_end); options...)
    end
    return (; model=m, G, sol, u, params=p, coords=grid_coordinates(G, p))
end

# Perturb the start of a PDE run as the settings `perturb`, `amplitude`, `seed` and `mode` say
function _perturb_grid!(U0::AbstractVector, G::GridModel, sc::AbstractDict; default)
    g = G.grid
    kind, amplitude, seed = perturb_settings(sc; default)
    if kind == "random"
        rng = Random.MersenneTwister(seed)
        U0 .+= amplitude .* randn(rng, length(U0)) .* (1 .+ abs.(U0))
    elseif kind == "cos"
        is_masked(g) && error(
            "perturb = \"cos\" needs a 1D domain or a square; use \"random\" on a map-shaped domain",
        )
        j = Int(get(sc, "mode", 1))
        shape = g.boundary == :periodic ? cos.(2π * j .* g.x) : cos.(π * j .* g.x)
        for v in 1:G.n
            @views U0[_blk(G, v)] .*= 1 .+ amplitude .* shape
        end
    elseif kind != "none"
        error(
            "perturb must be \"random\", \"cos\" or \"none\" for a PDE simulation, got \"$kind\"",
        )
    end
    return keep_positive!(U0, G.model, g.n_points)
end

function _describe_space_grid(g::SpaceGrid, L)
    if isnothing(g.region)
        @printf(
            "Grid: %dD, %d points per side, %s boundary, L = %.4g\n",
            g.dims,
            g.n_side,
            g.boundary,
            L
        )
    else
        @printf(
            "Grid: %s, %d cells of side %.4g, %s boundary\n",
            basename(g.region.file),
            g.n_points,
            L / g.n_side,
            g.boundary
        )
    end
end

# The grid model in time from U0, with Tsit5; for a model with delays the state was `past`
# before the start
function _integrate_grid(
    G::GridModel, p::Parameters, U0::AbstractVector, past, span; options...
)
    if !has_delays(G.model)
        f!(dU, U, q, t) = grid_rhs!(dU, U, G, q)
        return ODE.solve(ODE.ODEProblem(f!, U0, span, p), ODE.Tsit5(); options...)
    end
    τs = delay_values(G.model, p)
    history(q, t; idxs=nothing) = isnothing(idxs) ? past : past[idxs]
    function fdde!(dU, U, h, q, t)
        return grid_rhs!(dU, U, G, q; lagged=[τ == 0 ? U : h(q, t - τ) for τ in τs])
    end
    problem = DDE.DDEProblem(fdde!, U0, history, span, p; constant_lags=filter(>(0), τs))
    return DDE.solve(problem, DDE.MethodOfSteps(ODE.Tsit5()); options...)
end

"""
    run_space_simulation(cfg)

`make sim MODE=space`: simulate a model in space. The model file decides how: a model with a
`space` section is a PDE ([`run_pde_simulation`](@ref)), one with a `field` section a neural
field ([`run_field_simulation`](@ref)).
"""
function run_space_simulation(cfg::AbstractDict)
    m = cfg["_model"]
    is_pde(m) && return run_pde_simulation(cfg)
    isempty(m.inputs) &&
        isempty(m.diffusion) &&
        error(
            "Model \"$(m.name)\" has no space: give its model file a `space` section (a PDE) or a `field` section (a neural field), or simulate it at a point with make sim",
        )
    return run_field_simulation(cfg)
end

"""
    run_pde_simulation(cfg)

Simulate a PDE model with `parameters`, `space` and `simulate_space` (length of the run,
start, releases, colours, GIF: [`SpaceRunSettings`](@ref)). Settings that
`simulate_space` leaves out are taken from `simulate`. Prints how the run ended and saves the final
profile (final.csv), the space–time data of the first record variable (1D:
spacetime.csv) and, with Plots, a figure in results/<name>/simulate_space/
(and pattern.gif, the run as an animation, with `gif = true`).
"""
function run_pde_simulation(cfg::AbstractDict)
    m, p = cfg["_model"], model_params(cfg)
    sc = pde_sim_settings(cfg)
    run = space_run_settings(cfg)
    drawn = isempty(run.show) ? m.record[1:min(2, end)] : run.show
    # a wrong name is an error now, not after the run
    foreach(v -> variable_index(m, v), drawn)
    res = simulate_space(
        m, p, sc; space=space_settings(cfg), steady=steady_state_settings(cfg), run
    )
    G, sol = res.G, res.sol
    r = variable_index(m, m.record[1])
    fin = collect(grid_values(G, sol.u[end], r))
    spread = maximum(fin) - minimum(fin)
    prev = collect(grid_values(G, sol.u[max(1, end - 10)], r))
    change = maximum(abs.(fin .- prev))
    nt = length(sol.u)
    means = [sum(grid_values(G, y, r)) / length(fin) for y in sol.u[max(1, nt - nt ÷ 5):nt]]
    swing = maximum(means) - minimum(means)
    # still going up or down: not (yet) a full swing
    one_way = issorted(means) || issorted(means; rev=true)
    level = 1 + maximum(abs, fin)
    label = if max(spread, change) < 1e-6 * level
        "homogeneous steady state"
    elseif change < 1e-4 * max(spread, 1e-12)
        (spread < 1e-6 * level ? "homogeneous steady state" : "static pattern")
    elseif swing > 1e-2 * (1 + abs(means[end])) && !one_way
        "oscillating in time"
    else
        "moving or still evolving pattern"
    end
    @printf(
        "End state: %s, %s ∈ [%.4g, %.4g]\n", label, m.record[1], minimum(fin), maximum(fin)
    )
    dir = results_dir(cfg, "simulate_space")
    write_csv(
        joinpath(dir, "final.csv"),
        [_axes(G); variable_names(m)],
        (
            (_place(G, res.coords, x)..., _values_at(G, sol.u[end], x)...) for
            x in 1:G.grid.n_points
        ),
    )
    G.grid.dims == 1 && write_csv(
        joinpath(dir, "spacetime.csv"),
        ["t\\x"; sig.(res.coords, 6)],
        ([sig(sol.t[i], 6); sig.(grid_values(G, sol.u[i], r), 8)] for i in 1:nt),
    )
    look = (; res, vars=drawn, colors=run.colors)
    save_plot(:space_sim, look, joinpath(dir, "pattern.png"))
    run.gif && save_plot(
        :space_gif,
        (; look..., frames=run.gif_frames, fps=run.gif_fps),
        joinpath(dir, "pattern.gif"),
    )
    println("Saved results in ", dir)
    return res
end
