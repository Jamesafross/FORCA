# simulate_sheet.jl
# Run a field simulation on the sheet, and record the frames and the time courses.

"""
    choose_sheet(u, m, p, fs, sc)

Side length L, points per side n and target mode number j. L fits
`n_wavelengths` of the target wavenumber, as on the ring. `n_x = "auto"`
chooses n by [`automatic_sheet_points`](@ref).
"""
function choose_sheet(
    u::AbstractVector, m::Model, p::Parameters, fs::FieldSettings, sc::AbstractDict
)
    nx, ktarget = get(sc, "n_x", "auto"), get(sc, "k", "critical")
    nw, L = Float64(get(sc, "n_wavelengths", 6)), Float64(get(sc, "domain_length", 0.0))
    growth = real.(dispersion(u, m, p, fs))
    kc = ktarget isa Number ? Float64(ktarget) : fs.ks[argmax(growth)]
    if !(L > 0)
        L = kc > 0 ? nw * 2π / kc : nw * 2π * maximum(_scales(m, p))
    end
    n = nx isa Number ? Int(nx) : automatic_sheet_points(fs, growth, kc, L)
    jmax = n ÷ 2 - 1
    j = clamp(round(Int, kc * L / 2π), 0, jmax)
    if !(ktarget isa Number) && Float64(get(sc, "domain_length", 0.0)) > 0
        j =
            argmax(
                real.(dispersion(u, m, p, FieldSettings([2π * i / L for i in 0:jmax])))
            ) - 1
    end
    return L, n, j
end

"""
    choose_directions(u, m, p, ks; tol = 0.01, tol_other = 0.05, candidates = (0, 6, 8, 12, 16, 24))

The fitted waves (0) or, if they are not good enough, the fewest plane-wave directions for
which the simulated growth rates agree with the exact dispersion relation at the wavenumbers
`ks`. Differences are relative to the largest growth rate: at most `tol` at the fastest
mode, and at most `tol_other` wherever else either of the two is growing. Returns
`(directions, largest difference)`.
"""
function choose_directions(
    u::AbstractVector,
    m::Model,
    p::Parameters,
    ks::AbstractVector;
    tol=0.01,
    tol_other=0.05,
    candidates=(0, 6, 8, 12, 16, 24),
)
    delayed_sheet(m, p) || return 1, 0.0
    exact = real.(dispersion(u, m, p, FieldSettings(ks)))
    top = argmax(exact)
    err = Inf
    for d in candidates
        approx = [
            maximum(real, eigvals(field_matrix(u, m, p, k; directions=d))) for k in ks
        ]
        matters = [i == top || exact[i] > 0 || approx[i] > 0 for i in eachindex(ks)]
        differences = abs.(approx .- exact) ./ max(abs(exact[top]), 1e-12)
        err = maximum(differences[matters])
        differences[top] <= tol && err <= tol_other && return d, err
    end
    return last(candidates), err
end

"""
    SheetRun

A finished simulation of a neural field in 2D. `sol.t` and `sol.u` are
the saved frames (first the start, then the end of the run): each frame is an `N` × (record
variables) Float32 matrix. `trace` holds `t`, the spatial `mean`, `low` and `high` of the
first record variable and `mode`, the size of the target wavenumber, for the whole run. The
remaining fields are those of a run on the ring ([`simulate_space`](@ref)).
"""
struct SheetRun{S,T,R}
    model::Model
    sol::S
    trace::T
    g::SheetGrid
    u::Vector{Float64}
    j::Int
    k::Float64
    λ::ComplexF64
    kind::String
    amplitude::Float64
    F::R
end

"""
Position of `variable` (default: the first) among the saved record variables of a 2D run.
"""
function record_slot(res::SheetRun, variable=nothing)
    isnothing(variable) && return 1
    i = findfirst(==(Symbol(variable)), res.model.record)
    isnothing(i) && error(
        "Only the record variables $(join(res.model.record, ", ")) are kept in 2D, not $variable",
    )
    return i
end

"Frames a 2D simulation keeps unless `save_from` or `t_plot` says otherwise."
const SHEET_FRAMES = 1000

"""
    simulate_sheet(m, p, fs, sc; state, steady, verbose)

Simulate the neural field on a periodic square. Called by
[`simulate_space`](@ref) when `field.dimension = 2`, with the same settings;
the default perturbation is `"random"` noise, because `"eigenvector"` and
`"cos"` give stripes that stay exactly uniform along y. Extra settings:
`directions` (default `"auto"`, [`choose_directions`](@ref)), `reltol`, and `delays`:
`"history"` sums the conduction delays over the stored past and `"waves"` is faster
([`SheetStepper`](@ref)); `"auto"` is `"history"` unless `directions` is a number, the start
is an eigenvector or the model has diffusion. With `boundary = "absorbing"` activity leaves
at the edges ([`absorbing_edges`](@ref)). Frames are kept from `save_from` on; by default
the last $SHEET_FRAMES, or the last `t_plot` time units if that is longer. Returns a
[`SheetRun`](@ref).

`monitor = (; every, frames, stop)` watches the run instead: only `frames`
evenly spaced frames of the last `every` time units are kept, and
`stop(run)` is called every `every` time units with the run so far; the
simulation ends there if it returns `true`.
"""
function simulate_sheet(
    m::Model,
    p::Parameters,
    fs::FieldSettings,
    sc::AbstractDict;
    state=nothing,
    steady=SteadyStateSettings(),
    verbose=true,
    monitor=nothing,
)
    u = isnothing(state) ? choose_homogeneous_state(m, p, fs, sc; steady, verbose) : state
    L, side, j = choose_sheet(u, m, p, fs, sc)
    g = SheetGrid(L, side)
    k = 2π * j / L
    method = delay_method(m, p, sc; monitored=!isnothing(monitor))
    directions = sheet_directions(u, m, p, sc, g, k)
    edges = absorbing_edges(u, m, p, sc, L, side; dims=2)
    # the grid that is simulated: larger than g if the edges absorb
    G = SheetGrid(enlarged(edges, L, side)...; fields=max(1, length(m.inputs)))
    F = sheet_rhs(m, p, G; directions, edges)
    λ, v = leading_mode(
        field_matrix(u, m, p, k; directions=F.directions); normalize=1:n_variables(m)
    )
    patch = patch_state(m, p, fs, sc, u; steady)
    verbose && describe_sheet_run(m, p, sc, F, edges, patch, method; L, side, k, λ)

    y = sheet_start(m, sc, F, g, u, edges, patch; j, k, v)
    kind, amplitude, _ = perturb_settings(sc; default="random")
    recorder = SheetRecorder(m, sc, F, g, u, edges, monitor; j, k)
    record!(recorder, 0.0, y, 0)
    run_so_far(ok) = SheetRun(
        m,
        (; t=recorder.times, u=recorder.frames, retcode=ok ? :Success : :Unstable),
        recorder.trace,
        g,
        collect(Float64, u),
        j,
        k,
        ComplexF64(λ),
        kind,
        amplitude,
        F,
    )
    # called after every save: whether the monitor, if any, has seen enough
    function finished(step)
        return !isnothing(monitor) &&
               step % (recorder.frame_steps * monitor.frames) == 0 &&
               monitor.stop(run_so_far(true))
    end
    ok = integrate_sheet!(recorder, F, y, sc, method, finished; verbose)
    return run_so_far(ok)
end

"""
    delay_method(m, p, sc; monitored)

How the conduction delays are computed: the setting `delays`, `"history"` or `"waves"`, or
for `"auto"` the one that suits the run ([`simulate_sheet`](@ref)).
"""
function delay_method(m::Model, p::Parameters, sc::AbstractDict; monitored)
    method = get(sc, "delays", "auto")
    method in ("auto", "waves", "history") || error(
        "simulate_space.delays must be \"auto\", \"waves\" or \"history\", got \"$method\"",
    )
    # the waves of a simulation are those of the built-in kernels
    own = any(inp -> !isnothing(inp.formula) && isfinite(input_speed(inp, p)), m.inputs)
    if method == "auto"
        # a start along an eigenvector sets the waves too, and a monitored run belongs to a
        # search through many sets
        waves =
            get(sc, "directions", "auto") isa Number ||
            monitored ||
            !isempty(m.diffusion) ||
            get(sc, "perturb", "random") == "eigenvector"
        method = waves && !own ? "waves" : "history"
    end
    own &&
        method == "waves" &&
        error(
            "simulate_space.delays = \"waves\" is for the built-in kernels; with a kernel given as a formula use \"history\"",
        )
    method == "history" &&
        delayed_sheet(m, p) &&
        !isempty(m.diffusion) &&
        error(
            if own
                "A 2D simulation cannot have diffusion, a finite conduction speed and a kernel given as a formula together; use c = inf or a built-in kernel"
            else
                "simulate_space.delays = \"history\" does not work with diffusion; use \"waves\""
            end,
        )
    return method
end

"""
The setting `directions`, or for `"auto"` the number that [`choose_directions`](@ref) finds
accurate enough on the grid `g`, with a warning if none is.
"""
function sheet_directions(
    u::AbstractVector, m::Model, p::Parameters, sc::AbstractDict, g::SheetGrid, k::Real
)
    directions = get(sc, "directions", "auto")
    directions isa Number && return Int(directions)
    directions, err = choose_directions(
        u, m, p, sort([k; range(0, maximum(g.k); length=24)])
    )
    err > 0.05 && @warn @sprintf(
        "Conduction delays: growth rates on the grid are off by up to %.2g of the largest one; set simulate_space.directions above %d for more accuracy",
        err,
        directions
    )
    return Int(directions)
end

"Print what a 2D run will do: the grid, the target mode, the delays and the start."
function describe_sheet_run(
    m::Model, p::Parameters, sc::AbstractDict, F, edges, patch, method; L, side, k, λ
)
    println(describe_grid("sheet", m, p, sc, L, side, k))
    @printf("Target k = %.4g (wavelength %.4g)\n", k, k > 0 ? 2π / k : Inf)
    @printf("Predicted at this k: λ = %.5g %+.5gi\n", real(λ), imag(λ))
    if delayed_sheet(m, p) && method == "history"
        println("Conduction delays: summed over the stored past")
    elseif delayed_sheet(m, p)
        waves = if F.directions == 0
            "$(length(FITTED_WAVES.a)) fitted waves"
        else
            "$(F.directions) directions"
        end
        println("Conduction delays: $waves per kernel, $(F.len) states")
    end
    describe_start(sc)
    describe_patch(m, sc, patch, "disc, WIDTH of the side across,")
    describe_edges(edges, " per side")
    kind, amplitude, _ = perturb_settings(sc; default="random")
    println(describe_perturbation(kind, amplitude, sc))
    t_wanted, t_run = suggested_t_end(λ), Float64(get(sc, "t_end", 500.0))
    real(λ) > 0 &&
        t_run < 0.5t_wanted &&
        @warn @sprintf(
            "t_end = %.4g is short for a growth rate of %.2g: the pattern usually needs about %.2g to form",
            t_run,
            real(λ),
            t_wanted
        )
    return nothing
end

"""
    sheet_start(m, sc, F, g, u, edges, patch; j, k, v)

The state a 2D run starts from: the homogeneous state `u`, a disc in another state if
there is a `patch`, and the perturbation of the settings `sc` (`v` is the eigenvector of
the target mode `j`, of wavenumber `k`).
"""
function sheet_start(
    m::Model, sc::AbstractDict, F, g::SheetGrid, u::AbstractVector, edges, patch; j, k, v
)
    kind, amplitude, seed = perturb_settings(sc; default="random")
    n, L, side = n_variables(m), g.L, g.n
    G = F.g
    y = homogeneous_field_state(F, starting_state(m, u, get(sc, "start", "")))
    x = domain_positions(edges, G.axis)
    if !isnothing(patch)
        across = x .- L / 2
        in_disc = vec([hypot(a, b) < patch_width(sc) * L / 2 for a in across, b in across])
        set_patch!(y, F, in_disc, patch)
    end
    if kind == "eigenvector"
        if isnothing(edges)
            add_field_mode!(y, F, v, j, amplitude)
        else
            add_open_mode!(y, F, edges, repeat(x, G.n), v, k, amplitude)
        end
    elseif kind == "cos"
        shapes = fill(repeat(cos.(k .* g.axis.x), side), n)
        multiply_shapes!(y, F, shapes, amplitude, edges)
    elseif kind == "random"
        multiply_shapes!(
            y, F, random_shapes(sc, seed, (side, side), L, n), amplitude, edges
        )
    elseif kind != "none"
        error(
            "simulate_space.perturb must be \"random\", \"eigenvector\", \"cos\" or \"none\", got \"$kind\"",
        )
    end
    return keep_positive!(y, m, G.N)
end

"""
    SheetRecorder

What is kept of a 2D run while it goes: the frames (`times`, `frames`), and the `trace`
of the first record variable at every save. [`record!`](@ref) adds to it.
"""
struct SheetRecorder{E,R,Q}
    model::Model
    # the grid that is returned, and the state the run started near
    g::SheetGrid
    u::Vector{Float64}
    j::Int
    edges::E
    rhs::R
    # recorded quantities that are not variables, by name, as functions of the state
    quantities::Q
    # saves from one kept frame to the next, the first time kept, and the most frames kept
    frame_steps::Int
    t_from::Float64
    max_frames::Float64
    # Fourier coefficients of the target mode (all directions), and room for all of them
    shell::Vector{Int}
    coefficients::Vector{Float64}
    times::Vector{Float64}
    frames::Vector{Matrix{Float32}}
    trace::@NamedTuple{
        t::Vector{Float64},
        mean::Vector{Float64},
        low::Vector{Float64},
        high::Vector{Float64},
        mode::Vector{Float64},
    }
end

function SheetRecorder(
    m::Model, sc::AbstractDict, F, g::SheetGrid, u::AbstractVector, edges, monitor; j, k
)
    t_end, dt = Float64(get(sc, "t_end", 500.0)), Float64(get(sc, "save_every", 0.5))
    if isnothing(monitor)
        t_plot = Float64(get(sc, "t_plot", Inf))
        kept_time = max(SHEET_FRAMES * dt, isfinite(t_plot) ? t_plot : 0.0)
        frame_steps, t_from = 1, Float64(get(sc, "save_from", t_end - kept_time))
        max_frames = Inf
    else
        frame_steps = max(1, round(Int, monitor.every / monitor.frames / dt))
        t_from, max_frames = 0.0, monitor.frames
    end
    quantities = Dict(
        r => quantity_function(m, @something(find_quantity(m, r))) for
        r in setdiff(m.record, recorded_variables(m))
    )
    return SheetRecorder(
        m,
        g,
        collect(Float64, u),
        j,
        edges,
        F,
        quantities,
        frame_steps,
        t_from,
        Float64(max_frames),
        # within half a grid mode of the target
        findall(i -> abs(g.k[i] - k) <= π / g.L, 1:g.N),
        zeros(g.N),
        Float64[],
        Matrix{Float32}[],
        (; t=Float64[], mean=Float64[], low=Float64[], high=Float64[], mode=Float64[]),
    )
end

"The values of variable `i` at the points of the 2D grid that is returned."
function _on_sheet(r::SheetRecorder, y, i)
    return view(y, domain_indices(r.edges, i, r.rhs.g.N))
end

"The values of a record variable or quantity at the points of the 2D grid."
function _recorded_values(r::SheetRecorder, y, name)
    m = r.model
    haskey(r.quantities, name) || return Float32.(_on_sheet(r, y, variable_index(m, name)))
    everything = reduce(hcat, [_on_sheet(r, y, i) for i in 1:n_variables(m)])
    return Float32.(quantity_values(r.quantities[name], everything, r.rhs.p))
end

"""
    record!(recorder, t, y, step)

Add the state `y` at time `t`, the `step`-th save of the run (0: the start), to the trace,
and to the frames if this one is kept.
"""
function record!(r::SheetRecorder, t, y, step)
    m, g, trace = r.model, r.g, r.trace
    first_variable = variable_index(m, first(recorded_variables(m)))
    field = _on_sheet(r, y, first_variable)
    to_fourier!(r.coefficients, field, g.transforms)
    push!(trace.t, t)
    push!(trace.mean, _mean(field))
    push!(trace.low, minimum(field))
    push!(trace.high, maximum(field))
    mode = if r.j == 0
        abs(trace.mean[end] - r.u[variable_index(m, m.record[1])])
    else
        norm(view(r.coefficients, r.shell))
    end
    push!(trace.mode, mode)

    wanted = (t == 0 || t >= r.t_from - 1e-9) && step % r.frame_steps == 0
    wanted || return nothing
    # drop the oldest frame, but keep the start
    if length(r.times) > r.max_frames + 1
        deleteat!(r.times, 2)
        deleteat!(r.frames, 2)
    end
    push!(r.times, t)
    push!(r.frames, reduce(hcat, [_recorded_values(r, y, name) for name in m.record]))
    return nothing
end

"""
    integrate_sheet!(recorder, F, y, sc, method, finished; verbose)

Run the 2D field from the state `y` to `t_end`, recording every `save_every`, until
`finished(step)` says that it can stop. Returns whether the solver got through.
"""
function integrate_sheet!(recorder, F, y, sc::AbstractDict, method, finished; verbose)
    t_end, dt = Float64(get(sc, "t_end", 500.0)), Float64(get(sc, "save_every", 0.5))
    reltol, abstol = Float64(get(sc, "reltol", 1e-6)), 1e-8
    n_values = n_variables(recorder.model) * F.g.N
    return with_progress("t =", t_end; shown=verbose) do bar
        stepper = if can_step(F)
            SheetStepper(F, y; abstol, reltol, delays=Symbol(method))
        else
            ODE.init(
                ODE.ODEProblem(F, y, (0.0, t_end)),
                ODE.Tsit5();
                save_everystep=false,
                dense=false,
                abstol,
                reltol,
                maxiters=10^9,
                callback=progress_callback(bar),
            )
        end
        for step in 1:round(Int, t_end / dt)
            ok, now = advance_sheet!(stepper, min(step * dt, t_end), n_values, bar)
            ok || return false
            record!(recorder, stepper_time(stepper), now, step)
            finished(step) && break
        end
        return true
    end
end
