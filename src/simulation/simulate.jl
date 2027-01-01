# simulate.jl
# Time simulation of the point model with the SAME parameter file as the
# bifurcation runs, e.g. `make sim SET="b=2.5"` to check a point of a
# diagram.

"""
    describe_states(m, states, probes; io = stdout)

Print a numbered table of steady states (record variables) with their
leading growth rate and stability, so a state can be chosen with
`which_state`.
"""
function describe_states(m::Model, states, probes; io=stdout)
    println(io, length(states), " steady state(s):")
    names = recorded_variables(m)
    idx = [variable_index(m, r) for r in names]
    for (i, (u, pr)) in enumerate(zip(states, probes))
        vals = join(
            (
                @sprintf("%s = %.5g", r, abs(u[j]) < 1e-12 ? 0.0 : u[j]) for
                (r, j) in zip(names, idx)
            ),
            "  ",
        )
        extra = if pr.growth < 0
            ""
        else
            " ($(pr.type)" *
            (pr.k > 0 ? ", k = $(round(pr.k, sigdigits = 4))" : "") *
            (pr.ω > 0 ? ", ω = $(round(pr.ω, sigdigits = 4))" : "") *
            ")"
        end
        @printf(
            io,
            "  %d:  %s   growth = %+.4g  %s%s\n",
            i,
            vals,
            pr.growth,
            pr.growth < 0 ? "stable" : "UNSTABLE",
            extra
        )
    end
end

"""
    pick_state(states, probes, which)

Index of the steady state chosen by `which`: a number (1 = lowest first
record variable, as listed by [`describe_states`](@ref)), `"stable"` (first
stable one), `"unstable"` (first unstable one), `"lowest"` or `"highest"`.
"""
function pick_state(states, probes, which)
    n = length(states)
    which isa Integer && return clamp(Int(which), 1, n)
    which isa AbstractFloat && return clamp(round(Int, which), 1, n)
    w = String(which)
    w == "lowest" && return 1
    w == "highest" && return n
    if w in ("stable", "unstable")
        i = findfirst(pr -> (pr.growth < 0) == (w == "stable"), probes)
        if isnothing(i)
            @warn "No $w steady state; using number 1"
            return 1
        end
        return i
    end
    return error(
        "which_state must be a number, \"stable\", \"unstable\", \"lowest\" or \"highest\", got \"$w\"",
    )
end

"""
    perturb_settings(sc; default = "eigenvector")

`(kind, amplitude, seed)` from a `[simulate]` / `[simulate_space]` section.
"""
function perturb_settings(sc::AbstractDict; default="eigenvector")
    return String(get(sc, "perturb", default)),
    Float64(get(sc, "amplitude", 1e-3)),
    Int(get(sc, "seed", 1))
end

"""
    leading_point_mode(u, m, p)

Leading eigenvalue of the point model at steady state `u` and its
eigenvector, scaled so its largest entry is 1 (ODE or DDE).
"""
function leading_point_mode(u::AbstractVector, m::Model, p::Parameters)
    has_delays(m) || return leading_mode(jacobian(u, m, p))
    λ, V = stability_eigen(u, m, p)
    v = V[:, 1]
    return λ[1], v ./ v[argmax(abs.(v))]
end

"""
    initial_setting(sc)

`initial` of a `[simulate]` section: `"steady_state"` (the default), a list of
numbers or a table. One number, or `"0.1,0.8"` as typed after `--initial`, is
turned into a list; any other text is an error.
"""
function initial_setting(sc::AbstractDict)
    init = get(sc, "initial", "steady_state")
    init isa Number && return [init]
    (init isa AbstractString && init != "steady_state") || return init
    values = tryparse.(Float64, strip.(split(init, ',')))
    any(isnothing, values) && error(
        "initial must be \"steady_state\", numbers (one per variable) or a table, got \"$init\"",
    )
    return values
end

"""
    initial_state(m, p, sc; steady = SteadyStateSettings())

Initial condition from a `[simulate]` section. With `initial =
"steady_state"` (default) all steady states are listed and one is chosen by
`which_state` (see [`pick_state`](@ref)), then kicked according to `perturb`:

- `"eigenvector"`: u + a·Re(v), v the leading eigenvector of the Jacobian
  (largest entry 1): along the mode that is about to grow
- `"relative"`: every variable multiplied by (1 + a)
- `"random"`: every variable moved by a·N(0,1)·(1 + |value|)
- `"none"`: start exactly on the steady state

with `a = amplitude`. `initial` can also be a list of numbers (one per
variable; for one variable just the number) or a table `{ name = value, ... }` (other
variables start at the middle of their range).
"""
function initial_state(
    m::Model, p::Parameters, sc::AbstractDict; steady=SteadyStateSettings()
)
    init = initial_setting(sc)
    n = n_variables(m)
    if init isa AbstractVector
        length(init) == n || error(
            "simulate.initial needs $n numbers for model \"$(m.name)\", got $(length(init))",
        )
        return Float64.(init)
    elseif init isa AbstractDict
        u = [sum(v.range) / 2 for v in m.variables]
        for (k, v) in init
            u[variable_index(m, k)] = Float64(v)
        end
        return u
    end
    eqs = find_steady_states(m, p; settings=steady)
    if isempty(eqs)
        @warn "No steady state found; starting from the middle of each variable's range"
        return [
            v.log_scale ? sqrt(v.range[1] * v.range[2]) : sum(v.range) / 2 for
            v in m.variables
        ]
    end
    probes = [mass_probe(u, m, p) for u in eqs]
    describe_states(m, eqs, probes)
    k = pick_state(eqs, probes, get(sc, "which_state", 1))
    u0 = copy(eqs[k])
    kind, a, seed = perturb_settings(sc)
    println("Starting from steady state $k, perturbation: $kind, amplitude $a")
    if kind == "eigenvector"
        λ, v = leading_point_mode(u0, m, p)
        @printf(
            "Leading eigenvalue λ = %.5g %+.5gi (predicted growth rate %.4g)\n",
            real(λ),
            imag(λ),
            real(λ)
        )
        u0 .+= a .* real.(v)
    elseif kind == "relative"
        u0 .*= 1 + a
    elseif kind == "random"
        rng = Random.MersenneTwister(seed)
        u0 .+= a .* randn(rng, n) .* (1 .+ abs.(u0))
    elseif kind != "none"
        error(
            "perturb must be \"eigenvector\", \"relative\", \"random\" or \"none\", got \"$kind\"",
        )
    end
    for (i, v) in enumerate(m.variables)
        if v.positive
            u0[i] = max(u0[i], 1e-12)
        end
    end
    return u0
end

"""
    simulate(m, p, u0, tspan; save_every = 0.05, abstol = 1e-9, reltol = 1e-7, progress = false)

Integrate the point model from `u0` over `tspan` (Tsit5, exact in-place
right-hand side). Returns the ODE solution. A DDE model is integrated by
[`simulate_dde`](@ref), with constant history `u0`. `progress = true` shows a
progress bar in long runs.
"""
function simulate(
    m::Model,
    p::Parameters,
    u0::AbstractVector,
    tspan;
    save_every=0.05,
    abstol=1e-9,
    reltol=1e-7,
    progress=false,
)
    has_delays(m) &&
        return simulate_dde(m, p, u0, tspan; save_every, abstol, reltol, progress)
    f!(du, u, q, t) = m.rhs_iip(du, u, q)
    prob = ODE.ODEProblem(f!, u0, tspan, p)
    return with_progress("t =", tspan[2]; shown=progress) do bar
        return ODE.solve(
            prob,
            ODE.Tsit5();
            saveat=save_every,
            abstol,
            reltol,
            callback=progress_callback(bar),
        )
    end
end

"Mean period from upward crossings of `x` through its mean (NaN if fewer than 3 crossings)."
function estimate_period(t, x)
    mx = sum(x) / length(x)
    ups = [t[i] for i in 1:(length(x) - 1) if x[i] < mx <= x[i + 1]]
    return length(ups) >= 3 ? (ups[end] - ups[1]) / (length(ups) - 1) : NaN
end

"""
    describe_end(t, x, name)

One line on how the time series `x` of variable `name` ends: settled (over
the whole window, or over its last fifth after a transient),
oscillating (amplitude and period), or still changing.
"""
function describe_end(t, x, name)
    flat(y) = maximum(y) - minimum(y) < 1e-4 * (1 + abs(sum(y) / length(y)))
    flat(x) && return "Settled to a steady state (or still decaying slowly)."
    T = estimate_period(t, x)
    fifth = (t[end] - t[1]) / 5
    # flat for at least a whole period: the swings have died away, this is no quiet phase
    # between them
    (isnan(T) || fifth >= T) &&
        flat(x[findall(>=(t[end] - fifth), t)]) &&
        return @sprintf(
            "Settled to a steady state: %s = %.4g", name, abs(x[end]) < 1e-6 ? 0.0 : x[end]
        )
    isnan(T) || return @sprintf(
        "Oscillating: amplitude(%s) = %.4g, period ≈ %.4g",
        name,
        maximum(x) - minimum(x),
        T
    )
    return "Still changing, with no full cycles in this window: try a longer t_end."
end

"""
    lyapunov_exponent(m, p, u0; t_end = 1000.0, t_start = t_end / 5, every = 1.0,
                      abstol = 1e-9, reltol = 1e-7)

The largest Lyapunov exponent of the point model `m` (not one with delays) on the attractor
that the run from `u0` settles on: the mean rate at which two runs that start very close
together move apart. A small difference is carried along the run by the linearised equations
over `t_end` time units, after `t_start` to settle, and scaled back to length 1 `every` so
often.

Positive: the runs separate exponentially, which is chaos if they also stay bounded. Zero: a
limit cycle or a torus. Negative: a steady state. The estimate for a limit cycle is not
exactly zero but about ± 1/`t_end`.
"""
function lyapunov_exponent(
    m::Model,
    p::Parameters,
    u0::AbstractVector;
    t_end=1000.0,
    t_start=t_end / 5,
    every=1.0,
    abstol=1e-9,
    reltol=1e-7,
)
    has_delays(m) && error("no Lyapunov exponent for a model with delays")
    n = n_variables(m)
    u = t_start > 0 ? simulate(m, p, u0, (0.0, t_start); save_every=t_start).u[end] : u0
    function f!(dy, y, q, t)
        x = y[1:n]
        dx = similar(dy, n)
        m.rhs_iip(dx, x, q)
        dy[1:n] .= dx
        dy[(n + 1):2n] .= jacobian(x, m, q) * view(y, (n + 1):2n)
        return nothing
    end
    grown = 0.0
    y = [u; fill(1 / √n, n)]
    pieces = ceil(Int, t_end / every)
    integrator = ODE.init(
        ODE.ODEProblem(f!, y, (0.0, pieces * every), p),
        ODE.Tsit5();
        abstol,
        reltol,
        save_everystep=false,
    )
    for i in 1:pieces
        ODE.step!(integrator, i * every - integrator.t, true)
        y = copy(integrator.u)
        size_ = norm(view(y, (n + 1):2n))
        isfinite(size_) && size_ > 0 || error("the run left the finite numbers")
        grown += log(size_)
        y[(n + 1):2n] ./= size_
        ODE.set_u!(integrator, y)
    end
    return grown / (pieces * every)
end

# One line on the largest Lyapunov exponent, measured over t_end
function _describe_lyapunov(λ, t_end)
    # e-folds over the run: a limit cycle has about one at most, whatever the run's length
    meaning = if λ * t_end > 10
        "positive, so nearby runs separate: chaos"
    elseif λ * t_end < -10
        "negative: a steady state"
    else
        "zero to the accuracy of this run: no chaos"
    end
    return @sprintf("Largest Lyapunov exponent: %.3g (%s)", λ, meaning)
end

"""
    run_simulation(cfg)

`make sim`: simulate the point model with `[parameters]` and `[simulate]`
(`t_end`, `save_every`, `t_plot`, `initial`, `which_state`, `perturb`,
`amplitude`). Prints a summary of the final window, with `lyapunov = true` also the
[`lyapunov_exponent`](@ref) measured over another `t_end` time units, and saves
timeseries.csv (and timeseries.png with Plots) in results/<name>/simulate/.
"""
function run_simulation(cfg::AbstractDict)
    m, p = cfg["_model"], model_params(cfg)
    sc = _section(cfg, "simulate")
    isnothing(m.space) || println(
        "This is a PDE model and this run leaves space out. On its grid: forca sim space (make sim MODE=space)",
    )
    u0 = initial_state(m, p, sc; steady=steady_state_settings(cfg))
    sol = simulate(
        m,
        p,
        u0,
        (0.0, Float64(get(sc, "t_end", 500.0)));
        save_every=Float64(get(sc, "save_every", 0.05)),
        progress=true,
    )
    t = sol.t
    r = variable_index(m, m.record[1])
    x = sol[r, :]
    tw = Float64(get(sc, "t_plot", 100.0))
    w = findall(>=(t[end] - tw), t)
    @printf(
        "Final %.0f time units: %s in [%.4g, %.4g]\n",
        tw,
        m.record[1],
        minimum(x[w]),
        maximum(x[w])
    )
    println(describe_end(t[w], x[w], m.record[1]))
    if Bool(get(sc, "lyapunov", false))
        λ = lyapunov_exponent(m, p, sol.u[end]; t_end=t[end], t_start=0.0)
        println(_describe_lyapunov(λ, t[end]))
    end
    dir = results_dir(cfg, "simulate")
    save_timeseries(joinpath(dir, "timeseries.csv"), m, sol)
    save_plot(:timeseries, (; model=m, sol, t_plot=tw), joinpath(dir, "timeseries.png"))
    println("Saved results in ", dir)
    return sol
end

"Save a point-model run as CSV: the time, then every variable."
function save_timeseries(path::AbstractString, m::Model, sol)
    return write_csv(
        path,
        ["t"; variable_names(m)],
        ([sig(sol.t[i], 6); sig.(sol.u[i], 10)] for i in eachindex(sol.t)),
    )
end
