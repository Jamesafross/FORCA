# simulate_field.jl
# Run a field simulation on the ring, measure it, save it and plot it.

"""
    simulate_space(m, p, fs, sc; state = nothing, steady = SteadyStateSettings())

Simulate the field model on a ring (or in 2D if `field.dimension = 2`:
[`simulate_sheet`](@ref)). Chooses the homogeneous steady state
(`state`, else `which_state`), the ring and target mode
([`choose_ring`](@ref)), perturbs according to `perturb`:
`"eigenvector"` (default; the exact linear mode at the target k),
`"cos"`, `"random"` ([`random_shapes`](@ref)) or `"none"`, with size `amplitude`, after
setting the variables named by `start` ([`starting_state`](@ref)) and putting the middle
`patch_width` of the ring in another steady state if `patch_state` is given
([`patch_state`](@ref)). With `boundary = "absorbing"` the ring becomes an
open 1D domain whose ends let activity leave ([`absorbing_edges`](@ref)); the strips
outside the ends are simulated but not returned. Integrates to `t_end`, saving every `save_every` from `save_from` (default
0). Returns a NamedTuple with the solution `sol`, grid `g`, steady state `u`, target mode
`j`, `k`, predicted eigenvalue `λ` and more. `verbose = false` prints nothing, not even the
progress bar (for sampling many runs). `monitor`: see [`simulate_sheet`](@ref).
"""
function simulate_space(
    m::Model,
    p::Parameters,
    fs::FieldSettings,
    sc::AbstractDict;
    state=nothing,
    steady=SteadyStateSettings(),
    verbose=true,
    monitor=nothing,
)
    field_dimension(m) == 2 &&
        return simulate_sheet(m, p, fs, sc; state, steady, verbose, monitor)
    isnothing(monitor) || error("monitor is for 2D fields (field.dimension = 2) only")
    u = isnothing(state) ? choose_homogeneous_state(m, p, fs, sc; steady, verbose) : state
    n = n_variables(m)
    L, N, j = choose_ring(u, m, p, fs, sc)
    g = RingGrid(L, N)
    edges = absorbing_edges(u, m, p, sc, L, N)
    # the grid that is simulated
    G = isnothing(edges) ? g : RingGrid(enlarged(edges, L, N)...)
    F = field_rhs(m, p, G; edges)
    k = 2π * j / L
    λ, v = field_mode(u, m, p, k)
    kind, a, seed = perturb_settings(sc)
    patch = patch_state(m, p, fs, sc, u; steady)
    if verbose
        println(describe_grid(isnothing(edges) ? "ring" : "line", m, p, sc, L, N, k))
        @printf("Target mode %d, k = %.4g (wavelength %.4g)\n", j, k, k > 0 ? 2π / k : Inf)
        @printf("Predicted at this k: λ = %.5g %+.5gi\n", real(λ), imag(λ))
        describe_start(sc)
        describe_patch(
            m, sc, patch, isnothing(edges) ? "WIDTH of the ring" : "WIDTH of the domain"
        )
        describe_edges(edges, "")
        println(describe_perturbation(kind, a, sc))
    end
    x = domain_positions(edges, G)
    u_start = starting_state(m, u, get(sc, "start", ""))
    y0 = homogeneous_field_state(F, u_start)
    isnothing(patch) ||
        set_patch!(y0, F, abs.(x .- L / 2) .< patch_width(sc) * L / 2, patch)
    yss = copy(y0)
    add_mode!(y, w) =
        if isnothing(edges)
            add_field_mode!(y, F, w, j, a)
        else
            add_open_mode!(y, F, edges, x, w, k, a)
        end
    if kind == "eigenvector"
        add_mode!(y0, v)
    elseif kind == "cos"
        multiply_shapes!(y0, F, fill(g.S[:, mode_columns(g, j)[1]], n), a, edges)
    elseif kind == "random"
        multiply_shapes!(y0, F, random_shapes(sc, seed, (N,), L, n), a, edges)
    elseif kind != "none"
        error(
            "simulate_space.perturb must be \"eigenvector\", \"cos\", \"random\" or \"none\", got \"$kind\"",
        )
    end
    keep_positive!(y0, m, G.N)
    t_end = Float64(get(sc, "t_end", 500.0))
    dt_save = Float64(get(sc, "save_every", 0.5))
    t_from = clamp(Float64(get(sc, "save_from", 0.0)), 0.0, t_end)
    saveat = t_from > 0 ? collect(range(t_from, t_end; step=dt_save)) : dt_save
    save_idxs = domain_indices(edges, 1:n, G.N)
    sol = with_progress("t =", t_end; shown=verbose) do bar
        callback = progress_callback(bar)
        if !has_delays(m)
            prob = ODE.ODEProblem(F, y0, (0.0, t_end))
            return ODE.solve(
                prob, ODE.Tsit5(); saveat, save_idxs, callback, abstol=1e-9, reltol=1e-7
            )
        end
        # history: the starting state, plus the exact linear mode a·Re(v e^{λt})
        # when kicked along the eigenvector (so the mode grows from t = 0)
        hist(t) = kind == "eigenvector" ? add_mode!(copy(yss), v .* exp(λ * t)) : yss
        h(q, t; idxs=nothing) = isnothing(idxs) ? hist(t) : hist(t)[idxs]
        prob = DDE.DDEProblem(F, y0, h, (0.0, t_end); constant_lags=filter(>(0), F.τs))
        return DDE.solve(
            prob,
            DDE.MethodOfSteps(ODE.Tsit5());
            saveat,
            save_idxs,
            callback,
            abstol=1e-9,
            reltol=1e-7,
        )
    end
    return (;
        model=m,
        sol=add_quantities(m, sol, F.p, N),
        g,
        u,
        j,
        k,
        λ,
        kind,
        amplitude=a,
        F,
        boundary=boundary_name(edges),
    )
end

"""
    shown_variables(m, show)

The variables and quantities ([`Quantity`](@ref)) named by a `show` setting, a
list (`["u", "v"]`) or a string (`"u"` or `"u,v"`), as Symbols. Any other name
is an error.
"""
function shown_variables(m::Model, show)
    vars = unique(Symbol.(strip.(
        if show isa AbstractVector
            String.(show)
        else
            split(String(show), ','; keepempty=false)
        end,
    )))
    names = Symbol[[v.name for v in m.variables]; [q.name for q in m.quantities]]
    for v in vars
        v in names || error(
            "show: '$v' is not a variable or quantity of model \"$(m.name)\" ($(join(names, ", ")))",
        )
    end
    return vars
end

"""
    field_index(m, name)

Position of a variable, or of a recorded [`Quantity`](@ref), in the state of a
ring simulation: the quantities in `m.record` follow the variables.
"""
function field_index(m::Model, name)
    isnothing(find_quantity(m, name)) && return variable_index(m, name)
    i = findfirst(==(Symbol(name)), setdiff(m.record, recorded_variables(m)))
    isnothing(i) && error(
        "$name was not saved: simulate again with show = \"$name\" (forca sim … --show $name)",
    )
    return n_variables(m) + i
end

# The values of a quantity at the grid points, from the n columns `U` of variables there
quantity_values(f, U, p::Parameters) = [Float64(f(view(U, i, :), p)) for i in axes(U, 1)]

# A ring solution with the quantities in m.record appended to every saved state
function add_quantities(m::Model, sol, p::Parameters, N)
    names = setdiff(m.record, recorded_variables(m))
    isempty(names) && return sol
    fs = [quantity_function(m, @something(find_quantity(m, q))) for q in names]
    n = n_variables(m)
    return (;
        t=sol.t,
        u=[
            reduce(
                vcat, [quantity_values(f, reshape(y, N, n), p) for f in fs]; init=collect(y)
            ) for y in sol.u
        ],
        retcode=sol.retcode,
    )
end

# The plot settings of `[simulate_space]`, as keywords of `save_field_run` and
# `plot_field_run`. Variables in `show` that the model does not record are
# added to its record variables, so that they are saved too; the first one,
# by which a run is classified, stays the same.
function field_plot_options!(m::Model, sc::AbstractDict)
    show = shown_variables(m, get(sc, "show", String[]))
    append!(m.record, setdiff(show, m.record))
    return (;
        t_plot=Float64(get(sc, "t_plot", Inf)),
        gif=Bool(get(sc, "gif", false)),
        gif_frames=Int(get(sc, "gif_frames", 150)),
        gif_fps=Int(get(sc, "gif_fps", 15)),
        show,
    )
end

# The variables to draw: those asked for, else the first two that the model records
plotted_variables(m::Model, show) = isempty(show) ? m.record[1:min(2, end)] : show

# Delete the files of variables that an earlier run in `dir` saved and this one does not
function remove_stale_variables(dir, m::Model, file_names)
    for v in [m.variables; m.quantities], name in file_names(v.name)
        v.name in m.record || rm(joinpath(dir, name); force=true)
    end
end

_grid_field(res, y, var) = view(y, ((var - 1) * res.g.N + 1):(var * res.g.N))

"""
    measured_growth(res)

Growth rate of the target mode measured from a field simulation (log
amplitude of that mode in the first record variable, fitted over the linear
phase), for comparison with the predicted Re λ. NaN if there are too few points.
"""
function measured_growth(res)
    g, N = res.g, res.g.N
    r = variable_index(res.model, res.model.record[1])
    t = res.sol.t
    if res.j == 0
        d = [abs(sum(_grid_field(res, y, r)) / N - res.u[r]) for y in res.sol.u]
        pk = [
            i for i in 2:(length(d) - 1) if d[i] >= d[i - 1] && d[i] >= d[i + 1] && d[i] > 0
        ]
        if abs(imag(res.λ)) < 1e-9
            pk = collect(eachindex(d))[d .> 0]
        end
        amp, tt = d[pk], t[pk]
    else
        cc, sc = mode_columns(g, res.j)
        amp = [
            begin
                ch = g.T * _grid_field(res, y, r)
                hypot(ch[cc], ch[sc])
            end for y in res.sol.u
        ]
        tt = t
    end
    (isempty(amp) || amp[1] <= 0) && return NaN
    # the linear phase: from the start until the mode first grows 20-fold
    last_lin = something(findfirst(a -> !(0 < a < 20amp[1]), amp), length(amp) + 1) - 1
    idx = [i for i in 1:last_lin if tt[i] <= t[end] / 2]
    length(idx) < 5 && return NaN
    x, ly = tt[idx], log.(amp[idx])
    xm, lm = sum(x) / length(x), sum(ly) / length(ly)
    return sum((x .- xm) .* (ly .- lm)) / sum((x .- xm) .^ 2)
end

"""
    classify_field_run(res)

What the end of a field simulation looks like: `(label, k_dom)` with label
"decayed to homogeneous steady state", "still near onset: raise t_end",
"new homogeneous steady state", "bulk oscillation", "static pattern", "pattern with bulk
oscillation" (the shape stands still, but the mean or the size of the pattern oscillates) or
"waves", and the dominant wavenumber of the final profile.
"""
function classify_field_run(res)
    g, N = res.g, res.g.N
    r = variable_index(res.model, res.model.record[1])
    ys = res.sol.u
    nt = length(ys)
    w = max(1, nt - max(2, nt ÷ 5)):nt
    fin = collect(_grid_field(res, ys[end], r))
    μ = sum(fin) / N
    spread = maximum(fin) - minimum(fin)
    ch = g.T * fin
    pw = [
        i == 0 ? 0.0 : hypot(ch[mode_columns(g, i)[1]], ch[mode_columns(g, i)[2]]) for
        i in 0:(N ÷ 2 - 1)
    ]
    kdom = 2π * (argmax(pw) - 1) / g.L
    means = [sum(_grid_field(res, y, r)) / N for y in ys[w]]
    tvar = maximum(means) - minimum(means)
    x0 = _grid_field(res, ys[1], r)
    s0 = max(maximum(x0) - minimum(x0), abs(sum(x0) / N - res.u[r]), 1e-300)
    tol = 1e-8 * (1 + abs(μ))
    dev = max(spread, abs(μ - res.u[r]), tvar)
    # a start as large as a pattern says nothing about growth: such a run decayed if it is
    # still shrinking or almost gone
    large = s0 > 0.1 * (1 + abs(res.u[r]))
    first_dev = (
        y=_grid_field(res, ys[w[1]], r);
        max(maximum(y) - minimum(y), abs(sum(y) / N - res.u[r]))
    )
    dev < max(tol, large ? max(1e-3 * s0, 0.7first_dev) : 0.5s0) &&
        return ("decayed to homogeneous steady state", 0.0)
    kdom = spread > 1e-3 * max(dev, tol) ? kdom : 0.0
    !large && dev < 20s0 && return ("still near onset: raise t_end", kdom)
    spread < 1e-3 * dev && return (
        tvar < 1e-3 * dev ? "new homogeneous steady state" : "bulk oscillation", 0.0
    )
    # static if the shape of the pattern (mean removed, normalised) does not
    # change over the window; a fixed shape still growing or saturating counts
    shape(y) = (
        x=collect(_grid_field(res, y, r));
        x .-= sum(x) / N;
        x ./ max(sqrt(sum(abs2, x)), 1e-300)
    )
    sfin = shape(ys[end])
    change = maximum(sqrt(sum(abs2, shape(y) .- sfin)) for y in ys[w])
    change < 0.1 || return ("waves", kdom)
    # the shape leaves out the mean and the size, which can oscillate by themselves
    sizes = [(y=_grid_field(res, y, r); maximum(y) - minimum(y)) for y in ys[w]]
    beats(x) =
        maximum(x) - minimum(x) > 0.05 * spread &&
        !isnan(oscillation_frequency(res.sol.t[w], x))
    label =
        beats(means) || beats(sizes) ? "pattern with bulk oscillation" : "static pattern"
    return (label, kdom)
end

"""
    unresolved_power(res)

Share of the pattern's power above half the largest wavenumber of the grid
(large: raise n_x), in the first record variable at the end of the run.
"""
function unresolved_power(res)
    power =
        (
            res.g.T * _grid_field(
                res, res.sol.u[end], variable_index(res.model, res.model.record[1])
            )
        ) .^ 2
    total = sum(view(power, 2:res.g.N))        # without the mean
    return total == 0 ? 0.0 : sum(power[res.g.kcol .> π * res.g.N / res.g.L / 2]) / total
end

"""
    save_field_run(res, dir; title = "")

Save a field simulation: spacetime.csv (first row x, then t followed by the
first record variable on the grid), summary.txt and, with Plots loaded,
spacetime.png; with `gif = true` also spacetime.gif, an animation along the
ring (`gif_frames` frames at `gif_fps` frames a second). `show` lists the
variables to draw (default: the first two record variables). Returns the summary NamedTuple.
"""
function save_field_run(
    res, dir; title="", t_plot=Inf, gif=false, gif_frames=150, gif_fps=15, show=Symbol[]
)
    g = res.g
    r = variable_index(res.model, res.model.record[1])
    growth = measured_growth(res)
    label, kdom = classify_field_run(res)
    @printf(
        "Measured growth of the target mode: %s (predicted %.4g)\n",
        isnan(growth) ? "n/a" : @sprintf("%.4g", growth),
        real(res.λ)
    )
    @printf(
        "End state: %s%s\n", label, kdom > 0 ? @sprintf(", dominant k = %.4g", kdom) : ""
    )
    label in ("static pattern", "pattern with bulk oscillation", "waves") &&
        warn_unresolved(unresolved_power(res))
    remove_stale_variables(dir, res.model, v -> ("spacetime_$v.csv",))
    for (j, var) in enumerate(res.model.record)
        vi = field_index(res.model, var)
        write_csv(
            joinpath(dir, j == 1 ? "spacetime.csv" : "spacetime_$(var).csv"),
            ["t\\x"; sig.(g.x, 6)],
            (
                [sig(t, 6); sig.(_grid_field(res, y, vi), 8)] for
                (t, y) in zip(res.sol.t, res.sol.u)
            ),
        )
    end
    summary = (;
        label,
        k_dom=kdom,
        k_target=res.k,
        lambda_re=real(res.λ),
        lambda_im=imag(res.λ),
        growth_measured=growth,
        L=g.L,
        N=g.N,
        boundary=res.boundary,
        perturb=res.kind,
        amplitude=res.amplitude,
    )
    open(joinpath(dir, "summary.txt"), "w") do io
        for (key, val) in pairs(summary)
            println(io, key, " = ", val)
        end
    end
    plot_field_run(res, dir; title, t_plot, gif, gif_frames, gif_fps, show)
    return summary
end

"""
    last_window(res, t_plot)

`res` with its solution cut to the last `t_plot` time units (all of it if
`t_plot` is Inf or longer than the run).
"""
function last_window(res, t_plot)
    t = res.sol.t
    (isempty(t) || !isfinite(t_plot) || t_plot >= t[end] - t[1]) && return res
    idx = findall(>=(t[end] - t_plot), t)
    return merge(res, (; sol=(; t=t[idx], u=res.sol.u[idx], retcode=res.sol.retcode)))
end

"""
    plot_field_run(res, dir; title = "", t_plot = Inf, gif = false, gif_frames = 150, gif_fps = 15, show = Symbol[])

Draw spacetime.png (and with `gif = true` spacetime.gif) in `dir` from the
last `t_plot` time units of field simulation `res`. `show` lists the
variables to draw (default: the first two record variables). Needs Plots.
"""
function plot_field_run(
    res, dir; title="", t_plot=Inf, gif=false, gif_frames=150, gif_fps=15, show=Symbol[]
)
    w = last_window(res, t_plot)
    vars = plotted_variables(res.model, show)
    out = save_plot(:spacetime, (; res=w, title, vars), joinpath(dir, "spacetime.png"))
    isnothing(out) && return nothing
    if gif
        file = save_plot(
            :spacetime_gif,
            (; res=w, title, vars, frames=gif_frames, fps=gif_fps),
            joinpath(dir, "spacetime.gif"),
        )
        isnothing(file) || println("Animation: ", file)
    end
    return out
end

"""
    read_field_run(cfg, dir)

A field simulation saved by [`save_field_run`](@ref) in `dir`, read back
from its spacetime CSV files and summary.txt, enough to plot it again.
"""
function read_field_run(cfg::AbstractDict, dir)
    m = cfg["_model"]
    field_dimension(m) == 2 && return read_sheet_run(cfg, dir)
    isfile(joinpath(dir, "spacetime.csv")) || error(
        "No saved field simulation in $dir: run make sim MODE=space first (same PARAMS and SET)",
    )
    summ = Dict(
        strip(a) => strip(b) for (a, b) in (
            split(l, '='; limit=2) for
            l in eachline(joinpath(dir, "summary.txt")) if occursin('=', l)
        )
    )
    g = RingGrid(parse(Float64, summ["L"]), parse(Int, summ["N"]))
    N, n = g.N, n_variables(m) + length(m.record) - length(recorded_variables(m))
    cols = Dict{Int,Matrix{Float64}}()
    t = Float64[]
    for (j, var) in enumerate(m.record)
        f = joinpath(dir, j == 1 ? "spacetime.csv" : "spacetime_$(var).csv")
        isfile(f) || error(
            "$var was not saved in $dir: simulate again with show = \"$var\" (forca sim … --show $var)",
        )
        rows = [parse.(Float64, split(l, ',')) for l in Iterators.drop(eachline(f), 1)]
        t = first.(rows)
        cols[field_index(m, var)] = reduce(hcat, [r[2:end] for r in rows])
    end
    us = [
        begin
            y = zeros(n * N)
            for (vi, X) in cols
                y[((vi - 1) * N + 1):(vi * N)] .= X[:, c]
            end
            y
        end for c in eachindex(t)
    ]
    return (;
        model=m,
        g,
        sol=(; t, u=us, retcode=:Success),
        boundary=get(summ, "boundary", "periodic"),
    )
end

"""
    run_field_replot(cfg)

`make sim MODE=replot`: redraw spacetime.png (and spacetime.gif with
`simulate_space.gif = true`) of the last `make sim MODE=space` with the same
PARAMS and SET, from its saved CSV files, without simulating again. Use
`simulate_space.t_plot` to show only the last stretch of the run and
`simulate_space.show` to choose the variables drawn.
"""
function run_field_replot(cfg::AbstractDict)
    is_pde(cfg["_model"]) && error(
        "make sim MODE=replot redraws neural fields only: simulate this PDE again with the new plot settings",
    )
    sc = field_sim_settings(cfg)
    options = field_plot_options!(cfg["_model"], sc)
    dir = _field_run_folder(cfg)
    res = read_field_run(cfg, dir)
    spec = get(sc, "set", "")
    out = plot_field_run(res, dir; title=isempty(spec) ? "" : "set $spec", options...)
    if isnothing(out)
        println("Nothing drawn (Plots is not installed, or see the warning above)")
    else
        println("Saved plots in ", dir)
    end
    return out
end

# The folder of a finished run: one from before the folders were renamed is still found
function _field_run_folder(cfg::AbstractDict)
    new = _results_path(cfg, "simulate_space")
    old = _results_path(cfg, "simulate_field"; rename=CLI.old_override)
    return !isdir(new) && isdir(old) ? old : results_dir(cfg, "simulate_space")
end

"Whether `forca replot` can draw the result of a command again: simulations of a neural field."
can_redraw(result) = result isa Tuple && first(result) isa Union{NamedTuple,SheetRun}

"""
    find_regime_sets(cfg)

The sets_by_regime.toml files written for this parameter file by `make
explore MODE=sample` or `MODE=simulate`, newest first: results/<name>*/
sample/ and sim_sample/ (any overrides).
"""
function find_regime_sets(cfg::AbstractDict)
    base = splitext(basename(cfg["_source"]))[1]
    root = cfg["_results_root"]
    isdir(root) || return String[]
    files = String[]
    for d in readdir(root), kind in ("sample", "sim_sample")
        (d == base || startswith(d, base * "__")) || continue
        f = joinpath(root, d, kind, "sets_by_regime.toml")
        isfile(f) && push!(files, f)
    end
    return sort(files; by=mtime, rev=true)
end

"""
    pick_regime_set(cfg, spec)

Parameter values of set `spec` = "label:number" (e.g. "turing_hopf:3",
numbered from 1 in file order) from `simulate_space.sets_file`, or else the
newest sets_by_regime.toml of this parameter file ([`find_regime_sets`](@ref)).
Returns `(values, label, number, file)`.
"""
function pick_regime_set(cfg::AbstractDict, spec)
    parts = split(String(spec), ':')
    length(parts) == 2 || error(
        "simulate_space.set should look like \"turing_hopf:3\" (label:number), got \"$spec\"",
    )
    label, num = String(parts[1]), parse(Int, parts[2])
    file = String(get(_section(cfg, "simulate_space"), "sets_file", ""))
    if isempty(file)
        found = find_regime_sets(cfg)
        isempty(found) && error(
            "No sets_by_regime.toml for this parameter file under $(cfg["_results_root"]): " *
            "run make explore MODE=sample first, or give simulate_space.sets_file=path",
        )
        file = first(found)
    end
    groups = load_regime_sets(file)
    haskey(groups, label) || error(
        "No \"$label\" sets in $file. Labels there: $(join(sort(collect(keys(groups))), ", "))",
    )
    sets = groups[label]
    1 <= num <= length(sets) ||
        error("$file has $(length(sets)) \"$label\" set(s); asked for number $num")
    return sets[num], label, num, file
end

"""
    labelled_state(m, p, fs, label; steady)

The homogeneous steady state that gives parameter set `p` its regime
`label` (as [`regime`](@ref) assigns it: the least unstable state whose
unstable mode types make up the label). `nothing` if none matches. The
label `static` ([`find_static_sets`](@ref)) means a `turing` state, or else one
with other unstable modes besides.
"""
function labelled_state(
    m::Model, p::Parameters, fs::FieldSettings, label; steady=SteadyStateSettings()
)
    states = find_steady_states(m, p; settings=steady)
    best, g = nothing, Inf
    all_modes = [spectra(field_level(m, fs), u, p, fs.ks) for u in states]
    curves = [first.(λs) for λs in all_modes]
    labels = [linear_label(fs.ks, λs; one_way=has_advection(m)) for λs in all_modes]
    matches(l) =
        if label != "static"
            l == label
        elseif "turing" in labels
            l == "turing"
        else
            keeps_label(l, ["turing"])
        end
    for (u, λ, l) in zip(states, curves, labels)
        matches(l) || continue
        gu = maximum(real.(λ))
        if gu < g
            (best, g) = (u, gu)
        end
    end
    return best
end

# The parameter set of `simulate_space.set` ("" = the parameter file's own values),
# printed: (; m, p, fs, state, spec, bank), `state` the steady state its label belongs to
function field_simulation_set!(cfg::AbstractDict, sc::AbstractDict, steady)
    m, p, fs = cfg["_model"], model_params(cfg), field_settings(cfg)
    state = nothing
    spec = String(get(sc, "set", ""))
    bank = nothing
    if startswith(spec, "bank:")
        name = spec[6:end]
        entry, bfile = use_bank_entry!(cfg, name)
        name = current_set_name(cfg, name)
        bank = (; name, file=bfile)
        m, p, fs = cfg["_model"], model_params(cfg), field_settings(cfg)
        println("Bank set \"$name\" ($(get(entry, "label", ""))) from $bfile")
        isempty(get(entry, "note", "")) || println("  ", entry["note"])
        # with the values given on the command line
        for (nm, v) in sort(collect(cfg["parameters"]))
            @printf("  %-10s = %.6g\n", nm, v)
        end
        label = get(entry, "label", "")
        state = isempty(label) ? nothing : labelled_state(m, p, fs, label; steady)
        isnothing(state) || println("Starting from the steady state labelled $label")
    elseif !isempty(spec)
        vals, label, num, file = pick_regime_set(cfg, spec)
        println("Set $label:$num from $file")
        cfg["simulate_space"]["sets_file"] = file   # params_used.toml records which file
        given = Set(
            first(split(replace(ov, r"^parameters\." => ""), '=')) for
            ov in _parameter_overrides(cfg)
        )
        for (nm, v) in sort(collect(vals))
            # name=value on the command line wins, as for a bank set
            if nm in given
                v = getproperty(p, Symbol(nm))
            end
            p = set_param(p, nm, v)
            cfg["parameters"][nm] = v           # so params_used.toml reproduces the run
            @printf("  %-10s = %.6g\n", nm, v)
        end
        state = labelled_state(m, p, fs, label; steady)
        if isnothing(state)
            @warn(
                "No steady state with label $label (check field.k_max / n_k); using which_state"
            )
        else
            println("Starting from the steady state labelled $label")
        end
    end
    if !isnothing(state) && get(sc, "patch_state", "") != ""
        println(
            "For a front, which_state chooses the state outside the middle, not the label"
        )
        state = nothing
    end
    return (; m, p, fs, state, spec, bank)
end

"""
    run_field_simulation(cfg)

`make sim MODE=space`: simulate the field model with `[parameters]`,
`[field]` and `[simulate_space]`; saves results in
results/<name>/simulate_space/. With `simulate_space.set = "bank:name"` the set
saved under that name in the bank ([`bank_add!`](@ref)) is simulated and the
run recorded there. With `simulate_space.set = "turing_hopf:3"`
the parameters of that set from sets_by_regime.toml
([`pick_regime_set`](@ref)) replace `[parameters]`, and the run starts from
the steady state that gave the set its label ([`labelled_state`](@ref)).
Parameter overrides (`kappa=2.5`) apply on top of either kind of set.
"""
function run_field_simulation(cfg::AbstractDict)
    sc, steady = field_sim_settings(cfg), steady_state_settings(cfg)
    (; m, p, fs, state, spec, bank) = field_simulation_set!(cfg, sc, steady)
    options = field_plot_options!(m, sc)
    res = simulate_space(m, p, fs, sc; state, steady)
    dir = results_dir(cfg, "simulate_space")
    title = isempty(spec) ? "" : "set $spec"
    summary = save_field_run(res, dir; title, options...)
    println("Saved results in ", dir)
    if !isnothing(bank)
        rec = bank_record_run!(
            cfg,
            bank.name,
            Dict{String,Any}(
                "date" => Libc.strftime("%Y-%m-%d", time()),
                "end_state" => String(summary.label),
                "k_dom" => Float64(summary.k_dom),
                "dimension" => field_dimension(m),
                "n_x" => res isa SheetRun ? res.g.n : res.g.N,
                "domain_length" => res.g.L,
                "t_end" => Float64(res.sol.t[end]),
                "perturb" => String(res.kind),
                "folder" => dir,
            ),
        )
        println("Recorded the run in ", rec)
    end
    return res, summary
end
