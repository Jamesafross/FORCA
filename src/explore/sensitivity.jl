# sensitivity.jl
# How far each bifurcation moves for a 1 % change of each parameter
# (make explore MODE=sensitivity).

"""
    sensitivity(level, p, param1, range1; parameters, rel_step = 0.01, n_grid = 300)

Locate every bifurcation along `param1` in `range1` with
[`locate_events`](@ref), then for every parameter θ in `parameters`
re-locate each event at θ(1 ± rel_step) and take a central difference.
Returns `(events, table)`; `table` rows are `(event, parameter, value,
dparam, shift_per_percent)`: d(event location)/dθ and how far the event
moves in `param1` units when θ increases by 1 % (θ = 0: by +0.01).
"""
function sensitivity(
    L::Level, p::Parameters, param1, range1; parameters=nothing, rel_step=0.01, n_grid=300
)
    m = L.model
    names = if isnothing(parameters)
        [k for k in user_parameters(m) if k != Symbol(param1)]
    else
        [Symbol(x) for x in parameters if Symbol(x) != Symbol(param1)]
    end
    events = locate_events(L, p, param1, range1; n=n_grid)
    width = 5 * (range1[2] - range1[1]) / n_grid
    table = NamedTuple[]
    for (ie, e) in enumerate(events), θ in names
        θ0 = getproperty(p, θ)
        isfinite(θ0) || continue
        δ = iszero(θ0) ? rel_step : rel_step * abs(θ0)
        xp = relocate_event(L, set_param(p, θ, θ0 + δ), param1, e, width)
        xm = relocate_event(L, set_param(p, θ, θ0 - δ), param1, e, width)
        d = (xp - xm) / (2δ)
        unit = iszero(θ0) ? 0.01 : 0.01 * abs(θ0)
        push!(
            table, (event=ie, parameter=θ, value=θ0, dparam=d, shift_per_percent=d * unit)
        )
    end
    sort!(
        table;
        by=r -> (r.event, -abs(isnan(r.shift_per_percent) ? Inf : r.shift_per_percent)),
    )
    return events, table
end

"""
    run_sensitivity(cfg)

`make explore MODE=sensitivity`: sensitivity scan with `[continuation]`
(param1, range1) and `[sensitivity]` (`parameters = "all"` or a list,
`rel_step`, `n_grid`, `level = "point"` or `"space"`). Saves
sensitivity.csv in results/<name>/sensitivity/.
"""
function run_sensitivity(cfg::AbstractDict)
    p = model_params(cfg)
    e = _section(cfg, "continuation")
    sc = _section(cfg, "sensitivity")
    pars = get(sc, "parameters", "all")
    L = level_from_config(cfg, String(get(sc, "level", "point")))
    s1, range1 = e["param1"], _range_of(e, "range1")
    events, table = sensitivity(
        L,
        p,
        s1,
        range1;
        parameters=pars == "all" ? nothing : pars,
        rel_step=Float64(get(sc, "rel_step", 0.01)),
        n_grid=Int(get(sc, "n_grid", 300)),
    )
    dir = results_dir(cfg, "sensitivity")
    isempty(events) && println("No bifurcations of steady states found for $s1 in $range1.")
    for (ie, ev) in enumerate(events)
        @printf(
            "\nEvent %d: %s at %s = %.6g  (ω ≈ %.4g, k ≈ %.4g)\n",
            ie,
            ev.type,
            s1,
            ev.param,
            ev.ω,
            ev.k
        )
        println("  parameter      shift in $s1 per +1%")
        for r in filter(r -> r.event == ie, table)[1:min(end, 10)]
            @printf("  %-12s  %+.4g\n", r.parameter, r.shift_per_percent)
        end
    end
    header = "event,type,location,omega,k,parameter,value,dlocation_dparam,shift_per_percent"
    rows = map(table) do r
        ev = events[r.event]
        return (
            r.event,
            ev.type,
            sig(ev.param, 10),
            sig(ev.ω, 6),
            sig(ev.k, 6),
            r.parameter,
            sig(r.value, 10),
            sig(r.dparam, 6),
            sig(r.shift_per_percent, 6),
        )
    end
    write_csv(joinpath(dir, "sensitivity.csv"), [header], rows)
    save_plot(:sensitivity, (; events, table, param=s1), joinpath(dir, "sensitivity.png"))
    println("\nSaved results in ", dir)
    return events, table
end
