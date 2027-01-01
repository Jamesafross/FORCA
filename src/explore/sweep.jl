# sweep.jl
# The bifurcation analysis repeated over a list of values of another parameter
# (make explore MODE=sweep).

"""
    sweep_values(sw)

Values of the swept parameter from `[sweep]`: `values = [...]`, or
`range = [lo, hi]` with `n` points.
"""
function sweep_values(sw)
    return if haskey(sw, "values")
        Float64.(sw["values"])
    else
        collect(
            range(
                Float64(sw["range"][1]),
                Float64(sw["range"][2]);
                length=Int(get(sw, "n", 5)),
            ),
        )
    end
end

"""
    run_sweep(cfg)

`make explore MODE=sweep`: for each value of `[sweep] param3`, run the
continuation explorer with `[continuation]` (periodic orbits off unless
`sweep.periodic_orbits = true`). Saves curves.csv (every fold / Hopf curve
point with its param3 value) and codim2_points.csv (where each codim-2
point sits as param3 changes; one appearing or vanishing between two values
hints at a codim-3 point) in results/<name>/sweep/.
"""
function run_sweep(cfg::AbstractDict)
    m, p0 = cfg["_model"], model_params(cfg)
    sw = cfg["sweep"]
    name3 = sw["param3"]
    vals = sweep_values(sw)
    e = cfg["continuation"]
    s1, s2 = e["param1"], e["param2"]
    settings = continuation_settings(cfg)
    settings = setproperties(
        settings; periodic_orbits=Bool(get(sw, "periodic_orbits", false))
    )
    runs = Any[]
    for (i, v) in enumerate(vals)
        @printf("[%d/%d] %s = %.6g\n", i, length(vals), name3, v)
        res = explore(
            m,
            set_param(p0, name3, v);
            param1=s1,
            range1=_range_of(e, "range1"),
            param2=s2,
            range2=_range_of(e, "range2"),
            settings,
            steady=steady_state_settings(cfg),
        )
        push!(runs, (value=v, res=res))
        @printf(
            "        %d fold curve(s), %d Hopf curve(s), codim-2 points: %s\n",
            length(res.folds),
            length(res.hopfs),
            if isempty(res.codim2_points)
                "none"
            else
                join(string.(getfield.(res.codim2_points, :type)), ", ")
            end
        )
    end
    dir = results_dir(cfg, "sweep")
    sym1 = Symbol(s1)
    write_csv(
        joinpath(dir, "curves.csv"),
        [name3, "kind", "curve", s1, s2],
        (
            (sig(r.value, 8), kind, i, sig(x, 8), sig(y, 8)) for r in runs for
            (kind, curves) in ((:fold, r.res.folds), (:hopf, r.res.hopfs)) for
            (i, c) in enumerate(curves) for (x, y) in zip(getproperty(c, sym1), c.param)
        ),
    )
    write_csv(
        joinpath(dir, "codim2_points.csv"),
        [name3, "type", "on", s1, s2],
        (
            (sig(r.value, 8), q.type, q.on, sig(q.p1, 8), sig(q.p2, 8)) for r in runs for
            q in r.res.codim2_points
        ),
    )
    save_plot(
        :sweep,
        (;
            runs,
            name3,
            param1=s1,
            param2=s2,
            range1=_range_of(e, "range1"),
            range2=_range_of(e, "range2"),
        ),
        joinpath(dir, "curves.png"),
    )
    println("Saved results in ", dir)
    return runs
end
