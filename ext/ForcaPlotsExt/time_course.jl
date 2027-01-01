# time_course.jl
# A point model in time, and a field on a ring in space and time.

# Point-model time series
function figure(::Val{:timeseries}, d)
    m, sol = d.model, d.sol
    t = sol.t
    w = findall(>=(t[end] - d.t_plot), t)
    rec = m.record
    idx = [variable_index(m, r) for r in rec]
    whole = length(w) == length(t)      # the window is the whole run: one panel shows both
    panels = Any[plot(
        t[w],
        reduce(hcat, [sol[i, w] for i in idx]);
        label=permutedims(string.(rec)),
        xlabel="t",
        title=whole ? "whole run" : "final $(d.t_plot) time units",
    )]
    length(idx) >= 2 && push!(
        panels,
        plot(
            sol[idx[1], w],
            sol[idx[2], w];
            xlabel=string(rec[1]),
            ylabel=string(rec[2]),
            label="",
            title="phase plane",
        ),
    )
    whole || push!(
        panels,
        plot(
            t,
            sol[idx[1], :];
            xlabel="t",
            ylabel=string(rec[1]),
            label="",
            title="whole run",
        ),
    )
    n = length(panels)
    return plot(
        panels...; layout=(1, n), size=(n == 1 ? 700 : 467 * n, 400), margin=5Plots.mm
    )
end

# Field simulation: space-time plots of the variables drawn, and the end of the first one
function figure(::Val{:spacetime}, d)
    d.res isa Forca.SheetRun && return figure(Val(:sheet), d)
    res, m = d.res, d.res.model
    g, N = res.g, res.g.N
    t = res.sol.t
    panels = Any[]
    vars = _drawn(d)
    for r in vars
        i = Forca.field_index(m, r)
        X = reduce(hcat, [y[((i - 1) * N + 1):(i * N)] for y in res.sol.u])
        push!(
            panels,
            heatmap(
                g.x, t, X'; xlabel="x", ylabel="t", title="$r(x, t)", _colours(m, r)...
            ),
        )
    end
    i1 = Forca.field_index(m, vars[1])
    fin = res.sol.u[end][((i1 - 1) * N + 1):(i1 * N)]
    push!(
        panels,
        plot(
            g.x,
            fin;
            xlabel="x",
            label="",
            title="final profile of $(vars[1])",
            _profile_style(m, vars[1])...,
        ),
    )
    push!(
        panels,
        plot(
            t,
            [sum(y[((i1 - 1) * N + 1):(i1 * N)]) / N for y in res.sol.u];
            xlabel="t",
            label="",
            title="spatial mean of $(vars[1])",
        ),
    )
    rows = cld(length(panels), 2)
    return plot(panels...; layout=(rows, 2), size=(1100, 400rows), plot_title=d.title)
end
