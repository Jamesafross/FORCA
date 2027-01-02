# [11. The Rössler system: period doubling into chaos](@id tutorial_roessler)

Rössler's three equations are about the simplest with chaos:

```math
\begin{aligned}
\dot x &= -y - z \\
\dot y &= x + a y \\
\dot z &= b + z (x - c)
\end{aligned}
```

with ``b = 0.2`` and ``c = 5.7``. The state spirals outwards in ``(x, y)``, faster for larger ``a``, until ``x`` passes ``c``.
Then ``z`` shoots up and folds it back towards the middle. In [the Lorenz system](@ref tutorial_lorenz) chaos starts next to a subcritical
Hopf point. Here a stable cycle turns into chaos step by step, and Forca can follow the steps.

The files are `examples/roessler/roessler.model.yaml` and `examples/roessler/roessler.settings.toml`:

```toml
model = "roessler.model.yaml"

[continuation]
param1 = "a"
range1 = [0.0, 0.2]
n_seeds = 5
dsmax_po = 0.1
period_doublings = 3

[simulate]
t_end = 2000.0
t_plot = 200.0
initial = [1.0, 1.0, 0.0]
save_every = 0.02
lyapunov = true
```

## Continue: one doubling after another

```
$ make continue PARAMS=examples/roessler/roessler.settings.toml
== Equilibrium branches: 2
  branch 1: H1 hopf at a = 0.00598027  (ω ≈ 1.001)
== Periodic-orbit branches: 4
  from Hopf at a = 0.00598027: period doubling at a = 0.109639 (PD1)
  from PD1: period doubling at a = 0.142997 (PD2)
  from PD2: period doubling at a = 0.152048 (PD3)
  from PD3: period doubling at a = 0.154034 (PD4): not followed: period_doublings is 3
```

![Rössler](../assets/tutorials/roessler.png)

- At the Hopf point H1 the steady state near the origin loses stability, and a stable cycle grows from it. (The other steady state,
  at ``x \approx 5.7``, is unstable throughout.)
- At PD1 one Floquet multiplier of that cycle passes ``-1``. A small push away from the cycle comes back on the other side after one turn,
  and on the same side after two. The cycle goes on, unstable, and a stable one that closes only after two turns branches off.
- Forca switches onto that cycle, follows it to its own period doubling PD2, switches again, and so on. `period_doublings = 3`
  (the default) stops after periods 2, 4 and 8. PD4, where period 16 starts, is found but not followed.

The doublings come ever closer together. The gaps between them are 0.03336, 0.00905 and 0.00199, and each is 3.7 and then 4.6 times
smaller than the one before. For very many systems this ratio tends to the same number, Feigenbaum's 4.669. So infinitely many
doublings fit below a finite value of ``a``: if the ratio stays at 4.669, the rest add up to ``0.00199/3.669 = 0.0005``, and they end at ``a \approx 0.1546``.

`make continue MODE=cycle` gives the same cycles, with a summary of each branch and a figure that names the points:

![The cycles and their period doublings](../assets/tutorials/roessler_cycles.png)

`period_doublings = 4` would follow period 16 too, but each one takes twice the mesh of the one before, and following more adds little.

## What lies beyond: a simulation

Past the last doubling every cycle found here is unstable, but continuation does not say where the system goes instead. That takes a simulation:

```
$ make sim PARAMS=examples/roessler/roessler.settings.toml
Final 200 time units: x in [-9.101, 11.43]
Oscillating: amplitude(x) = 20.53, period ≈ 5.872
Largest Lyapunov exponent: 0.0746 (positive, so nearby runs separate: chaos)
```

![Rössler, a = 0.2](../assets/tutorials/roessler_sim.png)

The turns look alike but never repeat, and an irregular time series alone does not prove chaos: it could be a long cycle or a
torus. The **largest Lyapunov exponent** ``\lambda`` tells them apart. It is the rate at which a tiny difference between two runs grows,
``\delta(t) \sim \delta(0)\, e^{\lambda t}``. It is negative on a steady state, zero on a cycle and
positive in chaos, where the difference doubles every ``\ln 2/\lambda \approx 10`` time units, less than two turns. `lyapunov = true` asks for
it. The number is an average along the run and settles slowly: 0.075 here, 0.072 with ``t_\text{end} = 20000``, and
0.0714 in the literature. This is numerical evidence for chaos, not a proof.

## Both in one figure

This script reads the saved diagram, and for 601 values of ``a`` it simulates the system, keeps every maximum of ``x``
and measures the Lyapunov exponent. It takes a few minutes. Save it as `chaos.jl` and run `julia --project=cli -t auto chaos.jl`:

```julia
using Forca, Plots

m = load_model("examples/roessler/roessler.model.yaml")
d = load_results("results/roessler/continuation")
as = range(0.1, 0.2; length=601)

# every maximum of x on the attractor, and the Lyapunov exponent, for each a
function attractor(a)
    p = Forca.set_param(model_params(m), "a", a)
    sol = simulate(m, p, [1.0, 1.0, 0.0], (0.0, 1000.0); save_every=0.02)
    x = sol[1, sol.t .> 600]
    peaks = [x[i] for i in 2:(length(x) - 1) if x[i - 1] < x[i] >= x[i + 1]]
    return peaks, lyapunov_exponent(m, p, sol.u[end]; t_end=1000.0, t_start=0.0)
end
found = Vector{Any}(undef, length(as))
Threads.@threads for i in eachindex(as)
    found[i] = attractor(as[i])
end

top = plot(; ylabel="maxima of x", ylims=(2, 13), legend=:bottomleft)
dots = [(a, peak) for (a, (peaks, _)) in zip(as, found) for peak in peaks]
scatter!(top, dots; ms=0.7, msw=0, color=:gray40, label="")
for (name, colour) in ("H1" => :red, "PD1" => :orange, "PD2" => :green, "PD3" => :blue)
    b = d["branches"]["cycle_$name"]
    plot!(top, b["param"], b["max"]["x"]; color=colour, lw=1.5, label="cycle_$name")
end
doublings = [q["param"] for q in values(d["points"]) if q["type"] == "period_doubling"]
vline!(top, doublings; color=:black, ls=:dot, label="period doublings")
bottom = plot(as, last.(found); xlabel="a", ylabel="Lyapunov exponent", color=:black, label="")
hline!(bottom, [0.0]; color=:gray, ls=:dash, label="")
plot(top, bottom; layout=(2, 1), xlims=(0.1, 0.2), size=(800, 700), dpi=150)
savefig("chaos.png")
```

![The cascade and chaos](../assets/tutorials/roessler_chaos.png)

Top: every maximum of ``x`` on the attractor (grey), with the largest maximum of each cycle that Forca followed (lines) and the period doublings
(dotted). Bottom: the Lyapunov exponent.

- Up to the first doubling all maxima have the same height, then there are two heights, four and eight. The grey branches split exactly at the doublings that the continuation found, and
  each new cycle takes over where the one before becomes unstable. (`results.json` has the largest and the smallest value of a cycle, not every maximum, so only the
  top branch has lines.)
- The exponent is zero, to the accuracy of these short runs, up to ``a \approx 0.1546``, where the doublings pile up. Beyond that it is positive: chaos.
- The unstable cycles go on through the chaotic range. A simulation never shows them, because nothing stays near them; continuation does.
- Chaos is not everywhere beyond that point. In windows such as the one from ``a \approx 0.184`` to 0.193 the exponent falls back to zero: a stable cycle of
  three turns appears, and goes through period doublings of its own. It does not branch off the cycles from H1, so Forca does not find it here.

## Where next

- [Period doubling](@ref period_doubling) says how the switch works in practice, and what is not followed.
- [Simulation](../simulation.md) has every option of `make sim`.
