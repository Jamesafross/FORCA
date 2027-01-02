# [6. Predator and prey](@id tutorial_predator_prey)

The Rosenzweig–MacArthur model: prey ``x`` grow logistically up to a
carrying capacity ``K``; predators ``y`` eat them at a rate that saturates
when prey are plentiful (a Holling type II response), convert food into
offspring with efficiency ``b`` and die at rate ``d``. In dimensionless form:

```math
\begin{aligned}
\dot x &= x\,(1 - x/K) - \frac{x y}{1 + x} \\
\dot y &= b\,\frac{x y}{1 + x} - d\, y
\end{aligned}
```

The example project [rabbits and foxes](@ref project_rabbits_foxes) has the
simpler model in which predators never get full. Its populations always settle;
here they can cycle.

It has three steady states: extinction ``(0, 0)``, prey only ``(K, 0)``, and
coexistence at ``x^* = d/(b - d)``. Making the environment richer
(increasing ``K``) has a famous effect, the **paradox of enrichment**:

1. at ``K = x^*`` predators can invade: the coexistence state crosses the
   prey-only state (a **transcritical** bifurcation);
2. at ``K = (b + d)/(b - d)`` the coexistence state loses stability at a
   Hopf bifurcation, and populations start to cycle, with ever deeper
   crashes as ``K`` grows.

With ``b = 1`` and ``d = 0.4``: ``x^* = 0.667`` and the Hopf point is at
``K = 2.333``.

## Files

`examples/predator-prey/predator-prey.model.yaml`:

```yaml
name: predator-prey
description: "Rosenzweig–MacArthur predator–prey: transcritical and Hopf (paradox of enrichment)"
parameters:
  K: 1.5         # prey carrying capacity
  b: 1.0         # predator conversion efficiency
  d: 0.4         # predator death rate
variables:
  x: [0.0, 5.0]        # prey
  y: [0.0, 5.0]        # predator
expressions:
  feeding: x*y/(1 + x)
equations:
  x: x*(1 - x/K) - feeding
  y: b*feeding - d*y
```

The expression `feeding` (prey eaten per unit time) appears in both
equations, so it is written once.

`examples/predator-prey/predator-prey.settings.toml` continues in ``K``, follows the Hopf
point in ``d``, and draws the predator ``y``:

```toml
model = "predator-prey.model.yaml"

[continuation]
param1 = "K"
range1 = [0.2, 5.0]
param2 = "d"
range2 = [0.1, 0.9]
n_seeds = 5

[diagram]
y = "y"
```

## Several steady states

```
$ make check PARAMS=examples/predator-prey/predator-prey.settings.toml
3 steady state(s):
  1:  x = -1.3545e-19  y = -2.4756e-19   growth = +1  UNSTABLE (real)
  2:  x = 0.66667  y = 0.92593   growth = -0.1111  stable
  3:  x = 1.5  y = -2.4204e-13   growth = +0.2  UNSTABLE (real)
```

All three are found (the tiny numbers are zeros to rounding). At
``K = 1.5`` coexistence is stable and the other two are saddles.

## Continue

```
$ make continue PARAMS=examples/predator-prey/predator-prey.settings.toml
== Equilibrium branches: 3
  branch 2: B2 bp at K = 0.666677
  branch 3: B1 bp at K = 0.666672
  branch 3: H1 hopf at K = 2.33334  (ω ≈ 0.414)
== Codim-2 curves in (K, d): 0 fold, 1 Hopf, 0 switched from codim-2 points
== Periodic-orbit branches: 1
```

![Predator–prey](../assets/tutorials/predator_prey.png)

- Three branches: extinction and prey only both lie at ``y = 0``;
  coexistence rises out of ``y = 0`` at ``K = 0.667``.
- The transcritical bifurcation is reported as a **BP** on both branches
  that cross there. Below it the coexistence state has ``y < 0``: it still
  exists mathematically (Forca follows it) but is not a population. The
  `[0.0, 5.0]` ranges only steer where the search starts. Writing a
  variable with `positive: true` (see [Model files](../model_files.md)) keeps only
  steady states where it is strictly positive, which here would also drop
  extinction and prey only, so this model leaves it out.
- The Hopf point at ``K = 2.333`` is supercritical. The predator cycles
  swing between nearly 0 and a peak that keeps growing with ``K``: the
  richer the prey's environment, the closer the predators come to
  extinction in each cycle.
- In ``(K, d)`` the Hopf curve is ``K = (b + d)/(b - d)``, i.e.
  ``d = (K - 1)/(K + 1)``: ``d = 0.5`` at ``K = 3``. Below the curve,
  populations cycle.

Next: [the Morris–Lecar neuron](@ref tutorial_morris_lecar), where the Hopf
bifurcation is subcritical and the cycles fold back.
