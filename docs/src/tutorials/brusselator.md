# [5. The Brusselator](@id tutorial_brusselator)

The first model that is not a normal form: the **Brusselator**, a model of
an autocatalytic chemical reaction with two intermediate concentrations
``x`` and ``y``, fed at rates ``a`` and ``b``:

```math
\begin{aligned}
\dot x &= a - (b + 1)\, x + x^2 y \\
\dot y &= b\, x - x^2 y
\end{aligned}
```

There is one steady state, ``(x, y) = (a, b/a)``. Its Jacobian has trace
``b - 1 - a^2`` and determinant ``a^2 > 0``, so it loses stability at a Hopf
bifurcation at ``b = 1 + a^2``: past it, the concentrations oscillate.
This tutorial checks that Forca finds exactly this, then simulates the
oscillation.

## Files

`examples/brusselator/brusselator.model.yaml`:

```yaml
name: brusselator
description: "Brusselator: supercritical Hopf at b = 1 + a^2"
parameters:
  a: 1.0         # feed concentration of the first reactant
  b: 1.5         # feed concentration of the second reactant
variables:
  x: [0.0, 5.0]
  y: [0.0, 5.0]
equations:
  x: a - (b + 1)*x + x^2*y
  y: b*x - x^2*y
```

`examples/brusselator/brusselator.settings.toml`:

```toml
model = "brusselator.model.yaml"

[continuation]
param1 = "b"
range1 = [1.0, 3.5]
param2 = "a"
range2 = [0.5, 1.5]
n_seeds = 3

[simulate]
t_end = 200.0
t_plot = 50.0
```

The default steps (`ds = 0.01`, `dsmax = 0.1`) suit a range a few units
wide, so they are not set here.

## Continue

```
$ make continue PARAMS=examples/brusselator/brusselator.settings.toml
== Equilibrium branches: 1
  branch 1: H1 hopf at b = 2.00005  (ω ≈ 1.0)
== Codim-2 curves in (b, a): 0 fold, 1 Hopf, 0 switched from codim-2 points
== Periodic-orbit branches: 1
```

![Brusselator](../assets/tutorials/brusselator.png)

- The Hopf point is at ``b = 2.00005``. The formula gives ``1 + a^2 = 2``;
  the small difference is the tolerance of the bisection that locates
  the point. The frequency ``\omega = 1`` is ``\sqrt{\det} = a``.
- The cycles are filled from the start: a supercritical Hopf. Their minimum
  in ``x`` approaches 0 and their maximum grows quickly: these are
  relaxation-like chemical oscillations, far from the small circles of
  tutorial 3.
- The Hopf curve in the ``(b, a)`` plane is the parabola ``b = 1 + a^2``
  (``b = 1.25`` at ``a = 0.5``, ``b = 3.25`` at ``a = 1.5``).

## Simulate

`make sim` integrates the model at the parameters of the settings file,
starting from the steady state plus a small kick along its leading
eigenvector. Past the Hopf point:

```
$ make sim PARAMS=examples/brusselator/brusselator.settings.toml SET="b=2.5"
Leading eigenvalue λ = 0.25 -0.96825i (predicted growth rate 0.25)
Final 50 time units: x in [0.4877, 2.506]
Oscillating: amplitude(x) = 2.018, period ≈ 6.579
```

![Brusselator time series](../assets/tutorials/brusselator_sim.png)

The kick grows (the steady state is unstable) and settles onto the stable
limit cycle. Its range in ``x``, 0.49 to 2.51, and its period, 6.58, match
the cycle that the continuation computed at ``b = 2.51`` (0.48 to 2.53,
period 6.59; see `periodic_orbits.csv`), the pair of green dots there in
the diagram. Because continuation and simulation read the
same settings file, the simulation always runs at exactly the parameters
of the diagram it checks.

Next: [predator and prey](@ref tutorial_predator_prey), a model with
several steady states.
