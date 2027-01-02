# [4. The cusp](@id tutorial_cusp)

```math
\dot x = h + r x - x^3
```

For ``r > 0`` the curve of steady states is S-shaped in ``h``: three steady
states between two folds, one outside them. That gives **hysteresis**:
increase ``h`` and ``x`` stays on the lower branch until the upper fold,
then jumps up; decrease ``h`` and it stays up until the lower fold. As ``r``
decreases the two folds move together and vanish at a **cusp point**.

## Files

`examples/cusp/cusp.model.yaml`:

```yaml
name: cusp
description: "cusp normal form, dx/dt = h + r x - x^3"
parameters:
  h: 0.0         # symmetry-breaking parameter
  r: 1.0         # bifurcation parameter
variables:
  x: [-3.0, 3.0]
equations:
  x: h + r*x - x^3
```

`examples/cusp/cusp.settings.toml` continues in `h` and follows the folds in `r`:

```toml
model = "cusp.model.yaml"

[continuation]
param1 = "h"
range1 = [-2.0, 2.0]
param2 = "r"
range2 = [-1.0, 2.0]
n_seeds = 5
ds = 0.005
dsmax = 0.02
periodic_orbits = false
```

## Continue

```
$ make continue PARAMS=examples/cusp/cusp.settings.toml
== Equilibrium branches: 1
  branch 1: F2 fold at h = 0.3849
  branch 1: F1 fold at h = -0.3849
== Codim-2 curves in (h, r): 1 fold, 0 Hopf, 0 switched from codim-2 points
  cusp on fold curve at h = -5.04514e-7, r = 0.000119771
```

![The cusp](../assets/tutorials/cusp.png)

**Left.** The S-shaped branch at ``r = 1``: stable, unstable between the two
LP points, stable again. The folds are at ``h = \pm 2 (r/3)^{3/2} =
\pm 0.3849``, exactly as Forca finds.

**Right.** Each fold, followed in ``(h, r)``, traces one side of the curve
``h = \pm 2 (r/3)^{3/2}``. Both sides are one curve, which is why Forca
reports a single fold curve: the second fold was already on it and was not
followed again. The two sides meet at the cusp point **CP** at
``h = r = 0`` (to the accuracy of the continuation step). Inside the wedge
there are three steady states and hysteresis; outside it, one.

This is how to read any two-parameter diagram: each curve is where one
bifurcation happens, and the curves divide the plane into regions with the
same behaviour.

Next: [the Brusselator](@ref tutorial_brusselator), a real model with a
Hopf bifurcation.
