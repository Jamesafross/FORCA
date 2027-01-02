# [3. The Hopf bifurcation](@id tutorial_hopf)

In two dimensions a steady state can lose stability in a new way: a pair of
complex eigenvalues ``\lambda = a \pm i\omega`` crosses the imaginary axis.
Small oscillations of frequency ``\omega`` start to grow, and a **limit
cycle** (a periodic orbit) is born. This is a **Hopf bifurcation** (HB).

The Hopf normal form, written in ``x`` and ``y``, is

```math
\begin{aligned}
\dot x &= \mu x - \omega y + l_1\, x (x^2 + y^2) \\
\dot y &= \omega x + \mu y + l_1\, y (x^2 + y^2)
\end{aligned}
```

The origin is stable for ``\mu < 0`` and unstable for ``\mu > 0``, with
eigenvalues ``\mu \pm i\omega``. In polar coordinates
``\dot r = \mu r + l_1 r^3``: the cycle has radius ``\sqrt{-\mu / l_1}``, so
the pitchfork of tutorial 2 reappears in the amplitude.

## Model file: `expressions`

`examples/hopf/hopf.model.yaml`:

```yaml
name: hopf
description: "Hopf normal form (supercritical for l1 < 0)"
parameters:
  mu: -0.5      # distance from the bifurcation
  omega: 1.0    # frequency
  l1: -1.0      # first Lyapunov coefficient (sign)
variables:
  x: [-2.0, 2.0]
  y: [-2.0, 2.0]
expressions:
  r2: x^2 + y^2
equations:
  x: mu*x - omega*y + l1*x*r2
  y: omega*x + mu*y + l1*y*r2
```

`expressions` defines helper quantities, here ``r^2``, that the equations
can use. They are substituted before Forca differentiates, so the Jacobian
stays exact.

## Settings file: a second parameter

`examples/hopf/hopf.settings.toml`:

```toml
model = "hopf.model.yaml"

[continuation]
param1 = "mu"
range1 = [-1.0, 1.0]
param2 = "l1"
range2 = [-1.0, 1.0]
n_seeds = 3
ds = 0.005
dsmax = 0.02
po_mesh = [20, 4]
```

Two things are new:

- `param2`: every fold and Hopf point found along `param1` is followed in
  the plane `(param1, param2)`, and codimension-two points on those curves
  are detected.
- periodic orbits are on (the default). From every Hopf point Forca follows
  the branch of cycles by orthogonal collocation, with `po_mesh = [20, 4]`
  (20 intervals of degree-4 polynomials over one period: plenty for a
  circle).

## Continue

```
$ make continue PARAMS=examples/hopf/hopf.settings.toml
== Equilibrium branches: 1
  branch 1: H1 hopf at mu = 2.15536e-7  (ω ≈ 1.0)
== Codim-2 curves in (mu, l1): 0 fold, 1 Hopf, 0 switched from codim-2 points
  gh on hopf curve at mu = -5.29396e-23, l1 = 3.66821e-6
== Periodic-orbit branches: 1
```

![Supercritical Hopf bifurcation](../assets/tutorials/hopf.png)

**Left.** The steady state ``x = 0`` is stable (solid) up to the HB point and
unstable (dashed) after it. Each limit cycle is drawn as two dots, the
**maximum and the minimum of ``x`` over the cycle**, as in XPP. Here they
are ``\pm\sqrt{\mu}``. **Filled** dots mean a stable cycle; open dots
(below) an unstable one. Stability comes from the cycle's Floquet
multipliers, which Forca computes along the branch. This is a
**supercritical** Hopf: a small stable cycle grows out of the steady state.

To show the amplitude (max − min) instead:

```
$ make diagram PARAMS=examples/hopf/hopf.settings.toml SET="diagram.orbits=amplitude"
```

`make diagram` only redraws from the saved results, so it takes seconds.

**Right.** The Hopf point followed in ``(\mu, l_1)`` is the line
``\mu = 0``. On it Forca finds a **generalised Hopf (GH, or Bautin)
point** at ``l_1 = 0``, where the Hopf changes from supercritical to
subcritical.

## Subcritical

```
$ make continue PARAMS=examples/hopf/hopf.settings.toml SET="l1=1.0"
```

![Subcritical Hopf bifurcation](../assets/tutorials/hopf_subcritical.png)

Now the cycles exist for ``\mu < 0`` and are **open** (unstable). They
surround the stable steady state and mark the edge of its basin of
attraction. Past the HB point there is no small stable cycle, so a real
system would jump to something far away. Tutorial 7 shows what that
"far away" can be.

Next: [the cusp](@ref tutorial_cusp), a two-parameter picture made of folds.
