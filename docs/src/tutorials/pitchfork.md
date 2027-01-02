# [2. The pitchfork](@id tutorial_pitchfork)

```math
\dot x = \mu x + l\, x^3
```

``x = 0`` is a steady state for every ``\mu``. It is stable for
``\mu < 0`` and unstable for ``\mu > 0``. At ``\mu = 0`` two more steady
states, ``x = \pm\sqrt{-\mu / l}``, branch off it. This is a **pitchfork**,
typical of systems with a symmetry (here ``x \to -x``).

The sign of ``l`` decides which kind:

- ``l = -1``, **supercritical**: the new states exist for ``\mu > 0`` and
  are stable. The system moves smoothly onto one of them.
- ``l = +1``, **subcritical**: the new states exist for ``\mu < 0`` and are
  unstable. Past ``\mu = 0`` nothing nearby is stable and the system jumps
  away.

## Model and settings files

`examples/pitchfork/pitchfork.model.yaml`:

```yaml
name: pitchfork
description: "pitchfork normal form, dx/dt = mu x + l x^3"
parameters:
  mu: -0.5       # bifurcation parameter
  l: -1.0        # -1: supercritical, +1: subcritical
variables:
  x: [-2.0, 2.0]
equations:
  x: mu*x + l*x^3
```

Comments start with `#`, as anywhere in YAML. `examples/pitchfork/pitchfork.settings.toml`
is the same as the fold's, with `model = "pitchfork.model.yaml"`.

## Supercritical

```
$ make continue PARAMS=examples/pitchfork/pitchfork.settings.toml
== Equilibrium branches: 2
  branch 1: B1 bp at mu = 2.15536e-7
== Periodic-orbit branches: 0
```

![Supercritical pitchfork](../assets/tutorials/pitchfork.png)

Two branches: ``x = 0`` and the parabola ``\mu = x^2`` through both new
states. Where they cross, Forca marks a **BP** (branch point): an
eigenvalue passes through zero, as at a fold, but here the branch does not
turn round, it crosses another one.

## Subcritical: change a parameter with `SET`

There is no need for a second file to flip the sign of ``l``:

```
$ make continue PARAMS=examples/pitchfork/pitchfork.settings.toml SET="l=1.0"
```

`SET` overrides any model parameter (or any setting, as
`continuation.range1=[-2.0,2.0]`) for this run. The results go to their own
folder, `results/pitchfork__l=1.0/continuation/`, so nothing is
overwritten.

![Subcritical pitchfork](../assets/tutorials/pitchfork_subcritical.png)

Now the side branches are dashed (unstable) and lie at ``\mu < 0``.

## Fold or branch point?

Both are a real eigenvalue crossing zero. Forca calls it a **fold (LP)**
when the branch turns round in the parameter there (tutorial 1) and a
**branch point (BP)** when the branch carries on through it, as here.
Folds are followed in a second parameter (tutorial 4); branch points are not.

Next: [the Hopf bifurcation](@ref tutorial_hopf), where a pair of complex
eigenvalues crosses instead, and oscillations are born.
