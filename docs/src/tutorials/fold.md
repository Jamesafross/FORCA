# [1. The fold](@id tutorial_fold)

The simplest bifurcation there is: one variable ``x``, one parameter ``\mu``,

```math
\dot x = \mu - x^2 .
```

For ``\mu < 0`` there is no steady state. For ``\mu > 0`` there are two,
``x = \pm\sqrt{\mu}``: the upper one is stable and the lower one unstable.
They are born together at ``\mu = 0``, in a **fold** (also called a
saddle-node or limit point, LP).

## The model file

A model is a YAML file. This one is `examples/fold/fold.model.yaml`:

```yaml
name: fold
description: "saddle-node normal form, dx/dt = mu - x^2"
parameters:
  mu: 1.0
variables:
  x: [-3.0, 3.0]
equations:
  x: mu - x^2
```

- `parameters` lists every parameter with its default value.
- `variables` lists the state variables. `[-3.0, 3.0]` is where Forca
  starts looking for steady states; it is not a hard limit.
- `equations` gives ``\dot x`` for each variable, written as you would on
  paper (`^` for powers, `*` for products).

To make your own model, copy this file and its settings file (below), and
change both.

## The settings file

Every command reads a settings file: which model, any parameter values that
differ from the model's defaults, and the settings of each command. This one is
`examples/fold/fold.settings.toml`:

```toml
model = "fold.model.yaml"

[continuation]
param1 = "mu"
range1 = [-1.0, 1.0]
n_seeds = 3
ds = 0.005
dsmax = 0.02
periodic_orbits = false
```

`param1` is the parameter on the horizontal axis and `range1` its range.
Forca looks for steady states at `n_seeds` values of `mu` spread over the
range and follows each one. `ds` and `dsmax` are the first and the largest
continuation step; the range here is only 2 units wide, so small steps give
a smooth curve. There are no cycles to look for in one dimension, hence
`periodic_orbits = false`.

## What steady states are there?

`make check` finds every steady state at the current parameter values and
says whether each is stable:

```
$ make check PARAMS=examples/fold/fold.settings.toml
Model("fold": 1 variables, 1 parameters)
  saddle-node normal form, dx/dt = mu - x^2
2 steady state(s):
  1:  x = -1   growth = +2  UNSTABLE (real)
  2:  x = 1   growth = -2  stable
```

`growth` is the real part of the leading eigenvalue of the Jacobian: negative
means small perturbations decay. With ``\mu = 1`` this is exactly
``x = \pm 1``. `SET` changes a value for one run only:
`make check PARAMS=examples/fold/fold.settings.toml SET="mu=-1.0"` finds no steady
states at all.

## Continue

```
$ make continue PARAMS=examples/fold/fold.settings.toml
== Equilibrium branches: 1
  branch 1: F1 fold at mu = -4.03675e-13
== Periodic-orbit branches: 0

Saved results in results/fold/continuation
(results.json there has every branch and bifurcation in one file)
```

Forca found one branch of steady states with a fold at ``\mu = 0`` (to
machine precision), as expected. It also drew the diagram,
`results/fold/continuation/diagram.png`:

![Bifurcation diagram of the fold](../assets/tutorials/fold.png)

Read it the way you would read an XPP/AUTO diagram:

- the **thick solid** line is the stable steady state ``x = +\sqrt{\mu}``;
- the **dashed** line is the unstable one, ``x = -\sqrt{\mu}``;
- **LP** marks the fold where they meet.

## The results folder

`results/fold/continuation/` also holds the numbers behind the picture:

| file | contents |
|---|---|
| `summary.txt` | the table printed above |
| `results.json` | everything in one file, for [Python or any other program](@ref using_results) |
| `equilibria.csv` | every point of every branch: `branch, mu, x, stable` |
| `special_points.csv` | the fold (and any other special points) |
| `params_used.toml` | the exact settings, to rerun with `PARAMS=` |

## From Julia

Everything `make` does is a Julia function:

```julia
using Forca
m = load_model("examples/fold/fold.model.yaml")
p = model_params(m; mu = 1.0)
find_steady_states(m, p)             # the two steady states
res = explore(m, p; param1 = "mu", range1 = (-1.0, 1.0))
summarize(res)
d = results_dict(res)                # every branch and bifurcation as a dictionary
save_results(res, "fold.json")       # and as a file
```

Next: [the pitchfork](@ref tutorial_pitchfork), where a branch splits
instead of turning round.
