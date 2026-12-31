# [An example project: rabbits and foxes](@id project_rabbits_foxes)

This page goes through a complete, small Forca project: one model file and one
parameter file, for two animals. At the end you copy it and turn it into your
own. It needs Forca installed with `make setup` and `make install`
([Getting started](../getting_started.md)).

Rabbits ``R`` are the prey and foxes ``F`` the predator:

```math
\begin{aligned}
\dot R &= r R \left(1 - \frac{R}{K}\right) - a R F \\
\dot F &= b\, a R F - m F
\end{aligned}
```

Without foxes, the rabbits grow until there are ``K`` of them. Foxes catch
rabbits at the rate ``a R F``, have ``b`` young for each rabbit eaten, and die
at the rate ``m``. The question is when the foxes die out.

## The folder

```
projects/example-rabbits-foxes/
  README.md
  models/rabbits-foxes.yaml       the equations
  params/rabbits-foxes.toml       parameter values, and what to do with them
```

`models/rabbits-foxes.yaml` is the model:

```yaml
name: rabbits-foxes
description: "rabbits and foxes (prey and predator): when do the foxes die out?"
parameters:
  r: 1.0       # growth rate of the rabbits
  K: 1.0       # rabbits that the grass can feed
  a: 2.0       # how fast foxes catch rabbits
  b: 0.5       # new foxes for each rabbit eaten
  m: 0.2       # death rate of the foxes
variables:
  R: [0.0, 1.5]
  F: [0.0, 1.5]
equations:
  R: r*R*(1 - R/K) - a*R*F
  F: b*a*R*F - m*F
```

`[0.0, 1.5]` is where Forca looks for steady states.

`params/rabbits-foxes.toml` says which model to use and holds the settings of
each command, one section per command:

```toml
model = "../models/rabbits-foxes.yaml"

[parameters]             # replace the defaults of the model file
m = 0.2

[continuation]           # forca continue
param1 = "m"             # horizontal axis of the diagram
range1 = [0.1, 1.5]
dsmax = 0.02             # small steps: the range is only 1.4 wide

[diagram]
y = "F"                  # vertical axis: the foxes
ylims = [-0.05, 0.5]     # hide F < 0, which means nothing for foxes

[simulate]               # forca sim
initial = [0.5, 0.1]     # rabbits and foxes at the start
t_end = 150.0
t_plot = 150.0
```

## Step 1: choose the project

```
$ forca use rabbits-foxes
Parameter file: …/projects/example-rabbits-foxes/params/rabbits-foxes.toml
Results go to:  …/results
```

Forca remembers this file, so the commands below need no file name and work
from any folder.

## Step 2: what are the steady states?

```
$ forca check
3 steady state(s):
  1:  R = 0  F = 0   growth = +1  UNSTABLE (real)
  2:  R = 0.2  F = 0.4   growth = -0.1  stable
  3:  R = 1  F = 0   growth = +0.8  UNSTABLE (real)
```

There are three: no animals, both together, and rabbits only. Only the second
is stable. In the other two, a few animals that wander in will multiply.

Write `name=value` to change a parameter for one run. The file stays as it is.
Here the foxes die faster:

```
$ forca check m=1.25
  …
  2:  R = 1  F = 0   growth = -0.25  stable
  3:  R = 1.25  F = -0.125   growth = +0.2135  UNSTABLE (real)
```

Now rabbits only is the stable state. The state with both has a negative number
of foxes, so it means nothing here. (A value like `-4e-11` in the list is zero,
to the accuracy of the solver.)

## Step 3: where do the foxes die out?

```
$ forca continue
== Equilibrium branches: 3
  branch 2: B1 bp at m = 1.0
  branch 3: B2 bp at m = 1.0
== Periodic-orbit branches: 0

Saved results in …/results/rabbits-foxes/continuation
(results.json there has every branch and bifurcation in one file)
```

This follows the steady states as ``m`` changes and draws `diagram.png` in
that folder:

![Bifurcation diagram of the rabbits and foxes](../assets/projects/rabbits_foxes.png)

Solid lines are stable, dashed lines unstable. The sloping line is the state
with both animals: the faster the foxes die, the fewer there are, until none
are left at ``m = 1``. There it crosses the rabbits-only state (``F = 0``), and
the two swap stability. This is **BP**, a branch point. It is listed twice
because both branches pass through it.

By hand: foxes can live on ``K`` rabbits only if they are born faster than they
die, ``a b K > m``. With ``a = 2``, ``b = 0.5`` and ``K = 1`` that is ``m < 1``.

## Step 4: watch it in time

```
$ forca sim
Final 150 time units: R in [0.1161, 0.6288]
Settled to a steady state: R = 0.2
```

![Rabbits and foxes over time](../assets/projects/rabbits_foxes_sim.png)

The rabbits increase first, and the foxes follow. Then there are too many foxes,
the rabbits drop, and the foxes drop after them. Each swing is smaller than the
last, and both settle at the stable state of step 2.

With `forca sim m=1.2` the foxes die out and the rabbits fill the space.

`--option value` changes a setting for one run, as `name=value` does for a
parameter. This starts with many foxes and few rabbits, and ends at the same
place:

```
$ forca sim --initial 0.1,0.8
Settled to a steady state: R = 0.2
```

## Where the results are

Each run has its own folder, named after the parameter file and what you
changed:

```
results/
  rabbits-foxes/continuation/        diagram.png, summary.txt, equilibria.csv, …
  rabbits-foxes/simulate/            timeseries.png, timeseries.csv
  rabbits-foxes__m=1.2/simulate/
```

Each also holds `params_used.toml`, the complete settings of that run. It is a
parameter file itself, so `forca sim -p …/params_used.toml` repeats the run.

## Make it your own

Copy the folder to wherever you keep your work, and rename the two files:

```
cp -r projects/example-rabbits-foxes ~/lake
cd ~/lake
mv models/rabbits-foxes.yaml models/lake.yaml
mv params/rabbits-foxes.toml params/lake.toml
```

1. In `models/lake.yaml`, write your own `parameters`, `variables` and
   `equations`.
2. In `params/lake.toml`, change the `model` line to `"../models/lake.yaml"`,
   and set `param1` and `range1` to the parameter you want to vary. Remove the
   `[diagram]` section and the `initial` line, or change them to fit your
   variables. Without `initial`, a simulation starts next to a steady state.
3. Choose it and check it:

```
forca use ~/lake/params/lake.toml
forca check
```

The results of a project outside the Forca folder go next to its parameter
file, here `~/lake/params/results/`.

[Model files](../model_files.md) and [The parameter file](../parameters.md)
list everything the two files can hold.

Next: [rabbits and foxes in space](@ref project_rabbits_foxes_space). In this
model the swings always die away. The tutorial
[Predator and prey](@ref tutorial_predator_prey) has foxes that can only eat so
much, and then the swings can go on for ever.
