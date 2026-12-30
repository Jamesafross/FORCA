# [Red and grey squirrels](@id project_squirrels)

Red squirrels are native to Britain. Grey squirrels were brought from North
America from 1876 on, and in most places the reds are now gone. This page has
the two in one wood; [the next one](@ref project_squirrels_map) puts them on a
map. If Forca is new to you, start with
[rabbits and foxes](@ref project_rabbits_foxes), which explains the files and
the commands.

Both animals ``R`` and ``G`` grow until the food runs out, and each also takes
food from the other:

```math
\begin{aligned}
\dot R &= r_R R \left(1 - \frac{R + c_G G}{K_R}\right) \\
\dot G &= r_G G \left(1 - \frac{G + c_R R}{K_G}\right)
\end{aligned}
```

One grey takes the food of ``c_G`` reds, and one red that of ``c_R`` greys. The
question is when the two can share a wood.

## The two files

`projects/example-squirrels/models/squirrels.yaml`:

```yaml
name: squirrels
description: "red and grey squirrels competing for food (two variables)"
parameters:
  r_R: 0.6     # growth rate of the reds, per year (births 1.0 - deaths 0.4)
  r_G: 0.8     # growth rate of the greys, per year (births 1.2 - deaths 0.4)
  K_R: 2.4     # reds that the wood can feed, per km2
  K_G: 3.2     # greys that the wood can feed, per km2
  c_G: 1.65    # one grey takes the food of this many reds
  c_R: 0.61    # one red takes the food of this many greys
variables:
  red: [0.0, 4.0]
  grey: [0.0, 4.0]
equations:
  red: r_R*red*(1 - (red + c_G*grey)/K_R)
  grey: r_G*grey*(1 - (grey + c_R*red)/K_G)
```

The values are those of table 1 of
[arXiv:2304.10383](https://arxiv.org/abs/2304.10383), a model of the squirrels
of Scotland, which took them from field studies.

`projects/example-squirrels/params/squirrels.toml`:

```toml
model = "../models/squirrels.yaml"

[parameters]             # replace the defaults of the model file
c_G = 1.65

[continuation]           # forca continue
param1 = "c_G"           # horizontal axis of the diagram
range1 = [0.2, 2.0]
ds = 0.005
dsmax = 0.05
periodic_orbits = false  # two competitors cannot oscillate

[diagram]
ylims = [-0.1, 2.6]      # hide R < 0, which means nothing for squirrels

[simulate]               # forca sim
initial = { red = 2.4, grey = 0.01 }   # a wood full of reds, and a few greys
t_end = 60.0
t_plot = 60.0
```

## Step 1: who wins?

```
$ forca use squirrels
$ forca check
3 steady state(s):
  1:  red = 0  grey = 3.2   growth = -0.72  stable
  2:  red = 0  grey = 0   growth = +0.8  UNSTABLE (real)
  3:  red = 2.4  grey = 0   growth = +0.434  UNSTABLE (real)
```

Only the greys. A wood full of reds is a steady state too, but an unstable one:
a few greys that get in multiply, at the rate 0.434 a year.

## Step 2: watch it in time

```
$ forca sim
Settled to a steady state: red = 0
```

![A few greys let into a wood of reds](../assets/projects/squirrels_sim.png)

Time is in years. One grey in 100 km² is enough: the wood has changed hands
after 20 years.

## Step 3: could they have shared it?

```
$ forca continue
== Equilibrium branches: 4
  branch 2: B2 bp at c_G = 0.750002
  branch 3: B1 bp at c_G = 0.750001
== Periodic-orbit branches: 0
```

![Steady states against the competition from the greys](../assets/projects/squirrels.png)

Follow the solid line, the stable state. If a grey took little of the reds' food
(small ``c_G``), both would live in the wood. The more it takes, the fewer reds
there are, and from ``c_G = 0.75`` on there are none. The value from the field is
1.65, far beyond that.

By hand: a few reds in a wood full of greys grow at the rate
``r_R (1 - c_G K_G/K_R)``, which is positive only for
``c_G < K_R/K_G = 0.75``.

Next: [the squirrels on a map](@ref project_squirrels_map).
