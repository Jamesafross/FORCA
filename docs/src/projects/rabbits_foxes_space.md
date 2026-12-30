# [Rabbits and foxes in space](@id project_rabbits_foxes_space)

The second example project is a PDE. It has the same three files as
[the first one](@ref project_rabbits_foxes) and uses the same commands, so read
that page first.

The rabbits and foxes now live along a wood of length ``L`` and wander about at
random. None survive outside, so there are none at the two ends:

```math
\begin{aligned}
\frac{\partial R}{\partial t} &= r R \left(1 - \frac{R}{K}\right) - a R F + D \frac{\partial^2 R}{\partial x^2} \\
\frac{\partial F}{\partial t} &= b\, a R F - m F + D \frac{\partial^2 F}{\partial x^2}
\end{aligned}
\qquad R = F = 0 \text{ at } x = 0 \text{ and } x = L
```

The question is how large the wood has to be.

## The model file

`projects/example-rabbits-foxes-space/models/rabbits-foxes-space.yaml`:

```yaml
name: rabbits-foxes-space
description: "rabbits and foxes in a wood of length L (PDE): how large must it be?"
parameters:
  r: 1.0       # growth rate of the rabbits
  K: 1.0       # rabbits that the grass can feed
  a: 2.0       # how fast foxes catch rabbits
  b: 0.5       # new foxes for each rabbit eaten
  m: 0.2       # death rate of the foxes
  D: 1.0       # how fast the animals spread
  L: 7.0       # length of the wood
variables:
  R: [0.0, 1.5]
  F: [0.0, 1.5]
equations:     # what happens at each point, as before
  R: r*R*(1 - R/K) - a*R*F
  F: b*a*R*F - m*F
diffusion:     # how fast each one spreads
  R: D
  F: D
space:
  length: L
  points: 60
  boundary: dirichlet     # R = F = 0 at both ends
```

The equations are the same as before. Two new sections make it a PDE:

- `diffusion` gives the diffusion coefficient of each variable that spreads.
- `space` gives the length of the domain, the number of grid points and what
  happens at the ends: `dirichlet` (fixed values, 0 unless you give others),
  `neumann` (nothing crosses the ends) or `periodic` (a ring).

The length is a parameter like any other, so it can be varied.

## The parameter file

`projects/example-rabbits-foxes-space/params/rabbits-foxes-space.toml`:

```toml
model = "../models/rabbits-foxes-space.yaml"

[parameters]             # replace the defaults of the model file
L = 7.0

[continuation]           # forca continue
param1 = "L"             # horizontal axis of the diagram
range1 = [2.0, 8.0]
ds = 0.01
dsmax = 0.05

[diagram]
ylims = [-0.05, 1.05]    # hide what means nothing for animals (R < 0, or F < 0)

[space]
max_patterns = 0         # no extra branches: all states are found at L = 7

[simulate]               # forca sim space
initial = [0.5, 0.1]     # the same everywhere at the start
t_end = 100.0
save_every = 0.5
```

The value of `L` in `[parameters]` is where the continuation starts, so it has
to lie inside `range1`.

## Step 1: can a few animals settle?

```
$ forca use rabbits-foxes-space
$ forca check
…
Spatial modes of the domain (k ∈ [0.449, 26.5]):
3 steady state(s):
  1:  R = 0  F = 0   growth = +0.7986  UNSTABLE (turing, k = 0.4488)
  …
```

Look at the first line: the empty wood is unstable, so a few rabbits multiply,
at the rate 0.7986. Forca calls any growing shape in space `turing`; this one
is a single hump, ``\sin(\pi x/L)``, with ``k = \pi/L``.

The other two lines are the same everywhere in space. They ignore the ends of
the wood, so they are not steady states here; step 2 finds the real ones.

In a small wood the empty state is stable, and a few rabbits die out:

```
$ forca check L=2.5
  …
  1:  R = 0  F = 0   growth = -0.5791  stable
```

## Step 2: how large must it be?

```
$ forca continue
Grid: 1D, 60 points per side, dirichlet boundary, 120 unknowns
== Steady-state branches (homogeneous unless the boundary is Dirichlet): 3
  branch 1: branch point at L = 3.14124
  branch 1: branch point at L = 6.2804
  branch 2: branch point at L = 4.94516
  branch 3: branch point at L = 3.14124
  branch 3: branch point at L = 4.94516
== Pattern branches: 0
```

![Steady states against the length of the wood](../assets/projects/rabbits_foxes_space.png)

`patterns.png` shows the largest number of rabbits in the wood. Follow the
solid line, the stable state:

- Below ``L = 3.14`` the wood is empty.
- At ``L = 3.14`` rabbits can live there, and there are more of them in a larger
  wood.
- At ``L = 4.95`` there are enough rabbits for the foxes too. From here on the
  number of rabbits falls, because the foxes eat them. The dashed line above is
  the same wood without foxes.

So the predator needs a larger wood than its prey. The other dashed lines have
negative numbers of animals, and the point at ``L = 6.28`` lies on the empty
state, which is already unstable. Neither matters here.

By hand: a hump ``\sin(\pi x/L)`` of rabbits grows at the rate
``r - D(\pi/L)^2``, which is positive for ``L > \pi\sqrt{D/r} = 3.14159``. Forca
gives 3.14124 because it solves the equations on 60 points;
`forca continue --points 120` gets closer. There is no such simple formula for
the foxes.

## Step 3: watch it in time

For a PDE, write `forca sim space`. (Plain `forca sim` leaves the spreading
out.)

```
$ forca sim space
Starting from R = 0.5, F = 0.1 at every point
Grid: 1D, 60 points per side, dirichlet boundary, L = 7
End state: static pattern, R ∈ [0.03379, 0.4369]
```

![Rabbits and foxes in a wood of length 7](../assets/projects/rabbits_foxes_space_sim.png)

Time runs upwards in the two coloured panels. Both animals live in the middle
of the wood and are rare near the ends. A shorter wood, between the two critical
lengths, keeps the rabbits and loses the foxes:

```
$ forca sim space L=4
```

![Rabbits and foxes in a wood of length 4](../assets/projects/rabbits_foxes_space_small.png)

With `L=2.5` both die out. Close to a critical length everything is slow, so
give it more time: `forca sim space L=5.2 --t-end 400`.

The results are in `results/rabbits-foxes-space/continuation/` and
`results/rabbits-foxes-space/simulate_space/`: the pictures, and the numbers as
CSV files.

## Things to try

- Animals that wander faster need a larger wood:
  `forca continue D=2 L=10 --range1 3,11`. Both critical lengths grow by a
  factor ``\sqrt{2}``, to 4.44 and 6.99.
- Nothing crosses the ends: `forca sim space --boundary neumann`. Both animals
  then spread evenly, at the steady state of the first project.
- Make it your own, as in [the first example](@ref project_rabbits_foxes): copy
  `projects/example-rabbits-foxes-space`, rename the two files and change the
  equations.

When two variables spread at different speeds, patterns can appear by
themselves: see [Animal coat patterns](@ref project_coat_patterns).
[PDEs and spatial DDEs](../space.md) lists everything `space` can do, including
delays.
