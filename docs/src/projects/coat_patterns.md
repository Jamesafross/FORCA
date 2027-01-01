# [Animal coat patterns](@id project_coat_patterns)

Why is one cat spotted and another striped? In 1952 Alan Turing suggested that
two chemicals that react and spread can make a pattern by themselves, and James
Murray used the idea for animal coats
([How the leopard gets its spots](https://www.scientificamerican.com/article/how-the-leopard-gets-its-spots/)).
This example makes both patterns with one small model, on a square piece of skin.
It is a cartoon, not a model of a real animal.

It has the same files and commands as [Rabbits and foxes](@ref project_rabbits_foxes)
and [Rabbits and foxes in space](@ref project_rabbits_foxes_space). Read those
first.

```math
\begin{aligned}
\frac{\partial u}{\partial t} &= a - u + u^2 v + D_u \nabla^2 u \\
\frac{\partial v}{\partial t} &= b - u^2 v + D_v \nabla^2 v
\end{aligned}
```

- ``u`` switches on pigment, and helps to make more of itself (``u^2 v``).
- ``v`` is used up in making ``u``, and spreads much faster.

Where there happens to be a little more ``u``, it grows. In doing so it uses up
the ``v`` around it, so there can be no second spot close by. That sets the
distance between spots. This is Schnakenberg's model, one of the simplest that
does this.

## The model file

`projects/example-coat-patterns/models/coat-patterns.yaml`:

```yaml
name: coat-patterns
description: "animal coat patterns: spots and stripes from two chemicals (PDE, 2D)"
parameters:
  a: 0.1       # supply of u
  b: 1.0       # supply of v
  Du: 1.0      # how fast u spreads
  Dv: 20.0     # how fast v spreads
  L: 50.0      # side of the square piece of skin
variables:
  u: [0.0, 5.0]
  v: [0.0, 5.0]
equations:     # what happens at each point
  u: a - u + u^2*v
  v: b - u^2*v
diffusion:     # how fast each one spreads
  u: Du
  v: Dv
space:
  length: L
  points: 64          # along each side
  boundary: neumann   # nothing crosses the edges
  dimensions: 2       # a square (1 would be a line)
record: [u]           # the one to draw
```

Only `dimensions: 2` and `record` are new. `record` lists the variables to
draw and print.

## The parameter file

`projects/example-coat-patterns/params/coat-patterns.toml`:

```toml
model = "../models/coat-patterns.yaml"

[parameters]             # replace the defaults of the model file
b = 1.0

[continuation]           # forca instabilities: the parameter to vary, and its range
param1 = "b"
range1 = [0.5, 2.0]

[field]
k_max = 2.0              # finest pattern to test: a wavelength of 2 pi/k_max

[instabilities]
n2 = 0                   # vary one parameter only

[simulate]               # forca sim space
t_end = 500.0
save_every = 5.0
perturb = "random"       # start without a pattern, plus a little noise
amplitude = 0.01
```

## Step 1: can a pattern grow?

```
$ forca use coat-patterns
$ forca check
Point model: 
1 steady state(s):
  1:  u = 1.1   growth = -0.1959  stable
Spatial modes of the domain (k ∈ [0.0, 2.0]):
1 steady state(s):
  1:  u = 1.1   growth = +0.2267  UNSTABLE (turing, k = 0.5066)
```

This is Turing's idea in two lines. The first leaves out the spreading: the two
chemicals settle, and nothing happens. The second includes it: now the even
state is unstable, and a pattern grows. The spreading, which you would expect
to smooth things out, makes the pattern.

`k = 0.5066` is the size of the pattern that grows fastest. Its wavelength is
``2\pi/k \approx 12``, so there is room for about four spots along a side of 50.

## Step 2: when does the pattern disappear?

```
$ forca instabilities
Instabilities of the homogeneous state along b:
  Turing (static pattern)        at b = 1.55811   k_c = 0.6188   ω_c = 0
```

`forca instabilities` varies `param1` and finds where patterns start to grow. Below
``b = 1.558`` they do, above it the coat stays plain. `forca check b=1.7` agrees:
its growth is negative.

By hand: with ``D_u = 1``, a pattern can grow while
``D_v (b-a)/(a+b) - (a+b)^2 > 2\sqrt{D_v}\,(a+b)``, which gives ``b < 1.5588``.
Forca's value is a little lower because the pattern has to fit into the square.

## Step 3: spots and stripes

`forca check` and `forca instabilities` tell you that a pattern grows, but not what it
looks like. For that, simulate it. Each run takes about a minute:

```
$ forca sim space
```

![Spots](../assets/projects/coat_spots.png)

```
$ forca sim space b=1.45
```

![Stripes](../assets/projects/coat_stripes.png)

Far from the limit there are spots, close to it mostly stripes, and beyond it
(`b=1.7`) a plain coat. Each run starts from the even state with a little random
noise, as every animal is a little different.

Forca reports `moving or still evolving pattern` at the end: the spots are
there early on, but they keep shifting slightly to even out the gaps.

## Things to try

- Another animal of the same kind: `forca sim space --seed 2`. The spots are in
  other places, but have the same size and spacing.
- A very small piece of skin has no room for a pattern: `forca check L=3.5` is
  stable, `forca check L=4` is not. In Murray's article this is why very small
  animals tend to be plain.
- To simulate a smaller piece, use fewer points as well:
  `forca sim space L=25 --points 32`. Points that are closer together need
  smaller time steps, and the run gets much slower.

The same idea with nerve cells instead of chemicals is in
[Example: neural field models](../neural_field.md).
