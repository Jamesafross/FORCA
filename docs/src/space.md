# PDEs and spatial DDEs

For a first PDE, step by step, see
[rabbits and foxes in space](@ref project_rabbits_foxes_space).

## Reaction–diffusion models

Add `diffusion` and a `space` section to a model and it becomes a PDE on an
interval (or a square):

```yaml
name: brusselator-turing
parameters:
  a: 2.0
  b: 3.2
  Du: 1.0
  Dv: 8.0
  L: 20.0
variables:
  u:
    range: [0.01, 10.0]
    positive: true
  v:
    range: [0.01, 10.0]
    positive: true
equations:          # the reaction terms
  u: a - (b + 1)*u + u^2*v
  v: b*u - u^2*v
diffusion:          # ∂u/∂t = reaction + D ∇²u
  u: Du
  v: Dv
space:
  length: L         # a parameter (so it can be continued) or a number
  points: 80        # grid points per side
  boundary: neumann # neumann (nothing crosses), periodic or dirichlet
  dimensions: 1     # 1 or 2 (the square [0, L]²)
```

For Dirichlet boundaries the boundary value of each variable is 0 unless
given:

```yaml
space:
  boundary: dirichlet
  boundary_values:
    u: 1.0
```

`points`, `boundary` and `dimensions` can be changed from the settings file
(`[space] points = 120`, or `SET="space.points=120"`).

### [Derivatives in the equations](@id derivatives_in_space)

The derivatives can also be written in the equations themselves, as on paper:

| in an equation | means |
|---|---|
| `laplacian(u)` | ∇²u, that is ∂²u/∂x² (+ ∂²u/∂y² in 2D) |
| `dx(u)` | ∂u/∂x |
| `dy(u)` | ∂u/∂y, in 2D |

`u: f + Du*laplacian(u)` is the same as `diffusion: u: Du`, which stays as the short
form. What `diffusion` can't say:

- **Advection**: `-c*dx(u)` carries `u` to the right at speed `c`, and
  `-cx*dx(u) - cy*dy(u)` in any direction in 2D.
- **Cross-diffusion**: `laplacian(v)` in the equation of `u`.

Each takes the name of one variable, and can be multiplied by parameters and numbers only. So
`u*dx(u)`, `laplacian(u^2)` and a diffusion coefficient that depends on `u` are refused.
`laplacian`, `dx` and `dy` can't be names of variables or parameters in a PDE model. In a
[neural field](@ref "Field instabilities") only the laplacian of an equation's own variable is allowed.

An example is `vegetation-stripes`, Klausmeier's model of plants `n` and water `w` on a dry
hillside. Water runs downhill, plants only spread their seeds:

```yaml
equations:
  w: a - w - w*n^2 + v*dx(w)          # x points uphill, so this runs downhill
  n: w*n^2 - m*n + laplacian(n)
space:
  length: L
  points: 200
  boundary: periodic
```

```
forca check vegetation-stripes           # the even cover of plants is unstable to waves
forca sim space vegetation-stripes       # it breaks up into stripes that climb the hill
forca continue wave vegetation-stripes   # the stripes as the rain a changes, with their speed
```

![Stripes of plants that climb a hillside](assets/vegetation-stripes.png)

Six stripes on this hillside start at a = 3.24 and last down to a = 0.66. The even cover needs a > 2m = 0.9,
so in stripes the plants survive on less rain.

**Advection changes what can be asked.**

- *Walls.* `neumann` means that nothing crosses the wall, neither by diffusion nor by
  advection: c u − D ∂u/∂x = 0, not just ∂u/∂x = 0. What flows against a wall piles up
  there, so the uniform state is no longer steady, and Forca looks for the steady profile
  instead. With `dirichlet`, a variable that is carried along but doesn't diffuse only
  feels the value at the wall where it flows in.
- *Growth rates.* `check`, `instabilities`, `onset` and the other commands that work with wavenumbers need
  `boundary: periodic` and one dimension, and say so otherwise. If everything drifts at the
  same speed no growth rate changes: it is the same system seen from a moving frame.
  Differences in speed are what can make a uniform state unstable.
- *Patterns move*, so a Turing pattern becomes a Turing–Hopf wave. Follow it with
  `forca continue wave`; a speed below 0 means that it runs to the left. On the grid,
  `forca continue` reports where they start as Hopf points.
- *2D.* `forca sim space` and `forca continue` work. Growth rates at each wavenumber don't yet,
  because they depend on the direction.

### [Map-shaped domains](@id map_domains)

`region` instead of `length` puts the model inside an outline: an island, a
lake, a dish.

```yaml
space:
  region: ../maps/island.csv   # relative to the model file
  points: 200                  # cells along the longest side
  boundary: neumann            # or dirichlet: fixed values all along the outline
```

The file lists the corners of one or more closed curves, in the unit of length
of the model:

```
ring,x,y
1,0,0
1,40,0
1,25,30
2,60,0
…
```

A second ring inside the first is a hole, such as a lake, and one beside it is
another island. The domain is filled with square cells: a cell belongs to it if
its centre does. Two islands stay apart, however narrow the water. With
`neumann` nothing crosses the outline, and what leaves one cell enters the next,
so diffusion conserves the total exactly. The smooth coast becomes a staircase
of cells, so choose `points` for the finest thing you want to see, on the coast
or in the solution. From Julia, `SpaceGrid(land, h)` makes a grid from any matrix
of `true` and `false` ([`SpaceGrid`](@ref)).

`make sim MODE=space` runs on it as on a square, and
`make check` uses the domain's own modes, computed on a coarse grid.
`make continue` works too, but slowly with many cells.

### Releases, start time and GIFs

The settings of `make sim MODE=space` are in a section of the settings file (`t_end`,
`save_every`, `initial` and the others of `[simulate]` can be given here too, and then win):

```toml
[simulate_space]
t_start = 1900.0              # default 0; t_end in [simulate] is the time at the end
gif = true                    # also write pattern.gif (forca sim space --gif)
colors = ["Reds", "Greys"]    # a colour gradient for each variable drawn

[[simulate_space.releases]]   # as many of these as you like
variable = "u"
t = 1910.0                    # when
at = [10.0, 5.0]              # where: [x, y], or x in 1D
radius = 2.0                  # over the points within this distance (or the nearest one)
amount = 100.0                # add this much in total, or  value = 1.0  to set u there
```

### How it is solved

The PDE is discretised by the method of lines. All derivatives are made of two
operators ([`Forca.Operators`](@ref)): the gradient, from the grid points to the faces halfway
between them, and the divergence, from the faces back to the points. The Laplacian is the
divergence of the gradient, which is the usual second-order one. They are built on
the unit domain and scaled by 1/L² or 1/L, so the domain length is an ordinary
parameter. The grid system has an exact sparse Jacobian, assembled from the
model's symbolic local Jacobian ([`grid_jacobian`](@ref)).

For advection the value on a face is taken from the parabola through its two neighbours and one
more point upstream (third-order upwind, [`Forca.derivative_matrix`](@ref)). Plain
central differences leave a trail of false ripples behind a steep front; this doesn't, though the
front itself can overshoot by a few percent of its height. If the grid is too coarse
for the thinnest layers that advection makes (D/c wide), Forca warns and says how
many points are enough.

### Commands

- `make check`: the homogeneous steady states, and for each the
  fastest-growing spatial mode the domain supports (Neumann: k = nπ/L,
  periodic: 2πn/L) from the exact dispersion relation λ(k) = eig(J − D k²).
- `make instabilities`: dispersion curves and the onset of Turing, Hopf and
  Turing–Hopf instabilities along `param1`, and the onset map in
  (`param1`, `param2`), as for neural fields.
- `make continue`: continuation on the grid ([`explore_space`](@ref)). Every
  homogeneous steady state is continued in `param1`; BifurcationKit detects
  the Turing bifurcations (branch points where a pattern appears) and Forca
  switches onto the branch of patterns at each of them (up to
  `[space] max_patterns`), with the stability of every state. Results:
  `summary.txt`, `results.json` ([everything in one file](@ref using_results)), `branches.csv`, `special_points.csv`, `patterns.csv` (the
  profile at the end of each pattern branch) and `patterns.png` (`[diagram]
  ylims` sets its vertical axis).
- `forca continue wave`: a travelling wave that repeats, in 1D, with its speed and stability
  ([Travelling waves](@ref travelling_waves), [example](@ref project_epidemic)).
- `make sim MODE=space`: the PDE in time from a homogeneous state kicked by
  small random noise (`perturb = "random"`), a cosine mode
  (`perturb = "cos"`, `mode = n`) or nothing. With `initial` (numbers or a
  table, as for the point model) it starts from those values at every grid
  point, without noise unless `perturb` is set. Saves the final profile, the
  space–time data (1D) and a figure.

With Neumann boundaries in 1D each Turing mode is simple and its pattern
branch is followed. On periodic domains and in 2D the modes come in pairs
(cos and sin, or x and y), so the Turing points are double; they are
reported, and the patterns can be reached by simulation.

### Example: Turing patterns in the Brusselator

The homogeneous state (a, b/a) has a Turing instability at
b = (1 + a√(Du/Dv))² ≈ 2.91 for a = 2, Du = 1, Dv = 8. On a grid the first
Turing point is the smallest b(q) = (1 + Du q)(a² + Dv q)/(Dv q) over the
eigenvalues q of the discrete −∇²; Forca locates it to 1e-8.

```
make check    PARAMS=examples/brusselator-turing/brusselator-turing.settings.toml
make continue PARAMS=examples/brusselator-turing/brusselator-turing.settings.toml
make sim MODE=space PARAMS=examples/brusselator-turing/brusselator-turing.settings.toml SET="b=3.3"
```

## Spatial DDEs

Delays and space combine freely.

**Reaction–diffusion with delays.** A `space` model whose equations use
`x(t − tau)` is a DDE on the grid. Steady states are found and continued as
above; their stability comes from the characteristic equation of the grid
system (sparse J₀ and Jⱼ), and `make sim MODE=space` integrates it with
DelayDiffEq. Example: the diffusive delayed logistic equation with hostile
boundaries, whose positive profile loses stability in a Hopf bifurcation as
the delay grows:

```
make continue PARAMS=examples/diffusive-logistic-delay/diffusive-logistic-delay.settings.toml
make sim MODE=space PARAMS=examples/diffusive-logistic-delay/diffusive-logistic-delay.settings.toml SET="tau=3.0"
```

**Neural fields with delays.** Neural field models (`field.inputs`) already
include axonal conduction delays |x − y|/c exactly, as extra linear states
([Field instabilities](@ref)). A fixed delay as well (synaptic, dendritic or
a feedback loop) is written as a delayed value, for example in the source of
an input:

```yaml
expressions:
  rate_past: 1/(1 + exp(-beta*(u(t - tau) - theta)))
equations:
  u: -u + I + kappa*psi
field:
  inputs:
    psi:
      source: rate_past
      kernel: wizard_hat
      scale: sigma
      speed: c
```

The dispersion relation then includes both: at each wavenumber the field is
a linear DDE ẋ = M₀x + Σ Mⱼ x(t − τⱼ) ([`field_system`](@ref)), whose
rightmost roots come from the same collocation and Newton steps
([`field_eigen`](@ref)). Every field command uses them (`make check`,
`make instabilities`, sampling, the pipeline), and `make sim MODE=space` simulates
the field on a ring with DelayDiffEq.

```
make instabilities PARAMS=examples/delayed-neural-field/delayed-neural-field.settings.toml
make sim MODE=space PARAMS=examples/delayed-neural-field/delayed-neural-field.settings.toml SET="kappa=4.0"
```
