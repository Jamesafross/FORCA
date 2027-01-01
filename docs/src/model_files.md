# Model files

A model is a YAML file. The smallest one:

```yaml
name: fold
parameters:
  mu: 1.0
variables:
  x: [-3.0, 3.0]       # where the steady-state search starts
equations:
  x: mu - x^2          # dx/dt
```

## Sections

| section | contents |
|---|---|
| `name`, `description` | shown by `make check` and `make models` |
| `parameters` | `name: default value`, in order. Every parameter can be continued, sampled or overridden |
| `variables` | the state variables, in order, each with options (below) |
| `expressions` | optional helper definitions, `name: expression`, substituted into the equations in order |
| `equations` | one `variable: right-hand side` per variable: d(variable)/dt |
| `field` | optional spatial structure (below) |
| `quantities` | optional: what else a field simulation can show (below) |
| `record` | variables shown along branches and in plots (default: the first two) |

A variable can be written in three ways:

```yaml
variables:
  x:                   # default range [-10, 10]
  y: [-2.0, 2.0]       # just a range
  R:                   # with options
    range: [1.0e-4, 10.0]
    positive: true
    scale: log
```

Variable options:

- `range: [lo, hi]`: where the automatic steady-state search starts
  (Newton's method is not confined to it)
- `positive: true`: only positive values are physical; steady states with a
  non-positive value are discarded (e.g. firing rates)
- `scale: log | linear`: how starting points are spread over the range
  (default: log for a positive range of a positive variable)

## Expressions

Equations are written in Julia syntax: `+ - * / ^`, numbers like `2.5e-3`,
`pi`, and the functions `exp log log10 sqrt abs sin cos tan tanh sinh cosh
atan min max`. Nothing else is evaluated, so a model file cannot run code.
Forca differentiates the equations symbolically (Symbolics.jl), so every
Jacobian is exact, and compiles them into fast, allocation-free functions.

## Quantities to look at

`quantities` are computed from the variables and parameters at each point.
They don't change the model; a field simulation can draw them by name
(`forca sim turing:1 --show syncI,phaseI`):

```yaml
quantities:
  syncI:
    value: sqrt(((1 - pi*tauI*RI)^2 + VI^2) / ((1 + pi*tauI*RI)^2 + VI^2))
    range: [0, 1]
  phaseI:
    value: atan(2*VI, 1 - (pi*tauI*RI)^2 - VI^2)
    cyclic: true
```

`range` fixes the colour scale (default: that of the data). `cyclic: true` is
for an angle from -π to π: it gets colours whose two ends are the same. Without
options, write `name: expression`.

## Spatial structure: kernels, delays and diffusion

A neural field model has nonlocal inputs

```
ψ(x, t) = ∫ w(x − y) s(y, t − |x − y|/c) dy
```

with a kernel `w`, a source `s` (a function of the variables) and a
conduction speed `c`. In the model file each such input is a symbol used in
the equations, declared under `field.inputs`:

```yaml
equations:
  PEE: alphaEE^2*(PsiEE - UEE) - 2*alphaEE*PEE
field:
  inputs:
    PsiEE:
      source: RE
      kernel: exponential
      scale: sigmaEE
      speed: c
  diffusion:
    K: DK/tauK
```

- `source`: an expression in the variables and parameters
- `kernel`: `exponential`, `wizard_hat`, `gaussian` (no delays) or `local`.
- `scale`: the parameter that is the kernel's spatial scale σ. At 0 the kernel
  is a point, so the input is `source` itself, times the kernel's weight
- `speed`: the parameter that is the conduction speed (leave it out, or set
  the parameter to `inf`, for instantaneous coupling)
- `diffusion`: `variable: coefficient` for variables that diffuse
- `nonnegative_kernels: true` (next to `inputs`): refuse the wizard hat, which
  changes sign, for every input of this model. Use it when the populations
  are separate and the sign of a connection belongs in its synaptic strength,
  as the excitatory–inhibitory models in `projects/` do. Without it every
  kernel is allowed

For a spatially homogeneous state an input equals `∫w × source` (1 for the
exponential and gaussian kernels, 0 for the balanced wizard hat), which is
what the point (mass) model uses: `make check`, `make continue` and
`make sim` work on that point model, and `make instabilities`, `make sim MODE=space`
and `level = "space"` options use the full spatial structure. The kernel of
every input can be changed from the parameter file (`[field] kernel = ...`,
or `kernel_PsiEI = ...` for one input) without editing the model. See
[Field instabilities](@ref) for how delays become extra linear states.

## Delays and space

- A past value `x(t - tau)` in any equation makes the model a delay
  differential equation: see [Delay differential equations](@ref).
- `laplacian(u)`, `dx(u)` and `dy(u)` in an equation are derivatives in space, for diffusion,
  advection (`-c*dx(u)`) and cross-diffusion: see
  [Derivatives in the equations](@ref derivatives_in_space).
- A top-level `diffusion` section and a `space` section make it a
  reaction–diffusion PDE on a grid: see [PDEs and spatial DDEs](@ref).
  (`diffusion` under `field` still works, for neural field models.)

```yaml
equations:
  u: r*u*(1 - u(t - tau))
diffusion:
  u: D
space:
  length: L
  points: 60
  boundary: dirichlet
```

## Checks

When a model is loaded, Forca refuses unknown names, equations for variables
that do not exist, missing equations, and names used twice, with a message
saying which line is wrong.
