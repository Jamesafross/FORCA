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
- `kernel`: `exponential`, `wizard_hat`, `gaussian` (no delays), `local`, or
  [one of your own](@ref "Your own kernel")
- `scale`: the parameter that is the kernel's spatial scale σ. At 0 the kernel
  is a point, so the input is `source` itself, times the kernel's weight
- `speed`: the parameter that is the conduction speed (leave it out, or set
  the parameter to `inf`, for instantaneous coupling)
- `diffusion`: `variable: coefficient` for variables that diffuse
- `nonnegative_kernels: true` (next to `inputs`): refuse the wizard hat, which
  changes sign, for every input of this model. Use it when the populations
  are separate and the sign of a connection belongs in its synaptic strength,
  as the excitatory–inhibitory models in `examples/neural-field` do. A kernel of your own
  is then refused wherever its formula is negative. Without this line every
  kernel is allowed

For a spatially homogeneous state an input equals `∫w × source` (1 for the
exponential and gaussian kernels, 0 for the balanced wizard hat), which is
what the point (mass) model uses: `make check`, `make continue` and
`make sim` work on that point model, and `make instabilities`, `make sim MODE=space`
and `level = "space"` options use the full spatial structure. The kernel of
every input can be changed from the settings file (`[field] kernel = ...`,
or `kernel_PsiEI = ...` for one input) without editing the model. See
[Field instabilities](@ref) for how delays become extra linear states.

### Your own kernel

Write the kernel as a formula in a `kernels` section next to `inputs`, and use
its name like that of a built-in one:

```yaml
parameters:
  sigma: 1.0
  c: 5.0
  a: 0.4
  wide: 2.0
field:
  kernels:
    hat: exp(-r/scale)/(2*scale) - a*exp(-r/wide)/(2*wide)
  inputs:
    psi:
      source: 1/(1 + exp(-beta*(u - theta)))
      kernel: hat
      scale: sigma
      speed: c
```

In the formula

- `r` is the distance, always positive: write `exp(-r/scale)`, not
  `exp(-abs(x)/scale)`
- `scale` is the input's own scale, here `sigma`, so that several inputs can
  share one kernel. Forca chooses wavenumbers, domain lengths and grids by it, so
  give the parameter that says how wide the kernel is
- every parameter of the model can be used, and then varied, continued or
  sampled like any other. The functions are those of the equations

**The size of the kernel.** The formula is used as it is, and its total weight
∫w, which the point model needs, is worked out for you and follows the
parameters. In 2D ∫w is the integral over the plane, so the same formula has
another weight there than in 1D. To fix the weight instead, give it:

```yaml
  kernels:
    bump:
      formula: exp(-r^2/(2*scale^2))
      weight: 1
```

The formula is then scaled so that ∫w is 1, in 1D and in 2D. That
is not possible for a kernel whose excitation and inhibition cancel (∫w = 0).

**What works.** A kernel of your own can be used wherever a built-in one can, with
conduction delays, in one and two dimensions: stability, continuation and
simulation. Forca writes it as a sum of exponentials, damped cosines and powers of `r`
times those ([`Forca.KernelShape`](@ref)). That is exact for kernels made of these, and accurate to at least 6 digits for the other
smooth kernels that it accepts, so a Gaussian can have conduction delays this way, which the
built-in one cannot. There are four limits:

- The kernel must be finite at `r = 0` and fall to zero at least as fast as an
  exponential: `1/(1 + r^2)` is refused.
- With a finite conduction speed it must be smooth for `r > 0`. A corner, as in
  `max(0, 1 - r/scale)`, is refused; with `c: inf` it works.
- A 2D simulation with a finite speed stores the past
  (`delays = "history"`): the faster `"waves"` are for the built-in kernels, and
  such a run cannot have diffusion as well.
- Limit cycles with a finite speed can be followed along every parameter except
  one that changes the shape of a kernel (here `a` or `wide`). Its scale, its
  speed and the parameters outside the formula are fine, and with `c: inf` all are.

`examples/own-kernel/own-kernel.model.yaml` is a complete model, with a kernel that
oscillates:

```
forca instabilities examples/own-kernel/own-kernel.settings.toml
forca sim space examples/own-kernel/own-kernel.settings.toml theta=0.8
```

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
