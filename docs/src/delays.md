# Delay differential equations

A model becomes a delay differential equation (DDE) as soon as one of its
equations uses a past value of a variable. Write the past value the way it
is written on paper:

```yaml
name: hutchinson
parameters:
  r: 1.0
  K: 1.0
  tau: 1.0
variables:
  x:
    range: [0.01, 5.0]
    positive: true
equations:
  x: r*x*(1 - x(t - tau)/K)
```

- `x(t - tau)` is the value of `x` a time `tau` ago. `delay(x, tau)` (the
  XPP spelling) means the same, and `x(t)` is just `x`.
- A delay is any expression of parameters and numbers: `x(t - 2*tau)`,
  `x(t - (tau1 + tau2))`. Delays are constant in time (a delay that depends on
  the state is refused with a message).
- Delayed values can be used anywhere: in `equations`, in `expressions`
  (`x_past: x(t - tau)`) and in the sources of field inputs.
- Each distinct delay expression is one delay of the model; `make check`
  lists them with their values.

Nothing else changes: the same settings file drives every command.

## What Forca does with a DDE

**Steady states.** A steady state sees a constant history, so the steady
states are those of the equations with every delayed value replaced by the
current one. They are found exactly as for an ODE (multi-start Newton with
the exact Jacobian).

**Stability** comes from the characteristic equation

```
det Δ(λ) = 0,    Δ(λ) = λI − J₀ − Σⱼ Jⱼ e^{−λτⱼ},
```

with J₀ = ∂f/∂x(t) and Jⱼ = ∂f/∂x(t − τⱼ), both exact (symbolic). A DDE has
infinitely many roots, but only finitely many to the right of any vertical
line, and those decide stability. Forca finds them without starting guesses
([`delay_eigen`](@ref)):

1. the history segment on [−τ_max, 0] is represented by its values at
   Chebyshev points, which turns the DDE's infinitesimal generator into one
   finite matrix (Breda, Maset & Vermiglio, 2005); its rightmost eigenvalues
   converge spectrally fast to the true roots;
2. each one is polished by Newton's method on Δ(λ)v = 0 to machine
   precision, which also gives its eigenvector.

The number of Chebyshev nodes is set in `[delays] n_nodes` (default 24,
enough for modes with |λ|·τ_max up to about 40).

**Simulation** (`make sim`) uses DelayDiffEq.jl (method of steps with
Tsit5). The history before t = 0 is the initial state, which is the chosen
steady state kicked along the leading eigenvector, as for ODEs.

**Continuation** (`make continue`) uses BifurcationKit:

- equilibrium branches in `param1`, with stability from the characteristic
  equation, so folds and Hopf points of the DDE are detected and located;
- fold and Hopf points continued in `param2` with the DDE defining systems
  (for Hopf: f(x) = 0, Δ(iω)v = 0 and a normalisation of v, with unknowns
  x, v, ω and `param1`), with Jacobians by automatic differentiation of the
  compiled symbolic functions ([`dde_hopf_curve`](@ref Forca.dde_fold_curve),
  [`dde_fold_curve`](@ref));
- codimension-two points along those curves from the spectrum at each point:
  Hopf–Hopf (a second pair crosses), zero-Hopf (a real root crosses zero) and
  Bogdanov–Takens (ω → 0);
- periodic orbits from each Hopf point, traced by simulation on the
  unstable side ([`dde_orbit_sweep`](@ref)): the stable orbits with their
  amplitude and period. (Collocation of DDE periodic orbits, which would also
  give unstable orbits and Floquet multipliers, is not there yet.)

## Examples

| model | what it shows |
|:--|:--|
| `hutchinson` | one Hopf point at r·τ = π/2, exact; the Hopf curve r·τ = π/2 |
| `mackey-glass` | Hopf in the delay, then complex oscillations (`SET="tau=17.0"` is chaotic) |
| `delayed-neurons` | two neurons, three delays: Hopf points in the self-feedback delay, continued in the coupling |

```
make check    PARAMS=examples/hutchinson/hutchinson.settings.toml
make continue PARAMS=examples/hutchinson/hutchinson.settings.toml
make sim      PARAMS=examples/hutchinson/hutchinson.settings.toml SET="tau=2.0"
make continue PARAMS=examples/delayed-neurons/delayed-neurons.settings.toml
make sim      PARAMS=examples/mackey-glass/mackey-glass.settings.toml SET="tau=17.0"
```

From Julia:

```julia
using Forca
m = load_model(joinpath(Forca.EXAMPLES_DIR, "hutchinson", "hutchinson.model.yaml"))
p = model_params(m; tau = 1.6)
u = find_steady_states(m, p)[1]
λ, V = stability_eigen(u, m, p)          # rightmost roots and eigenvectors
J₀, Js, τs = delay_system(u, m, p)       # the linearisation
sol = simulate(m, p, [0.5], (0.0, 200.0))
```

## Why not DDEBifurcationKit.jl?

DDEBifurcationKit.jl is the natural companion of BifurcationKit for DDEs,
but its version for BifurcationKit 0.9 is not registered, and its
dependencies pin the SciML stack (LinearSolve, SciMLBase) to old versions
that break DelayDiffEq.jl. Forca therefore builds DDE continuation directly
on BifurcationKit, with its own eigenvalue solver and defining systems. If
DDEBifurcationKit becomes installable alongside current packages, its
periodic-orbit collocation can be added on top.
