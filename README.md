# Forca.jl

Website and documentation: [forcabif.org](https://forcabif.org)

A modern XPP/AUTO equivalent in Julia. Define a model in a YAML file and get
automatic bifurcation exploration on top of
[BifurcationKit.jl](https://github.com/bifurcationkit/BifurcationKit.jl):

- every steady state, without a starting guess (multi-start Newton, exact Jacobians from Symbolics)
- 1- and 2-parameter continuation: folds, Hopf points, codim-2 points (BT, cusp, Bautin, zero-Hopf, Hopf–Hopf), periodic orbits and their period doublings
- neural field instabilities (bulk Hopf, Turing, Turing–Hopf), exact with conduction delays as extra linear states
- sensitivity scans, Latin-hypercube sampling labelled by regime, sweeps
- a staged pipeline: select → events → simulate just past each bifurcation with the matching mode
- delay differential equations: write `x(t - tau)` in an equation; exact stability from the characteristic equation, simulation with DelayDiffEq.jl, continuation of equilibria, folds and Hopf points
- reaction–diffusion PDEs: add `diffusion` and a `space` section; Turing analysis, continuation of patterns on a grid, simulation in 1D and 2D and on maps
- spatial DDEs: delays on a grid, and neural fields with both conduction and fixed delays
- simulation of the point model, of the field on a ring or a 2D sheet, and of PDEs on their grid

One TOML parameter file drives every command, so simulations always use the
parameters of the diagram they check.

```yaml
# examples/models/fold.yaml
name: fold
parameters:
  mu: 1.0
variables:
  x: [-3.0, 3.0]
equations:
  x: mu - x^2
```

## Quick start

```
make setup                            # first time: install packages
make install                          # first time: put the forca command on your PATH

forca use morris-lecar                # the parameter file to work with, until you change it
forca check                           # steady states + stability (instant)
forca continue                        # automatic bifurcation diagram
forca sim I=100                       # time series, with one parameter changed
```

For a neural field:

```
forca use neural-field-turing         # a name, or the path to your own .toml file
forca explore                         # random parameter sets, labelled by regime
forca sim turing:1 --gif              # simulate the first Turing set it found
forca sim turing:1 --2d               # the same set on a 2D sheet
forca explore --2d --static           # search on a sheet; keep the Turing sets that stay static
forca replot --t-plot 500             # redraw the last run, last 500 time units
forca onset turing:1 --vary etaI      # the exact bifurcation next to it
forca continue all turing:1 --vary etaI # name every bifurcation, follow the patterns and cycles from them
forca continue wave turing_hopf:1 --vary etaI  # follow a travelling wave: shape, speed, stability
forca continue two-par turing:1 --vary etaE,sigmaIE --both   # onset curves in two parameters, 1D and 2D
```

`forca help` lists the commands, `forca sim --help` the options of one. It
works from any folder. Results go to
`results/<params>[__<overrides>]/<command>/` in this folder (next to the
parameter file if that is elsewhere), with a `params_used.toml` that
reproduces them.

Every command is also a make command, run from this folder:
`make sim MODE=field PARAMS=file.toml MODEL=gap-all SET="etaI=-14.5 simulate_field.t_end=3000"`
(`make help`).

From Julia:

```julia
using Forca, Plots
m = load_model("examples/models/brusselator.yaml")
p = model_params(m; a = 1.2)
find_steady_states(m, p)
res = explore(m, p; param1 = "b", range1 = (1.0, 3.5), param2 = "a", range2 = (0.5, 1.5))
summarize(res)
save_results(res, "brusselator.json")   # every branch and bifurcation in one file; results_dict(res) for a dictionary
```

`forca continue` writes the same file, `results.json`, next to every diagram, so that it can be used from Python or
anything else that reads JSON ([docs/src/results.md](docs/src/results.md)).

## The browser app

![The browser app showing the bifurcation diagram and the two-parameter diagram of the Wilson–Cowan model](docs/src/assets/app/wilson_cowan.png)

```
forca app-setup                       # first time: Python packages + the app's Julia environment
forca app                             # opens in your browser (or: make app-setup, make app)
```

Choose a project, a parameter file and a saved parameter set, type the
parameter values in, and run `forca continue` (steady-state, all,
pattern, cycle, two-par), `onset`, `sim` or `check` with a button. Each run
is an ordinary `forca` command, shown above the button to copy into a
terminal, and its results go to the same place. Continuations are drawn as
interactive diagrams (steady states, limit-cycle max/min, patterns, named
bifurcations); pictures and animations are shown as they are. See
[docs/src/app.md](docs/src/app.md).

## Examples and tutorials

Start with the example projects, each a small folder with one model file,
one parameter file and a tutorial: `projects/example-rabbits-foxes/` (a prey
and its predator, [tutorial](docs/src/projects/rabbits_foxes.md)) and
`projects/example-rabbits-foxes-space/` (the same two spreading in space, a
simple PDE, [tutorial](docs/src/projects/rabbits_foxes_space.md)),
`projects/example-coat-patterns/` (spots and stripes, a PDE in 2D,
[tutorial](docs/src/projects/coat_patterns.md)),
`projects/example-squirrels/` (grey squirrels replace the red ones in a wood,
[tutorial](docs/src/projects/squirrels.md)) and `projects/example-epidemic/` (an
epidemic that spreads and comes back, travelling waves in a PDE,
[tutorial](docs/src/projects/epidemic.md)). Copy one to begin a project of your own.

Classic models, each with a parameter file in `examples/params/` and a
step-by-step tutorial in the docs (from YAML to the diagram), simplest
first: `fold`, `pitchfork`, `hopf` and `cusp` (normal forms),
`brusselator`, `predator-prey` (Rosenzweig–MacArthur), `morris-lecar`,
`lorenz` and `roessler` (period doublings to chaos). `wilson-cowan` (excitatory and inhibitory cells, 1972) has files but no
tutorial yet. Try `make continue PARAMS=examples/params/morris-lecar.toml`.

`projects/example-neural-field/` holds E–I next-generation neural field models with gap junctions (Byrne, Ross,
Nicks & Coombes 2022, *Brain Topography* 35:36–53): `nogap`, `gap-ii`, `gap-all` and `gap-ii-conductance`. They
reproduce the hand-written code of [Neural_Field_with_gaps](https://github.com/Jamesafross/Neural_Field_with_gaps),
which Forca grew out of, to round-off.

Your own projects do not have to be in this folder. Set `FORCA_PROJECTS` to a folder of them, each with `models/` and
`params/`, and they are found by name too (see [the docs](docs/src/projects/index.md)).

Delays and space: `hutchinson`, `mackey-glass` and `delayed-neurons` (DDEs),
`brusselator-turing` (Turing patterns), `diffusive-logistic-delay` (a DDE on a
grid), `delayed-neural-field` (conduction and synaptic delays) and `own-kernel` (a neural
field whose kernel is a formula in the model file), each with
a parameter file in `examples/params/`:

```yaml
# examples/models/hutchinson.yaml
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

## Documentation

`make docs` builds the site in `docs/build`; the source is in
[docs/src](docs/src). Every function has a docstring (`?name` in the REPL).

## Code style

The Julia code follows the [Blue style](https://github.com/JuliaDiff/BlueStyle)
with lines of at most 92 characters. `make format` applies it with
[JuliaFormatter](https://github.com/domluna/JuliaFormatter.jl) (settings in
`.JuliaFormatter.toml`), and the `format` check on GitHub fails when a file
is not formatted. The formatter does not wrap comments and docstrings: keep
those within 92 characters by hand, apart from tables and long messages.
An assignment goes in an `if` block, not after `&&` or `||`
(`cond && return x` and `cond || continue` are fine).

`make hooks`, once per clone, makes git check the format at every commit: it
formats the Julia files you changed and stops the commit if there was
something to change, so you can look and commit again.

## Tests

`make test` runs all of them. `make test-auto` runs only the comparisons with
AUTO-07p, in [test/auto](test/auto), where the README says how to add one.

## Licence

MIT, see [LICENSE](LICENSE).
