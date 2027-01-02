# Getting started

## Install

Forca needs Julia 1.10 or later. From a clone of the repository:

```
make setup        # installs Forca, Plots (for figures) and the docs tools
make install      # puts the forca command on your PATH (a link in ~/.local/bin)
make test         # runs the test suite
```

`make setup` builds two small environments: `cli/` (Forca + Plots, used by
the make commands) and `docs/` (Documenter). To use Forca in your own
project instead: `] add https://github.com/Jamesafross/FORCA`. That gives you the Julia functions; the
`forca` command and the browser app need the clone.

## The forca command

```
forca use morris-lecar      # the settings file to work with, until you change it
forca check                 # steady states + stability (instant)
forca continue              # automatic bifurcation diagram
forca sim I=100             # time series, with one parameter changed
forca help                  # everything
```

It works from any folder; see [The forca command](command.md). To learn it on a
complete small project, follow [the rabbits and foxes example](@ref project_rabbits_foxes).

## The browser app

If you would rather click than type commands, the same things can be done from a page in your browser:

```
forca app-setup             # first time only
forca app                   # opens http://localhost:8501
```

[The browser app](app.md) shows it with pictures.

## The make commands

Everything `forca` does can also be run with make, from the Forca folder.
Every command takes the same options:

| option | meaning |
|---|---|
| `PARAMS=file.yaml` | the settings file (default `params/default.settings.yaml`) |
| `MODEL=name` or `MODEL=path.yaml` | the model: an example name (`make models`) or your own file |
| `SET="a=1 section.b=2"` | one-off changes: a model parameter (`b=2.5`) or a setting (`continuation.range1=[1.0,3.0]`) |
| `MODE=…` | the mode of `sim` and `explore` |
| `STAGE=…` | one stage of `pipeline` |
| `THREADS=auto` | Julia threads (sampling runs in parallel) |

```
make check                          # steady states + stability (instant)
make continue                       # automatic continuation (BifurcationKit)
make diagram                        # redraw the XPP-style diagram (SET="diagram.y=y" …)
make instabilities                  # where the uniform state loses stability, at every wavelength + onset map
make onset FROM=turing_hopf:3 VARY=kappa  # exact bifurcations around a sampled or bank set
make continue MODE=all FROM=turing:1 VARY=kappa   # name every bifurcation, follow the patterns and cycles from them
make continue MODE=two-par FROM=turing:1 VARY=kappa,s   # onset curves in two parameters
make sim                            # point-model time series
make sim MODE=space                 # the model in space: a PDE or a neural field
make explore                        # MODE=sample (default) | sweep | sensitivity
make pipeline                       # all stages, or STAGE=select | events | simpast
make models                         # list the example models
make docs                           # build this site in docs/build
make help                           # everything above
```

Without make: `julia --project=cli -t auto scripts/run.jl <command> [mode] [file.yaml] [name=value ...]`.

Results go to `results/<settings file>[__<overrides>]/<command>/` in the
working directory, always with a `params_used.yaml` that you can pass back as
`PARAMS=` to reproduce the run.

## A typical session

```
make check                                   # what steady states are there?
make continue                                # where do they change stability?
make sim SET="b=2.5"                         # what happens just past that Hopf?
make explore MODE=sensitivity                # which parameters matter?
make instabilities PARAMS=examples/delayed-neural-field/delayed-neural-field.yaml   # spatial instabilities of a neural field
```

## From Julia

```julia
using Forca, Plots          # Plots is optional: figures are drawn when it is loaded
m = load_model("examples/brusselator/brusselator.yaml")
p = model_params(m; a = 1.2)
states = find_steady_states(m, p)
res = explore(m, p; param1 = "b", range1 = (1.0, 3.5),
                    param2 = "a", range2 = (0.5, 1.5))
summarize(res)
save_results(res, "brusselator.json")   # every branch and bifurcation; results_dict(res) for a dictionary

cfg = load_config("params/default.settings.yaml"; overrides = ["b=2.5"])
run_simulation(cfg)          # what `make sim` does
```

Every function has a docstring: `?find_steady_states` in the REPL, or the
[API reference](api.md).
