# Forca

```@raw html
<div class="forca-hero">
  <p class="forca-tagline">From equations to bifurcation diagrams, without writing continuation code.</p>
  <p>Forca is a Julia tool in the spirit of XPP and AUTO. You write a model in a short text file. Forca finds its steady states,
  follows them, their limit cycles and their spatial patterns as parameters change, and simulates what happens beyond each bifurcation.</p>
</div>
<div class="forca-buttons">
```

[Get started](getting_started.md)
[Tutorials](tutorials/index.md)
[Source on GitHub](https://github.com/Jamesafross/FORCA)

```@raw html
</div>
```

## One file, three commands

The Morris–Lecar neuron is one of the examples. Its parameter file names the model and the range to explore:

```
forca use morris-lecar
forca continue
forca sim I=100
```

![Bifurcation diagram of the Morris–Lecar neuron: steady states, two Hopf points, and limit cycles with their folds](assets/tutorials/morris_lecar.png)

No starting point was given: `forca continue` found the steady states, the two Hopf points, the limit cycles between them and
their stability, and then followed the Hopf points in a second parameter. The [tutorial](@ref tutorial_morris_lecar) goes through it.

A model is this short:

```yaml
name: fold
parameters:
  mu: 1.0
variables:
  x: [-3.0, 3.0]
equations:
  x: mu - x^2
```

## What it does

| | |
|:---|:---|
| **Ordinary differential equations** | Steady states, folds, Hopf points, limit cycles, and codimension-2 points in two parameters. [Continuation](continuation.md) |
| **Delay equations** | Write `x(t - tau)` in an equation. Stability comes from the exact characteristic equation. [Delays](delays.md) |
| **Reaction–diffusion equations** | Turing analysis, branches of patterns, and simulation on a line, a square or a map. [PDEs](space.md) |
| **Neural fields** | Nonlocal kernels with conduction delays, on a ring or a sheet: Turing, Hopf and Turing–Hopf onsets, then the patterns and waves themselves. [Field instabilities](field.md) |
| **Parameter searches** | Thousands of random parameter sets, sorted by what they do. [Exploring](exploring.md) |
| **A browser app** | The same commands with buttons and interactive diagrams, on your own computer. [The app](app.md) |

## Patterns and maps

![Spots and stripes forming from noise in a reaction–diffusion model](assets/projects/coat_stripes.png)

Stripes growing out of noise, from the example on [animal coat patterns](@ref project_coat_patterns).

![Grey squirrels spreading over Great Britain and Ireland as red squirrels disappear](assets/projects/squirrels_map.gif)

Grey squirrels replacing red ones, from the example on [a map of Britain and Ireland](@ref project_squirrels_map).

## Every result can be repeated

One parameter file drives every command, so a simulation uses exactly the parameters of the diagram it checks. Each result
folder contains a `params_used.toml` that runs it again.

## What to know before you rely on it

Forca is young research software (version 0.1) and its commands may still change.

- It has been tested on Linux only. The `forca` command is a shell script, so Windows needs WSL.
- The first installation compiles many packages and takes 15 to 20 minutes.
- Spots and other patterns that vary in two directions can be simulated but not followed. On a sheet, continuation covers straight stripes.
- For delay equations, steady states are followed but limit cycles are not.

The continuation of steady states and limit cycles is done by
[BifurcationKit.jl](https://github.com/bifurcationkit/BifurcationKit.jl) (Veltz 2020). Please cite it as well if you use those results.
If you need full control over a continuation, use it directly.
