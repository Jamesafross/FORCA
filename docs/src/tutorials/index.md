# Tutorials

These tutorials start with the smallest possible model, one equation and one
parameter, and add one idea at a time. Each one goes from the model file,
through `make continue`, to the XPP-style diagram, and every model and
parameter file used here ships with Forca in `examples/`. Tutorial 9 is different: a
model with twenty parameters, where the first question is where to look. It uses the
`forca` command and the files in `projects/example-neural-field/`. Tutorial 10 starts where a diagram is finished, and
needs only tutorial 7. Tutorial 11 carries on from the Lorenz system.

New to Forca? [Rabbits and foxes](@ref project_rabbits_foxes) goes through a whole
project with the `forca` command, from the folder to the results, and
[rabbits and foxes in space](@ref project_rabbits_foxes_space) does the same for a PDE.

| | tutorial | model | what it adds |
|---|---|---|---|
| 1 | [The fold](@ref tutorial_fold) | ``\dot x = \mu - x^2`` | writing a model file, `make check`, `make continue`, reading the diagram |
| 2 | [The pitchfork](@ref tutorial_pitchfork) | ``\dot x = \mu x + l x^3`` | branch points, changing a parameter with `SET` |
| 3 | [The Hopf bifurcation](@ref tutorial_hopf) | Hopf normal form | limit cycles, max/min and Floquet stability, a second parameter |
| 4 | [The cusp](@ref tutorial_cusp) | ``\dot x = h + r x - x^3`` | hysteresis, fold curves and a cusp point |
| 5 | [The Brusselator](@ref tutorial_brusselator) | chemical oscillator | checking against a formula, simulating with `make sim` |
| 6 | [Predator and prey](@ref tutorial_predator_prey) | Rosenzweig–MacArthur | `expressions`, several steady states, transcritical bifurcations |
| 7 | [The Morris–Lecar neuron](@ref tutorial_morris_lecar) | Morris–Lecar | many parameters, a fold of cycles and bistability, step sizes |
| 8 | [The Lorenz system](@ref tutorial_lorenz) | Lorenz | three variables, `record`, symmetry and chaos |
| 9 | [From a sweep to bifurcations](@ref tutorial_sweep) | E–I neural field with gap junctions | bounds, sampling, choosing a set, patterns, cycles and hysteresis, a map in two parameters |
| 10 | [Your own figure from a diagram](@ref tutorial_own_figures) | Morris–Lecar, two neurons | `results.json`, from Python or Julia: firing-rate curves |
| 11 | [The Rössler system](@ref tutorial_roessler) | Rössler | period doublings one after another, and chaos: the Lyapunov exponent |

To follow along, clone the repository and run `make setup` once (see
[Getting started](../getting_started.md)). Every command below is run from the repository
folder. A continuation takes from about a minute (tutorial 1, most of it
compiling) to a few minutes (tutorials 7 and 8).
