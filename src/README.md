# Where things live in the code

One folder for each kind of work. Every file starts with a comment that says what it does and how.

| folder | what it does | start with |
|---|---|---|
| `models/` | reads a model and its parameters: the YAML file becomes a fast right-hand side with exact Jacobians | `model_file.jl` |
| `stability/` | finds steady states and their growth rates, for the point model and at every wavenumber of a field | `steady_states.jl` |
| `delays/` | eigenvalues, simulation and continuation of delay equations | `delays.jl` |
| `continuation/` | follows steady states, limit cycles, patterns and waves, and finds their bifurcations | `continuation.jl` |
| `simulation/` | runs a model in time: at a point, on a ring, in 2D | `simulate.jl` |
| `pde/` | puts a PDE on a grid, then follows or simulates it; every derivative in space is made of the gradient and divergence in `operators.jl` | `space.jl` |
| `explore/` | samples and sweeps parameter space, and keeps the sets worth keeping | `sample.jl` |
| `commandline/` | the commands: what you type, and the function that each one runs | `commands.jl` |

`Forca.jl` loads the files in the order they need each other and lists what the package exports.
`old_names.jl` keeps the names of functions that were renamed (`commandline/old_names.jl`: commands and settings).
`output.jl` has the helpers that save tables and figures, used by every command.
`precompile.jl` runs a few small jobs at install, so that commands start quickly.

Outside `src/`: the figures are in `ext/ForcaPlotsExt/` (loaded with Plots), the browser app in `app/`, the
tests in `test/` (the same folders as here, with `test/exact/` and `test/auto/` for whole models against an exact solution and AUTO), and the scripts behind `forca` and `make` in `scripts/`.

## What happens in `forca continue morris-lecar`

1. `bin/forca` starts Julia. `parse_args` in `commandline/cli.jl` works out the command, the file with the settings and
   the options.
2. `main` in `commandline/commands.jl` looks the command up in the table `COMMANDS` and finds `run_continuation`.
3. `load_config` in `models/config.jl` reads the settings (`models/settings_file.jl`), and `load_model` in `models/model_file.jl`
   compiles the equations.
4. `run_continuation` in `continuation/continuation.jl` calls `explore`: `find_steady_states`
   (`stability/steady_states.jl`) gives the starting points, BifurcationKit follows them, and
   `cycles_from_hopf` (`cycles.jl`) follows the limit cycles.
5. It saves the CSV files, `results.json` (`results.jl`) and the figure (`diagram.jl`).

The other commands have the same shape: a function `run_…` that reads the settings, calls the function that does
the work, and saves and prints the results. To use Forca from Julia, call the middle one, such as `explore`.

## The files of `continuation/`

| file | command | what it follows |
|---|---|---|
| `continuation.jl` | `forca continue` | steady states, with folds, Hopf points and two-parameter curves |
| `cycles.jl` | `forca continue cycle` | limit cycles from a Hopf point, and their stability |
| `patterns/` | `forca continue pattern` | static Turing patterns |
| `waves/` | `forca continue wave` | travelling waves |
| `branches.jl` | `forca continue all` | all of these, each bifurcation with a name |
| `two_par/` | `forca continue two-par` | onset curves in the plane of two parameters |
| `onset.jl` | `forca onset` | nothing: solves for the exact bifurcations around one set |
| `line.jl` | `--line` | lets two parameters move together along a line |
| `diagram.jl`, `results.jl` | `forca diagram` | redraws a saved diagram; saves one as JSON |

Each of the three folders has the same parts: the equations, following a branch (`follow.jl`, or one file for
each kind of curve in `two_par/`), stability, and what is printed and saved (`output.jl`).

## The files of `simulation/`

| 1D (ring) | 2D | what it does |
|---|---|---|
| `ring_equations.jl` | `sheet_equations.jl`, `sheet_transforms.jl`, `sheet_history.jl` | the field equations on the grid, with delays |
| `field_start.jl` | (the same) | settings, and the state a run starts from |
| `simulate_field.jl` | `simulate_sheet.jl`, `sheet_steps.jl` | the run itself |
| `../explore/ring_dynamics.jl` | `sheet_dynamics.jl` | names what the run ended in |
| `simulate_field.jl` | `sheet_output.jl` | saves and plots it |

`simulate.jl` runs a point model; `edges.jl` and `grid.jl` are the absorbing edges and the automatic choice of grid.

## Names used throughout

| name | meaning |
|---|---|
| `m` | the [`Model`](models/model.jl) |
| `p` | its parameter values ([`ParameterValues`](models/parameters.jl)), used like a named tuple |
| `u` | a state: one number for each variable, in the order of the model file |
| `cfg` | the settings as a dictionary, with the loaded model in `cfg["_model"]` |
| `fs` | `FieldSettings`: the wavenumbers `ks` that are looked at |
| `L` | a `Level` (point model or field) in `stability/` and `continuation/`; the length of the domain in `simulation/` and `pde/` |
| `k`, `λ` | a wavenumber, and the growth rate (complex) at it |
| `_name` | a function only its own file, or a close neighbour, uses |
| `name!` | a function that changes its first argument |
