# Examples

Everything that comes with Forca is in `examples/`, one folder for each. These are small, complete studies
from biology, each with a tutorial here that goes through it with the `forca` command. Start with the first one.

| | example | question | what it shows |
|---|---|---|---|
| 1 | [Rabbits and foxes](@ref project_rabbits_foxes) | when do the foxes die out? | the files, every basic command, starting your own project |
| 2 | [Rabbits and foxes in space](@ref project_rabbits_foxes_space) | how large a wood do they need? | a PDE in 1D |
| 3 | [Animal coat patterns](@ref project_coat_patterns) | when do spots or stripes appear? | a PDE on a square, Turing patterns |
| 4 | [Red and grey squirrels](@ref project_squirrels) | can they share a wood? | two competitors, one replaces the other |
| 5 | [An epidemic that travels](@ref project_epidemic) | how fast does it spread, and does it come back? | travelling waves in a PDE and their stability, in 1D and 2D |

Neural fields are in `examples/neural-field`, described in
[Example: neural field models](@ref).

The smaller models in `examples/` show one thing at a time. Most have a page in the
[Tutorials](../tutorials/index.md); those with delays or space are in
[Delay differential equations](../delays.md) and [PDEs and spatial DDEs](../space.md).

## Your own projects

A project is a folder with these files:

| file | what it holds |
|---|---|
| `NAME.yaml` | a model (its equations, and the values of its parameters) and the settings of each command |
| `NAME.settings.yaml` | only for another study of a model: the line `model: NAME`, and what differs from the model's own file |
| `bank.yaml` | saved parameter sets, if you have any ([`forca bank`](../command.md)) |

Start with one file. When you want to keep a second set of parameter values or ranges for the same model, give it
a settings file, as `morris-lecar-class1.settings.yaml` next to `morris-lecar.yaml` in `examples/morris-lecar`
([more about it](@ref "A second study of a model")). A project can have several models. The name before the ending is
what you type: `forca continue morris-lecar-class1`.

Put it in `projects/` of the Forca folder, which is there for your own work: git ignores what is in it. Or keep
your projects in a folder of their own, say `~/my-projects`, and add this line to `~/.bashrc` (or `~/.zshrc`):

```
export FORCA_PROJECTS=~/my-projects
```

`forca use NAME`, `-m MODEL` and the browser app then find them like the examples (yours first, if two have the
same name). Several folders are separated by `:`. Results go to `results/` in the Forca folder, or to the folder you
set as `FORCA_RESULTS` in the same way.

### Projects made for Forca 0.1

They keep working as they are: the model in `models/NAME.yaml`, the settings in `params/NAME.toml`, and the saved
sets in `bank.toml` and `bank.local.toml`. There is no need to change them.

To change one all the same, move the model up into the project's folder and write its settings below the
equations. `[continuation]` becomes `continuation:`, and a line `param1 = "mu"` under it becomes `  param1: mu`, two
spaces in. Your own sets need no work: with the first set or run that you save, Forca writes all of
`bank.local.toml` to `bank.local.yaml`, and leaves the old file as it is.

## Adding an example to Forca

1. Copy `examples/rabbits-foxes` (or `-space`) to
   `examples/<name>`, and name the file `<name>.yaml`. `forca use <name>` then finds it. The test suite loads every
   example's files, so nothing has to be registered.
2. Write its page, `docs/src/projects/<name>.md`, and add it to the list in
   `docs/make.jl` and to the table above.
3. If the model has an answer that can be worked out by hand, check it in the
   "studies from biology" tests in `test/package/examples.jl`.
