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
| `NAME.model.yaml` | a model: its equations, and the default values of its parameters |
| `NAME.settings.toml` | what to do with a model: `model = "NAME.model.yaml"`, parameter values that differ, and the settings of each command |
| `bank.toml` | saved parameter sets, if you have any ([`forca bank`](../command.md)) |

A model can have several settings files, such as `morris-lecar.settings.toml` and
`morris-lecar-class1.settings.toml` in `examples/morris-lecar`, and a project can have several
models. The name before the ending is what you type: `forca continue morris-lecar-class1`.

Put it in `projects/` of the Forca folder, which is there for your own work: git ignores what is in it. Or keep
your projects in a folder of their own, say `~/my-projects`, and add this line to `~/.bashrc` (or `~/.zshrc`):

```
export FORCA_PROJECTS=~/my-projects
```

`forca use NAME`, `-m MODEL` and the browser app then find them like the examples (yours first, if two have the
same name). Several folders are separated by `:`. Results go to `results/` in the Forca folder, or to the folder you
set as `FORCA_RESULTS` in the same way.

### Projects made for Forca 0.1

They keep working as they are, with plain names in two folders, `models/NAME.yaml` and `params/NAME.toml`. To
change one to the new layout, move the files up into the project's folder, give them the new endings, and change
`model = "../models/NAME.yaml"` to `model = "NAME.model.yaml"` in the settings files. In `bank.toml` the old
`model` lines may stay: a model that has moved is found by its name.

## Adding an example to Forca

1. Copy `examples/rabbits-foxes` (or `-space`) to
   `examples/<name>`, and name the two files `<name>.model.yaml` and
   `<name>.settings.toml`. `forca use <name>` then finds it. The test suite loads every
   example's files, so nothing has to be registered.
2. Write its page, `docs/src/projects/<name>.md`, and add it to the list in
   `docs/make.jl` and to the table above.
3. If the model has an answer that can be worked out by hand, check it in the
   "studies from biology" tests in `test/package/examples.jl`.
