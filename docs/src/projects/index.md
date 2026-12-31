# Example projects

Each example is a small, complete project from biology: a folder in
`projects/` with one model file and one parameter file, and a tutorial here
that goes through it with the `forca` command. Start with the first one.

| | example | question | what it shows |
|---|---|---|---|
| 1 | [Rabbits and foxes](@ref project_rabbits_foxes) | when do the foxes die out? | the files, every basic command, starting your own project |
| 2 | [Rabbits and foxes in space](@ref project_rabbits_foxes_space) | how large a wood do they need? | a PDE on a line |
| 3 | [Animal coat patterns](@ref project_coat_patterns) | when do spots or stripes appear? | a PDE on a square, Turing patterns |
| 4 | [Red and grey squirrels](@ref project_squirrels) | can they share a wood? | two competitors, one replaces the other |
| 5 | [An epidemic that travels](@ref project_epidemic) | how fast does it spread, and does it come back? | travelling waves in a PDE and their stability, on a line and a square |

Neural fields have a project too, `projects/example-neural-field`, described in
[Example: neural field models](@ref).

For single kinds of bifurcation, one at a time, see the
[Tutorials](../tutorials/index.md).

## Your own projects

A project is a folder with `models/` and `params/`. It can be anywhere: put your projects in one folder, say
`~/my-projects`, and add this line to `~/.bashrc` (or `~/.zshrc`):

```
export FORCA_PROJECTS=~/my-projects
```

`forca use NAME`, `-m MODEL` and the browser app then find them like the examples (and before them, if two have the
same name). Several folders are separated by `:`. Results go to `results/` in the Forca folder, or to the folder you
set as `FORCA_RESULTS` in the same way.

## Adding an example to Forca

1. Copy `projects/example-rabbits-foxes` (or `-space`) to
   `projects/example-<name>`, and name the two files `<name>.yaml` and
   `<name>.toml`. `forca use <name>` then finds it. The test suite loads every
   project's files, so nothing has to be registered.
2. Write its page, `docs/src/projects/<name>.md`, and add it to the list in
   `docs/make.jl` and to the table above.
3. If the model has an answer that can be worked out by hand, check it in the
   "example projects" tests in `test/runtests.jl`.
