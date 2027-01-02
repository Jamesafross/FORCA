# Contributing to Forca

Bug reports, questions, example models and code are all welcome. Issues marked
[good first issue](https://github.com/Jamesafross/FORCA/labels/good%20first%20issue)
are small and say where to start. For a new feature or a change to the numerics, please open an
issue first, so that we can agree on it before you spend time on it.

## Reporting a bug

Open an [issue](https://github.com/Jamesafross/FORCA/issues) with

- the model file (`.yaml`), with its settings, as small as you can make it;
- the command you ran, what it printed, and what you expected;
- your Julia version (`julia --version`) and operating system.

A wrong number is a bug too. Say what you compared it with: a formula, a paper, or another program such as AUTO or XPP.

## Setting up

You need Julia 1.10 or later, `git` and `make`. Fork the repository on GitHub, then:

```
git clone https://github.com/YOUR-NAME/YOUR-FORK
cd YOUR-FORK
make setup        # installs the packages; the first time takes 10 minutes or more
make test         # the whole test suite
```

`make test` runs the files in up to four processes at once, if the computer has the processors
and about 3.5 GB of memory for each; `FORCA_TEST_PROCESSES=1 make test` uses one.

The tests are in folders with the same names as those of `src/`, and a new file in one of them runs
without any other change. Two more folders compare what Forca finds for a whole model:
`test/exact/<model>.jl` with a solution worked out by hand, and `test/auto/<model>/` with AUTO-07p. While you work, a part of them is quicker:

```
make test-part DIR=pde                 # one folder, or several: DIR="pde delays"
julia --project=cli -e 'include("test/helpers.jl"); include("test/pde/space.jl")'    # one file
```

Forca compiles its most used commands when it is installed, so that they and the tests start
quickly. That takes about six minutes each time a file in `src/` changes. While you work on
`src/`, you can switch it off: then a change costs about a minute, and the first diagram of every
run two or three more. Put this in `cli/LocalPreferences.toml`, which git ignores, and take it
out when you are done:

```toml
[Forca]
precompile_workload = false
```

## Where things are

| folder | what is in it |
|---|---|
| `src/` | the package, one folder for each kind of work: [src/README.md](src/README.md) is the map |
| `ext/` | the figures, loaded only with Plots.jl |
| `bin/`, `scripts/`, `cli/` | the `forca` command and its environment |
| `app/` | the browser app (Python, Streamlit) |
| `examples/` | the models that come with Forca: [examples/README.md](examples/README.md) lists them |
| `projects/` | for a user's own work, which git ignores |
| `docs/src/` | the website |
| `test/` | the tests; `test/auto/` compares Forca with AUTO-07p |

The map also follows one command, `forca continue`, from what you type to the saved diagram.

## Adding an example

An example needs no change to the code: a model file, with its settings, and a page. The steps are
in [Adding an example to Forca](docs/src/projects/index.md#adding-an-example-to-forca). A model
with an answer that can be worked out by hand is the most useful, because it is also a test.

## Pull requests

1. Work on a branch of your fork, and keep one pull request to one subject.
2. Add a test. For numerics, compare with something independent of the code: a formula, a
   published value, a simulation, or AUTO-07p ([test/auto](test/auto/README.md) says how to add
   a comparison; `make test-auto` runs only those).
3. Document it: a docstring for a new function, and the page in `docs/src/` if a command, an
   option or a result changes. `make docs` builds the site in `docs/build`.
4. Run `make format`, `make types`, then `make test`. GitHub runs the same checks on the pull request.

If a change alters the numbers that Forca gives, say so in the pull request, with an example
before and after.

### Code style

The Julia code follows the [Blue style](https://github.com/JuliaDiff/BlueStyle) with lines of at
most 92 characters. `make format` applies it with
[JuliaFormatter](https://github.com/domluna/JuliaFormatter.jl) (settings in
`.JuliaFormatter.toml`), and the `format` check on GitHub fails when a file is not formatted. The
formatter does not wrap comments and docstrings: keep those within 92 characters by hand, apart
from tables and long messages. An assignment goes in an `if` block, not after `&&` or `||`
(`cond && return x` and `cond || continue` are fine).

`make hooks`, once per clone, makes git check the format at every commit: it formats the Julia
files you changed and stops the commit if there was something to change, so that you can look and
commit again.

### Types

Arguments that have one kind of value say so: `m::Model`, `p::Parameters` (the parameter values of
a model), `cfg::AbstractDict`. Write numbers as `Real` and states as `AbstractVector`, not
`Float64` and `Vector{Float64}`: the derivatives (ForwardDiff) pass numbers of their own through
the same functions. Fields of a struct always get a type. Variables inside a function need none,
Julia works those out.

`make types` runs [JET](https://github.com/aviatesk/JET.jl), which follows the types through the
whole package without running it, and lists calls that no method accepts, misspelt fields, and
variables that may not be defined. It takes about five minutes. GitHub runs it as the check
`types`. How far JET follows a value can differ a little between two installations, so GitHub may
list a place that your machine does not. For a value that may be `nothing`, the check has to be
on a local variable (`x = m.space; isnothing(x) && ...`), or use `@something`, not `something`.

### AI tools

You may use them. Say so in the pull request, and only send code that you have read, tested and
can explain yourself.

## Releases (for maintainers)

1. Set the new `version` in `Project.toml` ([semantic versioning](https://semver.org): before
   1.0, a breaking change raises the middle number) and merge it into `main`.
2. Comment `@JuliaRegistrator register` on that commit on GitHub, with release notes below it.
   This needs the [Registrator app](https://github.com/JuliaRegistries/Registrator.jl) on the
   repository.
3. When the version is in Julia's General registry, TagBot makes the tag and the GitHub release.
4. Start the `CI` workflow by hand for the new tag (Actions, CI, Run workflow, choose the tag).
   That builds the website for the release: GitHub does not start it for a tag made by TagBot.

## Licence

Forca is under the [MIT licence](LICENSE), and so is what you contribute.
