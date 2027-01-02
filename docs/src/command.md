# The forca command

`make install`, once, links `forca` into `~/.local/bin` (`BIN=folder` for
another folder) and tells you if that folder is not on your PATH. The command
then works from any folder, and follows this copy of Forca when you update it.

```
forca <command> [mode] [set] [settings file] [name=value …] [--option value …]
```

`forca help` lists the commands and `forca <command> --help` the options of one.

## The file to work with

```
forca use neural-field-turing           # a file that comes with Forca, by name
forca use ~/study/my-model.yaml         # your own, by path
forca use                               # which one is it? and the names to choose from
```

It is a model file with [settings](parameters.md), or a settings file that names its model. Forca
remembers it until the next `forca use`. To use another just once, name it
in the command: `forca continue morris-lecar` or `forca check -p file.yaml`.

Results go to `results/` in the Forca folder (or to the folder set as `FORCA_RESULTS`), whatever folder you are in. If
the settings file is your own and lives elsewhere, they go to `results/` next
to it. `-o folder` chooses another place.

## Changing values

| write | to change |
|---|---|
| `etaI=-14.5` | a model parameter |
| `--t-end 3000` | a setting of the command (here `t_end` in `simulate_space` or `simulate`) |
| `--gif`, `--no-gif` | an on/off setting |
| `--range1 -20,0` | a list |
| `--2d` | two space dimensions: `field.dimension: 2`, or for a PDE `space.dimensions: 2` |
| `--sample.decimals 2` | any other setting, with its section |
| `--sample.ranges.etaI=-8,5` | the bounds of one parameter in a sweep |

They can be given in any order. A misspelt option is an error that suggests
the right one, before anything runs.

## Parameter sets

`turing:1` is the first set labelled turing by `forca explore`, and
`bank:name` a set saved in the bank. `sim`, `compare`, `continue`, `onset` and `bank add` take one:

```
forca explore --n 2000                  # sample parameter space
forca sim turing:1 --gif --t-end 3000   # simulate a set
forca explore --2d --static             # search in 2D; simulate which turing sets stay static
forca sim static:1 --2d --gif           # the first of those
forca sim turing:1 etaI=0.4             # the same set with one value changed
forca replot --t-plot 500               # redraw the last simulation in space (neural fields)
forca replot --gif --show RI            # the same, as a GIF of RI only
forca compare turing:1 --vary etaI --values 0,0.4,0.8 --gif   # the set at three values, side by side
forca compare turing:1 --vary etaI,etaE,c --2d --gif          # several parameters, one at a time: a GIF for each
forca onset turing:1 --vary etaI        # the exact bifurcation next to it
forca continue all turing:1 --vary etaI   # name every bifurcation and follow the patterns and cycles from them
forca continue all neural-mass --search-cycles 4   # also look for cycles that start at no Hopf point (isolas)
forca continue pattern turing:1 --vary etaI --2d   # only the static pattern, as stripes in 2D
forca continue wave turing_hopf:1 --vary etaI   # the travelling wave: shape, speed, stability (ring only)
forca continue two-par turing:1 --vary etaE,sigmaIE --both   # onset curves in two parameters, 1D and 2D
forca continue all turing:1 --vary etaE,sigmaIE --line=0,3,15,6   # move two parameters together, along a line in that plane
forca bank add stripes turing:1 --note "six peaks"
forca sim bank:stripes --2d
```

`sim` simulates the model in space when you give a set or an option such as
`--gif` or `--2d`, and otherwise at a single point (`forca sim space` to choose).
The model file decides how: one with a `space` section is a PDE, one with a
`field` section a neural field.
`replot`, `compare`, `sample`, `regroup`, `sweep` and `sensitivity` work as commands of
their own.

## How long is left

A simulation or GIF that takes more than half a second shows a progress bar:

```
  t = 52.6 of 180 (29%) [========                      ] 6 min 10 s elapsed, ~17 min 2 s left
```

The time left is worked out from the speed of the last third of the run so far,
so it changes if the simulation slows down once a pattern has formed. If the
output goes to a file (`forca sim … > run.log`), a line is written every 20
seconds instead.

## From make to forca

| make | forca |
|---|---|
| `make sim MODE=space PARAMS=f.yaml SET="simulate_space.set=turing:1 simulate_space.gif=true"` | `forca sim turing:1 --gif -p f.yaml` |
| `make explore MODE=regroup SET="sample.keep=[turing]"` | `forca regroup --keep turing` |
| `make onset FROM=turing:1 VARY=etaI` | `forca onset turing:1 --vary etaI` |
| `make continue MODE=pattern FROM=turing:1 VARY=etaI` | `forca continue pattern turing:1 --vary etaI` |
| `make continue MODE=two-par FROM=turing:1 VARY=etaE,sigmaIE` | `forca continue two-par turing:1 --vary etaE,sigmaIE` |
| `make bank MODE=add NAME=stripes FROM=turing:1` | `forca bank add stripes turing:1` |
| `make pipeline STAGE=events` | `forca pipeline events` |
| `make setup`, `make app`, `make test`, `make docs` | `forca setup`, `forca app`, … |

The make commands stay as they are. Both give the same results in the same
`results/` folder. The name of a run's folder lists its options, in name order
for `forca` and as typed for make, so `forca replot` with a set may not find
a run made with make.
