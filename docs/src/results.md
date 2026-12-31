# [Using a diagram elsewhere](@id using_results)

Every `forca continue` writes `results.json` next to its figure: every branch and every bifurcation of the
diagram in one file, for your own plots and analysis. There is nothing to switch on.

```
forca continue morris-lecar
# … Saved results in results/morris-lecar/continuation
```

[Tutorial 10](@ref tutorial_own_figures) works through an example. The layout is the same for steady states, limit cycles, patterns, waves, PDEs and two-parameter curves.

## In Python

The file is plain JSON, so it needs no package of Forca's:

```python
import json
import matplotlib.pyplot as plt

d = json.load(open("results/morris-lecar/continuation/results.json"))

for q in d["points"]:
    print(q["name"], q["type"], q["param"])            # H1 hopf 93.857…

y = "V"
for b in d["branches"]:
    for key in ("values", "max", "min"):               # a steady branch has values, the others max and min
        if key in b:
            for wanted, style in ((True, "-"), (False, ":")):
                line = [v if s == wanted else None for v, s in zip(b[key][y], b["stable"])]
                plt.plot(b["param"], line, style, color="k" if b["type"] == "steady" else "C0")
plt.xlabel(d["param_name"]); plt.ylabel(y)
plt.show()
```

MATLAB reads it with `jsondecode(fileread("results.json"))`, R with `jsonlite::fromJSON("results.json")`.

## In Julia

[`results_dict`](@ref) gives the same thing as a dictionary, without a file; [`save_results`](@ref) writes the file
and [`load_results`](@ref) reads it back:

```julia
using Forca
m = load_model("examples/models/morris-lecar.yaml")
res = explore(m, model_params(m); param1 = "I", range1 = (0.0, 250.0))

d = results_dict(res)
hopf = [q["param"] for q in d["points"] if q["type"] == "hopf"]
cycle = first(b for b in d["branches"] if b["type"] == "cycle")
cycle["param"], cycle["max"]["V"], cycle["period"]     # vectors, ready to plot

save_results(res, "morris-lecar.json")
d = load_results("morris-lecar.json")                  # or the folder of a forca continue
```

## What is in it

| key | what it holds |
|---|---|
| `kind` | `steady-state`, `branches` (`continue all`, `pattern`, `cycle`, `wave`), `two-par` or `space` (PDE) |
| `model`, `variables`, `parameters` | the model's name, its variables, and the value of every parameter in the set |
| `param_name`, `param_range` | the parameter that was moved; `param2_name`, `param2_range` for a second one |
| `branches` | a list, see below |
| `points` | every bifurcation: `name`, `type`, the `branch` it is on, `param`, and its `state` or its `max` and `min` |
| `curves` | two-parameter curves: `name`, `type`, `param`, `param2` |
| `curve_points` | codimension-two points: `type` (`BT`, `CP`, …), `param`, `param2` |
| `regions` | `two-par` only: the name of the region in every cell of a grid |
| `warnings` | what may be missing (not for `steady-state` and `space`) |

Each branch has a `name`, a `type`, and lists with one entry per point along it, in order: `param`, `stable`, and

| `type` | lists | besides |
|---|---|---|
| `steady` | `values`, by variable (`max`, `min` and `mean` over space for a PDE) | |
| `cycle` | `max` and `min` by variable, `period`, `largest_multiplier` | `from`, the Hopf point |
| `pattern` | `max` and `min` by variable, `growth` | `from`, `wavenumber`, `profile` of one stable pattern |
| `wave` | `max` and `min` by variable, `speed`, `growth`, `local_growth` | `from`, `wavenumber`, `profile` of one wave |

- Cycles and waves have the variables that the model file [records](model_files.md), and PDE branches the first of those.
- For a PDE the wavenumber is not given, and the `profile` is the one at the end of the branch.
- Whole orbits and the shapes of all patterns are not saved, only their largest and smallest values and the one `profile`.
- JSON has no NaN or infinity. A number that is not known is `null`, and an infinite one (`c = Inf`, no conduction delays) is the
  text `"Inf"`, which Python's `float` accepts. `load_results` turns both back into numbers.
- `format` is the version of this layout.

The CSV files in the same folder have the same numbers as separate tables, for a spreadsheet.
