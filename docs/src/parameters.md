# Settings

What a command should do with a model is written in YAML, in a section for each command. The
settings of a model go in the model file, below the equations:

```yaml
name: fold                # the model
parameters:
  mu: 1.0
variables:
  x: [-3.0, 3.0]
equations:
  x: mu - x^2

continuation:             # what `forca continue` does with it
  param1: mu
  range1: [-1.0, 1.0]
```

`params/default.settings.yaml` explains every setting, for a small model, the Brusselator. Each
section, and each line in one, can be left out. The sections are:

| section | used by | main keys |
|---|---|---|
| `steady_states` | everything | `n_starts` (200), `max_iter`, `tol`, `seed` |
| `continuation` | `continue`, `instabilities`, `explore`, `pipeline` | `param1`, `range1`, `param2`, `range2`, `n_seeds`, `ds`, `dsmax`, `dsmin`, `newton_rate`, `newton_rate_po`, `max_steps`, `max_steps_codim2`, `periodic_orbits`, `po_mesh`, `po_mesh_max`, `max_steps_po`, `dsmax_po`, `period_doublings`, `switch_at_codim2`, `verbosity`; `set`, `vary`, `range`, `which_state`; for cycles `search_cycles`, `search_starts`; for patterns and cycles `from`, `k`, `n_wavelengths`, `n_harmonics`, `max_steps_pattern`; for `two-par` `both`, `patterns`, `curve_step`, `max_points` |
| `diagram` | `continue`, `diagram` | `y`, `orbits`, `panels`, `xlims`, `ylims`, `xlims2`, `ylims2`, `colors` (`xpp`, `forca`, `colour-blind`), `labels`, `format` |
| `simulate` | `sim`; for a PDE also `sim MODE=space`, where `simulate_space` leaves something out | `t_end`, `t_plot`, `save_every`, `initial`, `which_state`, `perturb`, `amplitude`, `lyapunov` |
| `field` | `instabilities`, `level: space` | `kernel`, `kernel_<input>`, `dimension` (1 or 2), `k_max`, `n_k`, `domain_length` |
| `instabilities` | `instabilities` | `n1` (grid along param1), `n2` (values of param2 for the onset map) |
| `onset`, `onset.ranges` | `onset` | `set` (`label:n` or `bank:name`), `vary`, `range`, `n_steps`, `which_state`, `show`; `name: [lo, hi]` |
| `simulate_space` | `sim MODE=space`, `pipeline` | neural fields: `t_end`, `save_every`, `n_x`, `domain_length`, `n_wavelengths`, `k`, `which_state`, `perturb`, `amplitude`, `seed`, `noise_length`, `independent_noise`, `start`, `patch_state`, `patch_width`, `boundary`, `edge_width`, `set`, `sets_file`, `save_from`, `t_plot`, `gif`, `gif_frames`, `gif_fps`, `show`; in 2D also `directions`, `reltol`, `delays`. PDEs: `t_end`, `save_every`, `which_state`, `initial`, `perturb`, `amplitude`, `seed`, `mode`, `t_start`, `releases`, `gif`, `gif_frames`, `gif_fps`, `show`, `colors` |
| `sensitivity` | `explore MODE=sensitivity` | `level`, `parameters`, `rel_step`, `n_grid` |
| `sample`, `sample.ranges` | `explore MODE=sample`, `pipeline` | `n`, `method`, `seed`, `level`; `name: [lo, hi]` |
| `compare` | `sim MODE=compare` | `vary`, `values`, `factors`, `values_for`, `show`; the rest comes from `simulate_space` |
| `sweep` | `explore MODE=sweep` | `param3`, `values` or `range` + `n`, `periodic_orbits` |
| `pipeline` | `pipeline` | `source`, `level`, `labels`, `per_label`, `window`, `n_events`, `types`, `offset`, `max_sims`, `events_file`, `simulate_set`, `continuation` |

In a model file, `field` and `space` also describe the model (`inputs` and `kernels`; `length`,
`points` and `boundary`): the settings go in the same section, next to them. A section that
Forca does not know is an error, and so is a name given twice in one section.

## A second study of a model

Other parameter values, or other ranges, for the same model go in a settings file,
`NAME.settings.yaml`. It names the model and holds what differs:

```yaml
model: fold               # a model of that name, or a path relative to this file

parameters:               # values that replace the model's defaults
  mu: 0.2

continuation:
  range1: [-0.5, 0.5]
```

`forca continue NAME` uses it. What it leaves out is taken from the settings in the model file, and
what is not there either from Forca's defaults. Some details:

- A list, or the `ranges` of `sample`, is replaced as a whole.
- A line with `null` (`param2: null`) takes out what the model file says.
- With another `param1`, the `range1` of the model file is not used; the same holds for `param2`,
  `vary` and `param3`.
- `use_model_settings: false` leaves the settings in the model file out of account. Forca writes this
  line in `params_used.yaml`, which holds all the settings of a run, so that it repeats exactly
  that run.

## Files of Forca 0.1

Forca 0.1 kept the settings in a TOML file of their own, with the name of the model in it. Those files
keep working, as do its sets in `bank.toml` and `bank.local.toml`
([Projects made for Forca 0.1](@ref)). They hold all their settings: nothing is taken from the model file.

## Names of Forca 0.1

Some names said "field" or "mass" though they serve every model. The old ones keep working in
settings files, on the command line and in Julia. New results go to the new folders and files;
`forca replot` still finds old ones.

| old | now |
|---|---|
| `forca sim field` and `forca sim space` | `forca sim space`: the model file decides between a neural field and a PDE |
| `forca sim mass` | `forca sim point` |
| `forca field` | `forca instabilities` |
| the sections `simulate_field` and `field_scan` | `simulate_space` and `instabilities` |
| `level = "mass"`, `level = "field"` | `level: point`, `level: space` |
| `simulate_field(…)`, `run_field(…)` | `simulate_space(…)`, `run_instabilities(…)` |
| `examples/models/fold.yaml`, `examples/params/fold.toml` | `examples/fold/fold.yaml`, which has both |
| `projects/example-epidemic/`, with `models/` and `params/` | `examples/epidemic/` |
| the settings file `epidemic-sheet` | `epidemic-2d` |
| pictures of a 2D neural field: `sheet.png`, `sheet.gif` | `pattern.png`, `pattern.gif`, as for a PDE |
| `results/…/simulate_field/`, `results/…/field/` | `results/…/simulate_space/`, `results/…/instabilities/` |

In Julia, a loaded settings file has the new names: `cfg["simulate_space"]`.

## Overrides

`SET="..."` (or extra `name=value` arguments to `scripts/run.jl`) changes
values for one run without editing the file:

- `b=2.5`: a model parameter (anything in the model's `parameters`)
- `continuation.range1=[-20.0,0.0]`: any setting, as `section.key=value`
- `sample.ranges.b=[1.0,2.0]`: the range of one parameter in `sample.ranges`; the others stay
- `model=gap-all`: another model with the same settings file
- `field.kernel=gaussian` (or the name of a kernel of your own, from the model file), `c=inf`

Unknown parameter names are refused with the list of valid ones. The
overrides are part of the results folder name, and `params_used.yaml` in
that folder includes them.
