# The settings file

One TOML file drives every command. `params/default.toml` is a complete,
commented example for a small model, the Brusselator; the sections are:

| section | used by | main keys |
|---|---|---|
| `model = "..."` | everything | an example model name or a path (relative to the file) |
| `[parameters]` | everything | values that replace the model's defaults |
| `[steady_states]` | everything | `n_starts` (200), `max_iter`, `tol`, `seed` |
| `[continuation]` | `continue`, `instabilities`, `explore`, `pipeline` | `param1`, `range1`, `param2`, `range2`, `n_seeds`, `ds`, `dsmax`, `dsmin`, `newton_rate`, `newton_rate_po`, `max_steps`, `max_steps_codim2`, `periodic_orbits`, `po_mesh`, `po_mesh_max`, `max_steps_po`, `dsmax_po`, `period_doublings`, `switch_at_codim2`, `verbosity`; `set`, `vary`, `range`, `which_state`; for cycles `search_cycles`, `search_starts`; for patterns and cycles `from`, `k`, `n_wavelengths`, `n_harmonics`, `max_steps_pattern`; for `two-par` `both`, `patterns`, `curve_step`, `max_points` |
| `[diagram]` | `continue`, `diagram` | `y`, `orbits`, `panels`, `xlims`, `ylims`, `xlims2`, `ylims2`, `labels`, `format` |
| `[simulate]` | `sim`; for a PDE also `sim MODE=space`, where `[simulate_space]` leaves something out | `t_end`, `t_plot`, `save_every`, `initial`, `which_state`, `perturb`, `amplitude`, `lyapunov` |
| `[field]` | `instabilities`, `level = "space"` | `kernel`, `kernel_<input>`, `dimension` (1 or 2), `k_max`, `n_k`, `domain_length` |
| `[instabilities]` | `instabilities` | `n1` (grid along param1), `n2` (values of param2 for the onset map) |
| `[onset]`, `[onset.ranges]` | `onset` | `set` (`label:n` or `bank:name`), `vary`, `range`, `n_steps`, `which_state`, `show`; `name = [lo, hi]` |
| `[simulate_space]` | `sim MODE=space`, `pipeline` | neural fields: `t_end`, `save_every`, `n_x`, `domain_length`, `n_wavelengths`, `k`, `which_state`, `perturb`, `amplitude`, `seed`, `noise_length`, `independent_noise`, `start`, `patch_state`, `patch_width`, `boundary`, `edge_width`, `set`, `sets_file`, `save_from`, `t_plot`, `gif`, `gif_frames`, `gif_fps`, `show`; in 2D also `directions`, `reltol`, `delays`. PDEs: `t_end`, `save_every`, `which_state`, `initial`, `perturb`, `amplitude`, `seed`, `mode`, `t_start`, `releases`, `gif`, `gif_frames`, `gif_fps`, `show`, `colors` |
| `[sensitivity]` | `explore MODE=sensitivity` | `level`, `parameters`, `rel_step`, `n_grid` |
| `[sample]`, `[sample.ranges]` | `explore MODE=sample`, `pipeline` | `n`, `method`, `seed`, `level`; `name = [lo, hi]` |
| `[compare]` | `sim MODE=compare` | `vary`, `values`, `factors`, `values_for`, `show`; the rest comes from `[simulate_space]` |
| `[sweep]` | `explore MODE=sweep` | `param3`, `values` or `range` + `n`, `periodic_orbits` |
| `[pipeline]` | `pipeline` | `source`, `level`, `labels`, `per_label`, `window`, `n_events`, `types`, `offset`, `max_sims`, `events_file`, `simulate_set`, `continuation` |

## Names of Forca 0.1

Some names said "field" or "mass" though they serve every model. The old ones keep working in
settings files, on the command line and in Julia. New results go to the new folders and files;
`forca replot` still finds old ones.

| old | now |
|---|---|
| `forca sim field` and `forca sim space` | `forca sim space`: the model file decides between a neural field and a PDE |
| `forca sim mass` | `forca sim point` |
| `forca field` | `forca instabilities` |
| `[simulate_field]` | `[simulate_space]` |
| `[field_scan]` | `[instabilities]` |
| `level = "mass"`, `level = "field"` | `level = "point"`, `level = "space"` |
| `simulate_field(…)`, `run_field(…)` | `simulate_space(…)`, `run_instabilities(…)` |
| `examples/models/fold.yaml`, `examples/params/fold.toml` | `examples/fold/fold.model.yaml`, `examples/fold/fold.settings.toml` |
| `projects/example-epidemic/`, with `models/` and `params/` | `examples/epidemic/` |
| the settings file `epidemic-sheet` | `epidemic-2d` |
| pictures of a 2D neural field: `sheet.png`, `sheet.gif` | `pattern.png`, `pattern.gif`, as for a PDE |
| `results/…/simulate_field/`, `results/…/field/` | `results/…/simulate_space/`, `results/…/instabilities/` |

In Julia, a loaded settings file has the new names: `cfg["simulate_space"]`.

## Overrides

`SET="..."` (or extra `name=value` arguments to `scripts/run.jl`) changes
values for one run without editing the file:

- `b=2.5`: a model parameter (anything in the model's `parameters`)
- `continuation.range1=[-20.0,0.0]`: any setting, as `section.key=value` in TOML syntax
- `sample.ranges.b=[1.0,2.0]`: the range of one parameter in `[sample.ranges]`; the others stay
- `model=gap-all`: another model with the same settings file
- `field.kernel=gaussian` (or the name of a kernel of your own, from the model file), `c=inf`

Unknown parameter names are refused with the list of valid ones. The
overrides are part of the results folder name, and `params_used.toml` in
that folder includes them.
