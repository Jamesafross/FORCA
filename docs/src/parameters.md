# The parameter file

One TOML file drives every command. `params/default.toml` is a complete,
commented example for a small model, the Brusselator; the sections are:

| section | used by | main keys |
|---|---|---|
| `model = "..."` | everything | an example model name or a path (relative to the file) |
| `[parameters]` | everything | values that replace the model's defaults |
| `[steady_states]` | everything | `n_starts` (200), `max_iter`, `tol`, `seed` |
| `[continuation]` | `continue`, `field`, `explore`, `pipeline` | `param1`, `range1`, `param2`, `range2`, `n_seeds`, `ds`, `dsmax`, `dsmin`, `newton_rate`, `newton_rate_po`, `max_steps`, `max_steps_codim2`, `periodic_orbits`, `po_mesh`, `max_steps_po`, `dsmax_po`, `period_doublings`, `switch_at_codim2`, `verbosity`; `set`, `vary`, `range`, `which_state`; for patterns and cycles `from`, `k`, `n_wavelengths`, `n_harmonics`, `max_steps_pattern`; for `two-par` `both`, `patterns`, `curve_step`, `max_points` |
| `[diagram]` | `continue`, `diagram` | `y`, `orbits`, `panels`, `xlims`, `ylims`, `xlims2`, `ylims2`, `labels`, `format` |
| `[simulate]` | `sim` | `t_end`, `t_plot`, `save_every`, `initial`, `which_state`, `perturb`, `amplitude`, `lyapunov` |
| `[field]` | `field`, field levels | `kernel`, `kernel_<input>`, `dimension` (1 or 2), `k_max`, `n_k`, `domain_length` |
| `[field_scan]` | `field` | `n1` (grid along param1), `n2` (values of param2 for the onset map) |
| `[onset]`, `[onset.ranges]` | `onset` | `set` (`label:n` or `bank:name`), `vary`, `range`, `n_steps`, `which_state`, `show`; `name = [lo, hi]` |
| `[simulate_field]` | `sim MODE=field`, `pipeline` | `t_end`, `save_every`, `n_x`, `domain_length`, `n_wavelengths`, `k`, `which_state`, `perturb`, `amplitude`, `seed`, `noise_length`, `independent_noise`, `start`, `patch_state`, `patch_width`, `boundary`, `edge_width`, `set`, `sets_file`, `save_from`, `t_plot`, `gif`, `gif_frames`, `gif_fps`, `show`; on a sheet also `directions`, `reltol`, `delays` |
| `[sensitivity]` | `explore MODE=sensitivity` | `level`, `parameters`, `rel_step`, `n_grid` |
| `[sample]`, `[sample.ranges]` | `explore MODE=sample`, `pipeline` | `n`, `method`, `seed`, `level`; `name = [lo, hi]` |
| `[compare]` | `sim MODE=compare` | `vary`, `values`, `factors`, `values_for`, `show`; the rest comes from `[simulate_field]` |
| `[sweep]` | `explore MODE=sweep` | `param3`, `values` or `range` + `n`, `periodic_orbits` |
| `[pipeline]` | `pipeline` | `source`, `level`, `labels`, `per_label`, `window`, `n_events`, `types`, `offset`, `max_sims`, `events_file`, `simulate_set`, `continuation` |

## Overrides

`SET="..."` (or extra `name=value` arguments to `scripts/run.jl`) changes
values for one run without editing the file:

- `b=2.5`: a model parameter (anything in the model's `parameters`)
- `continuation.range1=[-20.0,0.0]`: any setting, as `section.key=value` in TOML syntax
- `sample.ranges.b=[1.0,2.0]`: the range of one parameter in `[sample.ranges]`; the others stay
- `model=gap-all`: another model with the same parameter file
- `field.kernel=gaussian` (or the name of a kernel of your own, from the model file), `c=inf`

Unknown parameter names are refused with the list of valid ones. The
overrides are part of the results folder name, and `params_used.toml` in
that folder includes them.
