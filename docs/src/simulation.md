# Simulation

## Point model: `make sim`

Integrates the point model (Tsit5) with exactly the parameters of the
diagram. By default it lists the steady states, starts from `which_state`
(a number, `"stable"`, `"unstable"`, `"lowest"`, `"highest"`) and kicks it
along the leading eigenvector (`perturb = "eigenvector"`; also
`"relative"`, `"random"`, `"none"`) with size `amplitude`. `initial` can
also be a list of numbers (just the number for one variable) or a table
`{ RE = 0.1, ... }`.
Saves `timeseries.csv` (and `timeseries.png`) and prints whether the run
settled or oscillates, with the period.

`lyapunov = true` (`--lyapunov`) also measures the largest Lyapunov exponent
([`lyapunov_exponent`](@ref)): the rate at which two runs that start very close
together move apart. It is positive for chaos, zero for a limit cycle and
negative for a steady state. It is measured over another `t_end` time units from
the end of the run, so `t_end` should be long enough for the transient to be over.

## In space: `make sim MODE=space`

One command simulates every model in space, in 1D or 2D. The model file decides how:

- a model with a `space` section is a PDE (reaction–diffusion), simulated on a grid: see
  [Space](space.md) for its settings, boundaries and releases;
- a model with a `field` section is a neural field, whose points are connected by kernels. The
  rest of this page is about those.

Both take their settings from `[simulate_space]` and save in `results/<name>/simulate_space/`.
A setting that the model does not use, such as `n_x` for a PDE, is an error on the
command line and is left out if it stands in the parameter file, so one file can serve several models.

## Neural field on a ring

Simulates the field on a periodic domain with the same kernels, delays and
diffusion as the stability analysis (pseudo-spectral: each input is
computed mode by mode with the same realisation as [`field_matrix`](@ref),
so the simulation linearises to exactly the dispersion relation). The ring
length fits `n_wavelengths` of the target wavenumber `k` (`"critical"` = the
fastest-growing one), and the state is kicked along the exact linear mode at
that k. The output reports the measured growth rate of the target mode next
to the predicted one, and what the end state looks like (decayed, bulk
oscillation, static pattern, waves). Saves `spacetime.csv`, `summary.txt`
and `spacetime.png`.

The grid: `n_x = "auto"` (the default) chooses the number of points, and every
run prints the one it uses:

```
Grid: 532 points on a ring of length 156.6, spacing 0.294 (chosen automatically)
      88.7 points per wavelength, 3 per shortest kernel scale (0.886)
```

The automatic grid of a ring has three points across the shortest kernel
scale, but never fewer than 24 or more than 96 per wavelength of the target
wavenumber, and enough to resolve every growing wavenumber (up to
`field.k_max`). On the static Turing patterns of the neural field example 96
points per wavelength gave the final profile to about 1 %, 48 to 1–3 %. Set
`n_x` to an even number to choose it yourself (`forca sim … --n-x 256`,
`SET="simulate_space.n_x=256"`); less than half the automatic number gives a
warning. The run also warns if the final pattern is close to the grid scale.
Where neighbouring points are out of step that is so at
any spacing: compare averages between grids, not the picture. A run whose structure gets finer as `n_x`
grows is resolving a grid-scale instability, not a pattern: see the `local`
mode type in [Field instabilities](field.md).

The start: every variable begins at the uniform steady state, plus the
perturbation. `start = "A=0"` (`forca sim turing:1 --start A=0`, or
`"A=0,K=2"` for several) gives some variables another value, for example a
slow variable that should build up during the run. The predicted growth rate
is still that of the steady state.

Random starts: `perturb = "random"` multiplies every variable by 1 + `amplitude` times
a random number of its grid point; `seed` gives another draw. By default all variables of a point share one number.
`independent_noise = true` draws new ones for every variable. That matters where several modes
grow at once: the kind of noise then decides how strongly each of them starts. On the command line: `--perturb random --independent-noise`.

`noise_length = 20` smooths the random numbers over about that length, for starts that differ from one part of the domain to another.

A front between two steady states: `patch_state = 3` (or `"highest"`, …)
starts the middle of the domain in that steady state and the rest in
`which_state` (also for a set with a label). `patch_width = 0.2` is the part of the domain that does, as a
fraction of its length; in 2D it is a disc of that diameter. The run lists
the steady states with their numbers. Fronts often need a ring longer than the
default, which is fitted to the wavelength of `which_state`:

```
forca sim bank:front neural-field-turing --patch-state 3 --domain-length 140 --perturb random
```

If the front moves outwards the middle state wins; if it moves inwards the
outer one does.

### Absorbing edges

By default the domain is periodic: a wave that leaves on the right comes back
on the left. `boundary = "absorbing"` opens it, on a ring (whose ends are
then no longer joined) and in 2D:

```
forca sim bank:front neural-field-turing --boundary absorbing --patch-state 3 --domain-length 140 --perturb random
```

A strip is added outside each edge. In it the model's own equations fade out
and a pull towards the uniform steady state (`which_state`) fades in,

```math
\dot u = (1 - \chi)\, f(u, \psi) - \chi\, r\, (u - u^*), \qquad \chi = \sin^2(\pi s / 2),
```

with s going from 0 at the edge to 1 at the far end of the strip, and r the
fastest rate of the model at u*. The domain you asked for keeps its length, its
grid and its equations. The strips are simulated but not saved or drawn.

- The tissue outside rests at the steady state, so it still sends its resting
  input to the points near the edge. It is not cut off there, which would
  change the steady state near the edges.
- Points within a few kernel scales of an edge get less input from outside than
  they would in an endless pattern, so a pattern or an active state behind a front
  is different close to the edges.
- `edge_width` is the width of each strip in the units of x. `"auto"` is 5 times the
  longest kernel scale. Under 3 the run warns, because waves are then partly
  reflected. Compared with a domain four times as long, a travelling pulse
  that left differed by 5 % of its height at 3 kernel scales, 2 % at 5 and
  1 % at 8 (the largest difference anywhere, at any time). Waves that keep growing by
  themselves at every point are harder: about 20 % at 5 and 12 % at 8.
- The strips cost time, most of all in 2D: with 20 % more length on each side there are
  twice as many points.
- PDE models have their own `boundary` in the `space` section
  ([Space](space.md)); this setting is for models with a `field` section.

Plots and animation:

- `t_plot = 500.0` plots only the last 500 time units (default: all).
- `gif = true` also writes `spacetime.gif`, the activity along the ring over
  time (`gif_frames` frames at `gif_fps` frames a second).
- `show = ["RI"]` chooses the variables drawn, in the plots and in the GIF
  (`forca sim turing:1 --gif --show RI`). The first one is also the space-time
  map. Default: the first two `record` variables of the model. Any variable
  can be named; one that the model does not record is then saved as well. So can
  the model's `quantities` ([Model files](model_files.md)): the neural field
  models have `syncE`, `syncI` (the synchrony |Z| of a population, from 0 to 1)
  and `phaseE`, `phaseI` (its phase).
- `make sim MODE=replot` redraws the plots (and the GIF) of a finished run
  from its saved CSVs without simulating again. Pass the same `PARAMS` and
  `SET` as the run, plus the plot settings, e.g.
  `SET="simulate_space.n_x=256 simulate_space.t_plot=500 simulate_space.gif=true"`;
  the plot settings do not change the results folder.

`set = "turing:1"` simulates set 1 of that label from the newest
`sets_by_regime.toml` of this parameter file (`sets_file` names another),
starting from the steady state that gave it the label. Unknown
`[simulate_space]` settings are an error.

## One set at several values: `forca compare`

```
forca compare turing:1 --vary etaI --values 0,0.4,0.8 --gif
forca compare turing:1 neural-field-turing --2d --vary sigmaIE --factors 0.8,1,1.2 --show RE,RI
```

simulates one set at each of the values of one parameter and draws the runs side
by side: a column per value, a row per variable, and one colour scale along each
row. (`make sim MODE=compare SET="compare.vary=etaI compare.values=[0,0.4,0.8]"`
does the same, and a `[compare]` section in the parameter file sets defaults.)
It works in 1D and in 2D, with the options of `forca sim`.

All runs share the domain, the grid and the starting noise. Each starts from the
steady state of the set, followed to the new value; if that state disappears on
the way, the run says so and starts from another one. Runs go in parallel with
several threads. `compare.csv` lists how each one ends and the range of each
variable; `compare.png` shows the runs, and `--gif` animates them.

Instead of `--values`, `--factors 0.5,1,1.5` multiplies the set's own value.
Without either, the factors are 0.5, 0.75, 1, 1.25 and 1.5.

### Several parameters, one at a time

```
forca compare turing:1 --vary etaI,kappaEE,c --2d --gif
forca compare turing:1 --vary all --factors 0.8,1,1.2 --2d --gif --show RI
```

changes each parameter in turn while the others keep the values of the set, so
every difference in a figure comes from one parameter. Each parameter gets its
own folder, `compare/<parameter>/`, with the files above. `compare/overview.png`
has a row per parameter (the first variable at the end of each run in 2D, or
its space-time map in 1D), and `compare/overview.csv` lists every end state.
The set itself is simulated only once.

`all` takes every parameter of the model except those that are 0 or infinite in
the set, which no factor changes. Give such a parameter, or one with a limited
range, its own values in the parameter file; the set's own value is added to them:

```toml
[compare]
vary = ["kappavI", "etaI", "sA"]
factors = [0.8, 1.0, 1.2]

[compare.values_for]
kappavI = [0.3, 0.6, 0.9]
sA = [0.2, 0.6]
```

or on the command line with `'compare.values_for.sA=[0.2,0.6]'`. In 2D
`c=inf` (no conduction delays) is about ten times faster.

## Neural field in 2D: `SET="field.dimension=2"`

The same simulation on a square that is periodic in x and y, with the 2D
kernels (see [Field instabilities](field.md)):

```
make sim MODE=space PARAMS=my.toml SET="field.dimension=2 simulate_space.set=turing_hopf:3"
```

![Waves in 2D](assets/simulation/waves-2d.png)

(A Turing–Hopf set of a neural field, about 3 minutes on 2 threads.)

The settings are those of the ring, with these differences:

- `perturb` defaults to `"random"` noise, so the pattern chooses its own
  shape. `"eigenvector"` and `"cos"` give stripes that stay exactly uniform
  along y; use `"eigenvector"` to compare growth rates.
- `n_x` is the number of points per side. `"auto"` uses 16 per wavelength
  of the target wavenumber and enough for every growing one, between 48 and
  192. That is coarser than on a ring, because the time grows with the square
  of `n_x`: expect profiles to a few percent, and check a result with a
  larger `n_x`. The run
  warns if the final pattern is close to the grid scale.
- Only the last 1000 saved frames are kept (more if `t_plot` asks for a longer
  window; `save_from` sets the start directly), because a 2D run needs much
  more space than a 1D one. Mean, minimum and maximum are kept for the whole run.
- `t_plot`, `gif`, `show` and `MODE=replot` work as on the ring; the animation is
  `pattern.gif`. `pattern.png` draws the first variable of `show`.
- `directions`: accuracy of the conduction delays, see below.

Kernels can be exponential, Gaussian, wizard hat or [your own](@ref "Your own kernel"). A
finite conduction speed `c` works with all but the built-in Gaussian kernel,
which needs `c = inf`, as in 1D. Discrete delays `x(t - tau)` are
in the dispersion relation but not in the 2D simulation.

With a finite `c` every pair of points has its own delay. In Fourier space the
sum over pairs becomes an integral over the past of each coefficient, whose
kernel contains the Bessel function J₀. `delays` chooses how it is computed:

- `"history"` (what `"auto"` uses) is a solver for delay equations with
  adaptive steps: it stores the source at the end of every step, interpolates
  between those times with polynomials through six values, and sums the integral
  with the exact kernel. The error is set by `reltol`.
- `"waves"` writes J₀ as a sum of four decaying waves, fitted once for all
  wavelengths. Each wave is a small linear system that carries the memory of the
  past, so nothing is stored and a run is 2 to 4 times faster. Static patterns
  feel exactly the kernel they should; for moving ones the transfer function
  is off by less than 0.0002 for wavelengths above 1.6 σ (σk < 4), and by up to
  0.009 for much shorter ones that travel at the conduction speed. `"auto"` uses it for starts with
  `perturb = "eigenvector"`, for `make static`, which runs many sets, and if
  `directions` is a number. A model with diffusion always uses it. It is not for kernels given as a
  formula, which always use `"history"`.

`directions` belongs to `"waves"`. `"auto"` uses the fitted waves, after checking the
growth rates of the modes on the grid against the exact dispersion relation. A
number, such as `directions = 16`, uses plane waves in that many directions
instead. These are exact in the limit of many directions, but a few of them are
wrong by several percent for narrow patterns and sharp edges.

`test/simulation/sheet_solver.jl` compares both with a separate, simple calculation that keeps
the history with a small fixed step.

A 2D run uses every thread Julia has (`forca` takes all cores; `--threads 8` for
fewer). The time grows a little faster than the number of points, and shrinks
with a larger `reltol` (default 1e-6). A finite `c` costs more than `c = inf`:
about four times as much with the fitted waves, and 10 times or more with the history. Models with diffusion use a slower
method.

Saves `pattern.png` (snapshots, a cut through y = 0 over time, the whole run),
`trace.csv`, `final_<variable>.csv`, all frames as `frames_<variable>.f32`
(Float32; x fastest, then y, then time) with `frame_times.csv`, and
`summary.txt`. The end state is read from the last fifth of the run and gets
the same labels as in [`classify_dynamics`](@ref), or `developing` if the
pattern has not settled yet. A mode with growth rate λ needs a `t_end` of
about 15/λ to grow out of the noise and saturate, and the run warns if
`t_end` is under half of that; `stripes` in the summary is close to 1 for
stripes or plane waves and close to 0 for spots, squares and hexagons.

`bursting` means that most points fire groups of pulses with quiet phases in
between. The summary then gives `burst_period`, `burst_pulses`, and how far
the whole domain moves in step (1: everywhere at once): `burst_sync` for the bursts,
`sync` for the single pulses, which can pass over the domain as rings or fronts
even when the bursts come everywhere at once. Such a state looks blank in any single frame that falls into a quiet
phase, so it is read from all kept frames of the last fifth of the run; keep
at least three periods (`save_from` or `t_plot`).
