# Continuation

`forca continue` has several modes. `steady-state`, the default, is described here;
`pattern`, `cycle`, `wave` and `all` name the bifurcations along one parameter of a neural field, or of any model, and follow what starts there:
see [Following what was found](@ref following_branches).

For a neural field, `steady-state` works on the point model, which has no space and no conduction delays. Its Hopf points can therefore
differ from those of `all`, which has both.

`make continue` (or [`explore`](@ref) / [`run_continuation`](@ref)) builds
the bifurcation diagram automatically:

1. **Seed.** All steady states are found at `n_seeds` values of `param1`
   across `range1`, and each one that is not already on a branch is
   continued in both directions (pseudo-arclength continuation, exact
   Jacobian). Isolated branches are found as long as one seed value meets them.
2. **Codim 1.** Folds, Hopf points and branch points are detected along
   every branch.
3. **Codim 2.** Every fold and Hopf point is continued in `param2` (skipping
   curves already found); Bogdanov–Takens, cusp, Bautin (generalised Hopf),
   zero-Hopf and Hopf–Hopf points are detected. Leave `param2` out for a
   1-parameter diagram only.
4. **Periodic orbits** are continued from every Hopf point by orthogonal
   collocation (`po_mesh: [intervals, degree]`), detecting folds of cycles,
   period doublings and Neimark–Sacker points. From each period doubling
   the cycles of twice the period are followed too, see
   [Period doubling](@ref period_doubling).
5. **Switching**: from BT, ZH and HH points Forca follows the curves that
   start there.

The parameters can come from a set (`forca continue turing:1`), and `--vary` and `--range` can replace `param1` and `range1`.
The summary names the special points F1, H1, B1, … in order of the parameter.

Output in `results/<name>/continuation/`: `summary.txt` (the table printed
on screen), `results.json` (every branch and bifurcation in one file, see
[Using a diagram elsewhere](@ref using_results)), the same as CSV files (`equilibria.csv`,
`special_points.csv`, `periodic_orbits.csv`, `orbit_points.csv`,
`codim2_curves.csv`, `codim2_points.csv`), `params_used.yaml` and, with
Plots, the XPP-style `diagram.png`.

## [Period doubling](@id period_doubling)

At a period doubling (PD1, PD2, …) a cycle loses or gains stability, and cycles that close only after two
turns branch off. Every mode of `forca continue` that follows limit cycles follows these as well, and then the ones that branch
off them, up to `period_doublings: 3` in a row (periods 2, 4 and 8). `--period-doublings 0` only marks the points.

- Each branch is named after the point where it starts: `cycle_PD1` in `results.json`, and `cycle_PD1.csv` from
  `continue all` and `cycle`.
- Where cycles of twice the period shrink back onto the first ones, the branch ends, and the summary says so at the other PD point.
- Each doubling takes twice as many mesh intervals as the one before (from `po_mesh`), so it takes more than twice as long, and four times the memory.
  Branches with more than 8000 unknowns (variables × intervals × degree) are not followed, and the summary says so.
- The doublings follow each other ever faster. If one is missed, take smaller steps with `--dsmax-po`: two that fall
  within one step cannot be told apart.
- Not followed: tori (from NS points), and period doublings in delay and PDE models. Curves of PD points in two parameters are not computed.

[The Rössler system](@ref tutorial_roessler) follows such a cascade into chaos.

## [Isolas: cycles that start at no Hopf point](@id isolas)

A branch of limit cycles can be closed, joined to no steady state: an *isola*. Nothing on the other branches leads to it, so
Forca needs a first cycle, and gets it by simulation. `continue cycle` and `continue all` can do this in two ways:

```
forca continue cycle neural-mass --from set            # from cycles simulated at the set
forca continue all neural-mass --search-cycles 4       # everything from the Hopf points, then search at 4 values
```

- `--from set` simulates at the parameter values of the set, and follows every cycle that a run settles on. `--from H1,set` follows
  the cycles from H1 too.
- `--search-cycles N` does the same at N values spread over the range, and keeps only the cycles that are not on a branch
  already followed.

At each value there are `--search-starts` runs (6), from states spread over the `variables` ranges of the model file. With `--from set`
an `initial` state in `simulate` is one of them. A run gets `t_end` of `simulate` to settle, and up to as much again until it repeats itself. Newton's
method then finds the exact cycle, and its branch is followed both ways until it closes or ends. The branches are named C1, C2, …
(`cycle_C1` in `results.json`, with `closed` and `found_at`), and the summary says which are isolas.

![A bifurcation diagram with an isola](assets/isola.png)

The figure is the second command: two next-generation neural masses, as in Figure 5 of [Coombes & Byrne](https://arxiv.org/abs/1607.06251). The
isola C1 lies between folds of cycles at `etaI` = 14.865 and 50.421, which AUTO-07p also gives.

**None found does not mean there is none.** A simulation ends only on stable cycles, so an isola of unstable cycles is never found. A
small one can lie between the values tried, or few starts may lead to it. More values, more starts and wider `variables` ranges
raise the chance. Models with delays and PDEs are not searched.

Runs that settle on neither a cycle nor a steady state (a torus, chaos, or a very slow approach) are counted in the summary and not followed.

## Folds of cycles where the cycles grow abruptly

At a fold of cycles Forca solves for the cycle itself ([`fold_of_cycles`](@ref)), so both the parameter and the size of the
cycle are as exact as the mesh (`po_mesh`).

In models with a slow variable the cycles can grow from small to large while the parameter hardly changes, a *canard
explosion*. The FitzHugh–Nagumo example does it at `epsilon = 0.08`. The branch is then almost vertical: the parameter at the
fold is well defined, but the size of the cycle there is not, and another mesh or another program can give a different one.
Forca warns where this happens, and gives the cycle whose Floquet multiplier is 1.

The summary names the explosion itself and how far the cycles grow in it:

```
canard explosion at I = 0.324179: max v from -0.128 to 1.59 while I changes by 8e-07, period from 45.9 to 59.2
```

Forca calls it that if the cycles change size by more than a quarter of the largest while the parameter changes by less than a
millionth of what the branch spans, the period stays finite (at a SNIC or a homoclinic orbit it does not), and small
perturbations grow more than a thousandfold on part of the cycle, which means that the cycle follows states that repel it.
Abrupt growth without the last two is listed as such, without the name. In `results.json` it is under `abrupt_growth` of the
branch of cycles.

Such cycles need a fine mesh: where small perturbations grow a millionfold or more, a small error is enough for the solver to
turn back before the explosion, or to find branch points that are not there. Forca therefore checks the error of the mesh on
those cycles. If it is too large, the whole branch is solved again on twice as many intervals, up to `po_mesh_max: 160`, and the
summary says so. If that is still not enough there is a warning. `--po-mesh-max 0` keeps the mesh you gave.

## XPP-style diagrams: `make diagram`

The diagram is drawn the way XPP/AUTO draws it:

- steady states: **stable thick solid, in red**, unstable thin dashed, in black;
- limit cycles: their **max and min** over the orbit (`diagram.orbits =
  "maxmin"`), or the amplitude max − min (`"amplitude"`), with **filled
  green circles where stable and open blue circles where unstable** (from the
  Floquet multipliers);
- special points labelled HB (Hopf), LP (fold), BP (branch point) and, on
  cycles, LPC (fold of cycles), PD (period doubling), NS (Neimark–Sacker);
- a second panel with the two-parameter curves: LP and HB curves, curves
  from codim-2 points, and the BT, CP, GH, ZH and HH points.

The colours are those of XPP. `colors` in `diagram`, or `--colors` for one run, changes them, in `continue all`, `pattern`,
`cycle` and `wave` too:

| `colors` | steady states | limit cycles |
|---|---|---|
| `xpp` (default) | stable red, unstable black | stable green, unstable blue |
| `forca` | black | red, and orange after a period doubling |
| `colour-blind` | stable black, unstable grey | stable blue, unstable orange-red |

Lines also differ in style, so a diagram can be read without the colours.

`make diagram` redraws it in seconds from the saved CSV files, with the same
`PARAMS` and `SET` as the `make continue` it belongs to plus any
`diagram` options, which never change the results folder:

```
make continue
make diagram SET="diagram.y=y"                        # another variable
make diagram SET="diagram.orbits=amplitude"           # cycle amplitude
make diagram SET="diagram.xlims=[1.0,3.0] diagram.panels=1 diagram.format=pdf"
```

| `diagram` key | meaning |
|---|---|
| `y` | variable on the vertical axis (any of the model's `record` variables) |
| `orbits` | `"maxmin"`, `"amplitude"` or `"none"` |
| `panels` | `"1"`, `"2"` or `"both"` |
| `xlims`, `ylims` | limits of the one-parameter panel |
| `xlims2`, `ylims2` | limits of the two-parameter panel (default: `range1`, `range2`) |
| `labels` | label special points (default true) |
| `format` | `"png"`, `"pdf"` or `"svg"` |

To plot a variable on the vertical axis it must be in the model's `record:`
list, which says what is stored along branches.

Codim-2 curves are bounded by `range2` in `param2` and by
`max_steps_codim2` in `param1`. Periodic orbits dominate the run time: set
`continuation.periodic_orbits=false` for a quick look. A failed branch is
reported and skipped; the rest of the exploration goes on.

Steady states come from [`find_steady_states`](@ref): damped Newton with
the exact Jacobian from `n_starts` points spread (Latin hypercube) over
each variable's `range`, keeping every distinct admissible solution.
