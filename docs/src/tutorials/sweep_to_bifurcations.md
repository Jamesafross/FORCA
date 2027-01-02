# [9. From a sweep to bifurcations](@id tutorial_sweep)

The other tutorials start from parameter values that are known to do something
interesting. With a new model you usually have only a rough idea of the values,
and a model with twenty parameters is too large to search by hand. This tutorial
shows a way to work with such a model:

1. set bounds on the parameters;
2. sweep: label a thousand sets by what the uniform state does;
3. simulate some of them, to see what really happens;
4. tighten the bounds around what you want;
5. take one interesting set, find the bifurcations around it, and follow what
   starts at each;
6. draw where all of it happens in two parameters.

It uses the `forca` command (`make install`, see [The forca command](../command.md)).
The times are for four processor cores.

## The model

`gap-ii` is a neural field in 1D with two populations at every point,
excitatory (E) and inhibitory (I), with gap junctions between the I cells
(Byrne, Ross, Nicks & Coombes 2022). For each population A, ``R_A`` is the firing
rate and ``V_A`` the mean voltage:

```math
\begin{aligned}
\tau_A \dot R_A &= -\kappa_{v,A} R_A + 2 R_A V_A + \frac{\Delta_A}{\pi \tau_A} \\
\tau_A \dot V_A &= \eta_A + V_A^2 - (\pi \tau_A R_A)^2 + \sum_B \kappa_{AB} U_{AB} \\
\left(1 + \frac{1}{\alpha_{AB}} \frac{\partial}{\partial t}\right)^2 U_{AB} &=
  \int w_{AB}(|x - y|)\, R_B\!\left(y,\, t - \frac{|x - y|}{c}\right) dy
\end{aligned}
```

``U_{AB}`` is the drive onto A from B, which arrives with a conduction delay.
The gap junctions are ``\kappa_{v,I}``, `kappavI` in the files; E cells have none,
``\kappa_{v,E} = 0``. The model file is
`examples/neural-field/gap-ii.yaml`, described in
[Example: neural field models](@ref).

## Step 1: bounds

Three things have to be decided: which parameters may vary and how far, what the
others are, and where the variables may start. The first two are in the settings
file, `examples/neural-field/neural-field-sweep.settings.yaml`:

```yaml
model: gap-ii

parameters:              # fixed values, and starting values of the five below
  tauE: 1.0
  tauI: 1.0
  DeltaE: 1.0
  DeltaI: 1.0
  kappaEE: 25.0
  kappaEI: -20.0
  kappaII: -10.0
  alphaEE: 0.5
  alphaEI: 0.6
  alphaIE: 0.5
  alphaII: 0.5
  sigmaEE: 1.5
  sigmaEI: 1.0
  sigmaII: 1.0
  c: 8.0                 # conduction speed: finite, so there are delays
  etaE: 2.0
  etaI: -5.0
  kappaIE: 20.0
  kappavI: 0.4
  sigmaIE: 5.0

sample:                  # forca explore
  n: 1000
  level: space           # test every wavenumber, not only uniform changes
  ranges:                # the bounds
    etaE: [-10.0, 10.0]  # background drive of E
    etaI: [-15.0, 5.0]   # background drive of I
    kappaIE: [10.0, 30.0]  # strength of the synapses from E onto I
    kappavI: [0.0, 1.0]  # strength of the I-I gap junctions
    sigmaIE: [1.5, 8.0]  # reach of the synapses from E onto I
```

- **Free parameters.** Five are free here. Choose the ones you are least sure of, or
  want to know about. Every parameter you add spreads the same thousand points more
  thinly.
- **Bounds.** Start wide. A sweep is cheap, and the first one only has to show where
  to look.
- **Sign and size.** Bounds are also where you put what you know: `kappaIE` stays
  positive because E cells excite.

The bounds on the *variables* are in the model file:

```yaml
variables:
  RE:
    range: [1.0e-4, 10.0]
    positive: true
  VE: [-10.0, 10.0]
```

Forca looks for steady states from 200 points spread over these ranges, and a sweep
does that for every set. If the ranges are too narrow, it can miss a steady state. The
starting condition of a *simulation* is separate and comes in step 3.

## Step 2: sweep

```
$ forca use neural-field-sweep
$ forca explore
Sampling 1000 parameter sets over etaE, etaI, kappaIE, kappavI, sigmaIE at field level …
  …
Regimes found:
  stable                     663  (66.3%)
  local                      138  (13.8%)
  bistable                    67  (6.7%)
  hopf+turing                 47  (4.7%)
  stable+unstable             37  (3.7%)
  turing                      26  (2.6%)
  hopf                        19  (1.9%)
  turing_hopf                  2  (0.2%)
  hopf+turing+turing_hopf      1  (0.1%)
```

This takes about a minute. Nothing is simulated: for each set Forca finds the uniform
steady states, and the growth rate of a small disturbance of every wavelength.

| label | the uniform state |
|---|---|
| `stable` | one state, and it is stable |
| `bistable` | two or more stable states |
| `stable+unstable` | several states, one of them stable |
| `hopf` | unstable: the whole domain starts to oscillate together |
| `turing` | unstable: a static pattern grows |
| `hopf+turing` | both grow |
| `turing_hopf` | unstable: waves grow |
| `local` | unstable at every wavelength alike: each point oscillates on its own |

`regimes.png` in the results folder has every pair of parameters, coloured by label:

![The sweep](../assets/tutorials/sweep_regimes.png)

The clouds overlap, because each panel shows two of five parameters. Look for
edges, which mean that a parameter matters. With the numbers from `samples.csv` two of
them are sharp:

- **`sigmaIE` separates oscillations from patterns.** All 26 `turing` sets have
  `sigmaIE` above 5.2, and all 19 `hopf` sets have it below 5. A pattern needs E cells
  that excite I cells far away.
- **Strong gap junctions make points oscillate on their own.** All 138 `local` sets
  have `kappavI` above 0.56.

## Keep the interesting sets

`sets_by_regime.yaml` has every set, and `turing:1` means the first one with that
label. The numbers change with the next sweep, so save what you want to keep in the
[set bank](@ref "The set bank"):

```
$ forca bank add oscillation hopf:2 --note "the whole ring goes up and down together"
Saved "oscillation" (hopf) in …/neural-field/bank.local.yaml
```

`turing:1` is the set that the rest of this tutorial follows. It comes with Forca, under
the name `bank:hysteresis`, so you can also start here without the sweep.

## Step 3: what does the field really do?

A label says how a *small* disturbance starts to grow, not where it ends. For that,
simulate. The starting condition is set in the same settings file:

```yaml
simulate_space:          # forca sim: starting condition and length
  perturb: random        # the uniform state plus small random differences
  amplitude: 0.01
  n_wavelengths: 4
  t_end: 600.0
```

```
$ forca sim bank:oscillation
  …
$ forca sim bank:hysteresis
  …
Predicted at this k: λ = 0.06341 +0i
Perturbation: random, amplitude 0.01
Measured growth of the target mode: 0.06162 (predicted 0.06341)
End state: static pattern, dominant k = 0.2412
```

![The oscillation](../assets/tutorials/sweep_oscillation.png)

![The stripes](../assets/tutorials/sweep_stripes.png)

In both, nothing seems to happen for the first 100 time units, while the disturbance is
still too small to see. Then the first set oscillates, and after a while in step
everywhere. The second makes four stripes, where E cells are active, with
quiet tissue between them.

To do this for many sets at once, `forca explore simulate` draws the sets,
keeps the labels you name, simulates some of them and names what it sees:

```yaml
sim_sample:              # forca explore simulate
  n_screen: 1000
  keep: [hopf, turing]
  n: 12
  t_end: 600.0
```

```
$ forca explore simulate
  …
What the field does at the end of the run:
  turing               8  (66.7%)
  hopf                 3  (25.0%)
  irregular            1  (8.3%)

Simulated outcome (rows) against linear prediction of the starting state (columns):
                           hopf    hopf+turing         turing
turing                        0              5              3
hopf                          2              1              0
irregular                     0              1              0
```

Twelve sets take about a minute after the sweep. Where only one thing grows, the label was
right every time. In the seven `hopf+turing` sets both grow, and the label cannot tell which
wins: here mostly the stripes. These outcomes have labels of their own, and they are worth a
look too: the `irregular` one is a row of stripes that are still moving apart. Its
picture, like two of each outcome, is in `sim_sample/examples/`.

## Step 4: tighten the bounds

Only 74 of the 1000 sets, 7 %, can make a static pattern. If patterns are what
you are after, move the bounds to where they were found. You can do that in the file, or for
one run in the command:

```
$ forca explore --n 300 --sample.ranges.etaE=-3,7 --sample.ranges.etaI=-8,5 \
      --sample.ranges.kappaIE=20,30 --sample.ranges.kappavI=0,0.55 --sample.ranges.sigmaIE=5,8
  …
Regimes found:
  stable                     175  (58.3%)
  hopf+turing                 88  (29.3%)
  turing                      36  (12.0%)
  hopf                         1  (0.3%)
```

Now it is 41 %, and the `local` sets are gone. Repeat this until most sets do what you want,
or keep the first, wide sweep if you want a bit of everything. From here on, `turing:1` is the first set of *this*
sweep, the newest one. The names in the bank stay the same.

## Step 5: how far is the nearest bifurcation?

A set is one point. `forca onset` moves one parameter at a time, over its bounds, and
solves for the values where something starts or stops growing:

```
$ forca onset bank:hysteresis
Following steady state 1 of 1: unstable, growth 0.06341 (turing, k = 0.2412, ω = 0)

Bifurcations reached by moving one parameter, smallest change first (change = share of its range):
  parameter    set's value     bifurcation at    change  type               k_c       ω_c  unstable side   also unstable there
  etaE               1.621       0.5765344392     5.22%  hopf                 0   0.23631  below           turing
  etaI              -2.953       -1.705339269     6.24%  hopf                 0    0.2171  above           turing
  kappaIE           21.341        23.00082999     8.30%  hopf                 0   0.23936  above           turing
  etaE               1.621        3.407818631     8.93%  turing         0.24329         0  below           -
  etaI              -2.953       -5.232386753    11.40%  turing         0.24946         0  above           -
  kappaIE           21.341        18.67179611    13.35%  turing         0.23684         0  above           -
  etaI              -2.953       0.4835309074    17.18%  hopf                 0   0.29793  below           turing
  etaE               1.621       -2.017513332    18.19%  hopf                 0   0.15386  above           turing
  etaI              -2.953       0.7728046429    18.63%  turing         0.29152         0  below           -
  etaE               1.621       -2.202478338    19.12%  turing         0.22024         0  above           -
  kappavI            0.421       0.8666421525    44.56%  turing_hopf     1.5158    4.5626  above           turing
  kappavI            0.421       0.8809517063    46.00%  hopf                 0    4.5502  above           turing, turing_hopf
  sigmaIE            7.844        4.246247354    55.35%  turing         0.33199         0  above           -
```

This takes about half a minute, and tells you which parameter to follow next:

- `etaE` has four bifurcations, three below the set and one above it, and one of them is
  the nearest of all. It is the obvious one to follow.
- A `-` in the last column means that nothing else grows there, so the uniform state is
  stable beyond that point.
- The gap junctions would have to be twice as strong before they change anything. The
  oscillation that starts there is about 20 times faster than the others
  (``\omega`` 4.56 against 0.24).

## Step 6: follow the branches

`forca onset` finds the points. `forca continue all` also follows what starts at each
of them: the stripes and the oscillations, stable or not. The file says along what:

```yaml
continuation:            # forca continue
  vary: etaE
  range: [-10.0, 15.0]
```

```
$ forca continue all bank:hysteresis
Found along etaE from -10 to 15 in 1D, on 1 branch of steady states:
  T1       -2.2024783  Turing (static pattern)          k = 0.2202
  H1       -2.0175133  Hopf (bulk oscillation)          ω = 0.1539
  H2       0.57653444  Hopf (bulk oscillation)          ω = 0.2363
  T2        3.4078186  Turing (static pattern)          k = 0.2433  (the other end of the pattern from T1)

From T1:
  Static pattern with wavenumber k = 0.220245 (wavelength 28.53). Subcritical: small patterns are unstable, so it appears with a jump.
  Fold (two patterns meet and vanish) at etaE = -4.351384196
  Fold (two patterns meet and vanish) at etaE = 7.13980159
  Hysteresis: the uniform state and the pattern are both stable for etaE from -4.3513842 to -2.2024783.
  Hysteresis: the uniform state and the pattern are both stable for etaE from 3.4078186 to 7.1398016.
  (Stable to perturbations of the pattern's own period. Longer ones, which can change the number of stripes, are tested by continue pattern.)
  …

From H1:
  Limit cycles for etaE from -2.01651 to 0.679568, period 40.79 at the Hopf point and 26.6 at the end of the branch.
  Largest swing of RE: from 0.11705 to 0.93406, at etaE = 0.273614.
  Stable on part of the branch, for changes that are the same at every point in space; others are not tested.
  Fold of cycles at etaE = 0.679592
  …
```

This takes about three minutes. The solver can print a few `Failure to converge` messages, here
where a branch of cycles shrinks to nothing at the other Hopf point. If a branch had
stopped too soon, the summary would end with a line `Warning: …`.

![Everything along etaE](../assets/tutorials/sweep_branches.png)

Follow the diagram from left to right:

- With little drive, the uniform state (red) is quiet and stable. At **T1** it becomes
  unstable (black), and it is stable again only after **T2**, where it is active everywhere.
- The **stripes** (orange: their highest and lowest rate) are one closed branch from T1 to T2.
  Both ends are **subcritical**: the branch starts backwards and unstable, and turns
  stable at a fold. So stripes do not grow gradually from nothing. They appear at full size.
- The **oscillation** (green and blue) is one branch as well, from **H1** to **H2**, so it is found
  twice, once from each end. It lies inside the range where stripes grow too. The
  line is green and solid where *uniform* changes die out. It does not say that the oscillation
  survives next to the stripes: only a simulation can.
- The set (dashed line) sits between H2 and T2, where the stripes are the only stable
  state here. That is why its simulation was so clear.

## Step 7: test it, with another starting condition

The diagram makes a prediction that the sweep could not. For `etaE` between 3.41 and
7.14 the uniform state is stable *and* so are the stripes. The starting condition then
decides. Try `etaE=5.5`, with the same shape of disturbance in two sizes:

```
$ forca sim bank:hysteresis etaE=5.5 --perturb eigenvector --amplitude 0.3
  …
End state: decayed to homogeneous steady state

$ forca sim bank:hysteresis etaE=5.5 --perturb eigenvector --amplitude 1
  …
End state: static pattern, dominant k = 0.2412
```

![Stripes where the uniform state is stable](../assets/tutorials/sweep_large_start.png)

Same parameters, two outcomes. The small disturbance dies out and the large one becomes
stripes that stay, with no slow start this time. The unstable part of the branch (dotted) is
roughly the size that a disturbance needs.

This also shows the limit of a sweep. It would label this set `stable`, which is right, but
some of the 663 `stable` sets can hold a pattern as well. Continuation finds them, because
it follows the pattern and not the uniform state.

## Step 8: the map

The sweep suggested that `sigmaIE` decides between oscillations and patterns. With
one set known well, that can be drawn exactly:

```
$ forca continue two-par bank:hysteresis --vary etaE,sigmaIE --range=-10,15 --range2 1.5,8
  …
Regions (share of the box):
  Uniform state                                  73.5 %
  Turing + bulk oscillation                       7.5 %
  Bistability                                    11.3 %
  Turing                                          6.3 %
  Bulk oscillation                                1.4 %
```

![Regions in etaE and sigmaIE](../assets/tutorials/sweep_two_par.png)

This takes about three minutes. Each line is a bifurcation from step 6, followed as `sigmaIE` changes too, and
the diagram of step 6 is a horizontal cut through it at the height of the black dot.

- The Hopf lines (red, dashed) hardly move. The reach of the synapses matters to an
  oscillation that is the same everywhere only through the conduction delays.
- The Turing line (blue) turns round at `sigmaIE` = 2.65. Below it there is only the
  oscillation, region V. This is the edge that the sweep showed. It was less sharp there
  because the other three parameters varied as well.
- In the green regions (II) both the uniform state and the stripes are stable. They are larger than
  the region where only patterns grow (III), and they close at the points **DT**, where the
  start of the stripes changes from a jump to gradual growth.

## Things to try

- Follow another parameter of the same set: `forca continue all bank:hysteresis --vary kappaIE --range 10,30`.
- Do the same with your own model. Copy the settings file, or put its sections in your model file, change the bounds,
  and start at step 2. [Your own projects](@ref) says where to put the files.
- Continue from `bank:oscillation` instead. What happens to it when `sigmaIE` grows?

[Exploring parameter space](../exploring.md) has every option of these commands.
