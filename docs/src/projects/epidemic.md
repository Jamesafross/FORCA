# [An epidemic that travels](@id project_epidemic)

An infection arrives at one side of a country. How fast does it cross, what does
it leave behind, and can it come back as a regular wave? This example follows
travelling waves in a PDE, in 1D and in 2D, and works out which of them
are stable.

It has the same files and commands as [Rabbits and foxes](@ref project_rabbits_foxes)
and [Rabbits and foxes in space](@ref project_rabbits_foxes_space). Read those
first.

```math
\begin{aligned}
\frac{\partial S}{\partial t} &= -g R_0 S I + \frac{R}{T} + D \nabla^2 S \\
\frac{\partial I}{\partial t} &= g R_0 S I - g I + D \nabla^2 I \\
\frac{\partial R}{\partial t} &= g I - \frac{R}{T} + D \nabla^2 R
\end{aligned}
```

- ``S`` can be infected, ``I`` is infected, ``R`` is immune: shares of the people.
- One case lasts a week (``g = 52`` per year) and infects ``R_0 = 1.6`` people
  where nobody is immune.
- Immunity wears off after a time ``T`` (0.7 years on average), and ``R`` becomes
  ``S`` again. This makes the model SIRS instead of SIR.
- Everybody moves about equally much, so ``S + I + R`` stays 1 everywhere and
  ``R = 1 - S - I`` needs no equation of its own.

Time is in years and distance in units of 100 km. It is a cartoon, not a model of
a real disease.

## The files

`examples/epidemic/epidemic.yaml` holds the model:

```yaml
parameters:
  R0: 1.6      # people that one case infects where nobody is immune
  g: 52.0      # 1/(time a case is infectious), per year: one week
  T: 0.7       # how long immunity lasts, years
  D: 0.1       # how fast people move about, (100 km)^2 per year
  L: 15.0      # length of the country, in units of 100 km
variables:
  S: [0.0, 1.0]     # can be infected
  I: [0.0, 1.0]     # infected
expressions:
  R: 1 - S - I      # immune
equations:
  S: -g*R0*S*I + R/T
  I: g*R0*S*I - g*I
diffusion:
  S: D
  I: D
space:
  length: L
  points: 750
  boundary: neumann   # nobody crosses the borders
  dimensions: 1
record: [I, S]
```

and the settings. A simulation starts with nobody infected and nobody immune, and lets a few
cases in at the left border:

```yaml
simulate:                # forca sim space
  initial: [1.0, 0.0]    # nobody infected, nobody immune
  t_end: 4.0             # years
  save_every: 0.02

simulate_space:
  releases:
    # a few cases arrive at the left border
    - variable: I
      t: 0.0
      at: 0.0
      radius: 0.2
      value: 0.01
```

## Step 1: a front

```
$ forca use epidemic
$ forca sim space
```

![The epidemic crosses the country](../assets/projects/epidemic_front.png)

Time runs upwards. The epidemic crosses the country as a front of fixed shape and
speed. A weaker second wave follows it, then a third, and then the infection stays
at a low level everywhere.

The speed can be worked out by hand. Far ahead of the front almost everyone can be
infected, and ``I`` follows the linear equation
``I_t = g(R_0 - 1) I + D I_{xx}``. Its slowest front moves at

```math
c = 2\sqrt{D\,g\,(R_0 - 1)} = 3.533,
```

353 km a year. In `spacetime.csv` the place where ``I`` falls below 0.01 moves
3.52 in the third year. The front gets to its final speed slowly, from below, as
fronts of this kind do, and the grid changes the speed a little too (about half a percent here).

### Is it stable?

The infection dies down to a steady state behind the front, so ask that one first:

```
$ forca check
…
2 steady state(s):
  1:  I = 0  S = 1   growth = +31.2  UNSTABLE (real)
  2:  I = 0.010027  S = 0.625   growth = -1.131  stable
```

State 1 is the country before the infection. It is unstable, which is why the front
can move into it. State 2 is what the front leaves behind. It is stable, and it is
approached in shrinking oscillations: the second and the third wave. In this model
they always die out, whatever the parameters are.

A front has a second way to be unstable on a square: it could buckle. Let the
infection in at three places, so that the front starts with bumps:

```
$ forca sim space epidemic-2d --gif
```

![A front with bumps evens out](../assets/projects/epidemic_2d.png)

The bumps even out. A part that lags behind has infected neighbours on more sides
and catches up. That is no accident of these numbers. A ripple of wavenumber
``\ell`` along the front only adds ``-D\ell^2`` to every growth rate, because all
the variables diffuse equally fast. **With equal diffusion, a straight front or
wave that is stable in 1D is stable in 2D as well.** Buckling needs
variables that spread at different speeds.

`epidemic-2d.settings.yaml` is a second study of the same model: it names it (`model: epidemic`) and holds only what
differs from the settings in `epidemic.yaml`. `space.dimensions: 2` makes the
domain a square.

## Step 2: an epidemic that comes back

``R/T`` says that everybody loses their immunity at the same rate, however long ago
they were ill: some after a week, some after years. Suppose it lasts about
equally long for everybody instead. A simple way to write that is to let people pass
through several immune stages, one after the other. `epidemic-waves.yaml` has eight,
each lasting ``T/8`` on average:

```yaml
expressions:
  R8: 1 - S - I - R1 - R2 - R3 - R4 - R5 - R6 - R7
  next: 8/T         # how fast people leave each stage
equations:
  S: -g*R0*S*I + next*R8
  I: g*R0*S*I - g*I
  R1: g*I - next*R1
  R2: next*(R1 - R2)
  …
```

The mean is still ``T``, and the spread is now about a third of it. The steady state is the
same as before, but no longer stable:

```
$ forca check epidemic-waves
…
  2:  I = 0.010027  S = 0.625   growth = +0.2828  UNSTABLE (hopf, ω = 6.941)
$ forca sim epidemic-waves
…
Oscillating: amplitude(I) = 0.06061, period ≈ 1.01
```

![An epidemic about every year](../assets/projects/epidemic_oscillation.png)

People who fell ill together can be infected again together. The epidemic comes
back about once a year, without any seasons in the model.

(With more stages the immunity gets closer to a fixed time. That limit is a delay, `I(t - tau)`,
which Forca can simulate, but it cannot follow the waves of a model with delays.)

## Step 3: which waves are stable?

Now put this on a ring 3000 km round. Neighbouring places can be a little out of step, and then
the epidemic runs round the ring once in each period. Such a wave has a fixed shape and speed.
`forca continue wave` finds it without a simulation and follows it as a parameter moves, here
``D``, how much people move about:

```
$ forca continue wave epidemic-waves
Following the wave from TH1, D = 6.44698
…
From TH1:
  Travelling wave with wavenumber k = 0.20944 (wavelength 30). Supercritical: it grows gradually from zero.
  Stable for D from 0.07 to 0.107998, speed 26.76 to 26.8 (tested on a ring of one wavelength).
  A smooth disturbance starts to grow at D = 0.107998, speed 26.807 (it oscillates with ω = 5.563 in the moving frame).
  …
  TH1: at D = 0.1 on a ring of 6 wavelengths: stable (largest growth -4.39e-06).
  In 2D, as straight crests: ripples along the crests make nothing grow faster.
```

![The wave as people move about more or less](../assets/projects/epidemic_waves.png)

Read it from right to left:

- At ``D = 6.447`` (TH1) people mix so much that no wave fits on the ring. By hand: a wave
  of wavenumber ``k = 2\pi/L`` grows at the rate ``0.2828 - Dk^2``, which is zero at ``D = 6.447``.
- Below that the wave exists, but it is unstable (dotted) down to ``D = 0.108``. The
  disturbance that grows does so slowly: near ``D = 3`` by a factor e in about 5 years.
- Below ``D = 0.108`` the wave is stable. That is a thin strip at the left edge; `--range 0.07,0.2` shows it better:

![The same wave, near the value where it becomes stable](../assets/projects/epidemic_waves_near.png)


Only ``L/\sqrt{D}`` matters, the length of the wave against how far people move. So the same result says that
at a given ``D`` **a wave is stable if it is longer than about** ``91\sqrt{D}``: 2900 km at ``D = 0.1``.
Short waves are unstable, long ones are stable.

The last two lines of the output test the wave nearest the file's ``D = 0.1`` further. One is
a ring with room for 6 waves, where neighbouring waves could bunch up. The other is a square, where the crests could buckle; as
in step 1, they do not.

The wave moves at 26.8, much faster than the front (3.5). It is not carried by people who
travel. Each place has its epidemic when its own immunity has worn off, a little later than the
place next to it, like a wave in a stadium.

## Step 4: a wave with a loose end

On a square a wave can break. `epidemic-spiral.settings.yaml` starts with an epidemic that ends in the
middle of the country: on one side people are still immune, on the other they are not.

```
$ forca sim space epidemic-spiral --gif
```

![A spiral epidemic](../assets/projects/epidemic_spiral.png)

The loose end curls round into people who are losing their immunity, and the epidemic turns into a spiral. In 1D this
cannot happen. But its waves are only some 500 km long, far below the 2900 km of step 3, so they should not last, and they do not: after about 15
years the spiral falls apart. The lower panel shows the mean over the country. Its swings grow
again after that, because more and more of the country has its epidemic at the same time.

## What Forca does and does not do here

- `forca continue wave` follows waves that repeat, on a ring, with their stability on the ring
  and as straight crests on a square.
- It does not follow a single front, a spiral, or curved crests. Those are simulated, as above.
- Growth rates are for small disturbances. They do not say what a large one does, such as a
  broken wave.

## Things to try

- A more infectious disease: `forca sim space epidemic R0=3` crosses the country faster,
  at ``2\sqrt{0.1 \cdot 52 \cdot 2} = 6.45``. The simulation gives 6.53, because this front is steeper and the grid is a
  little coarse for it; `--points 1500` gets closer.
- No loss of immunity in our lifetime: `forca sim space epidemic T=1000`. One front, and nothing behind it.
- Is the immunity long enough for waves? `forca instabilities epidemic-waves --param1 T --range1 0.1,1.5`
  finds that the oscillation starts at ``T = 0.374`` years.
- Let the infected people stay at home: that needs an equation for each group, since
  ``S + I + R`` is then no longer the same everywhere.
