# [8. The Lorenz system](@id tutorial_lorenz)

Lorenz's three-variable model of convection:

```math
\begin{aligned}
\dot x &= \sigma (y - x) \\
\dot y &= x (\rho - z) - y \\
\dot z &= x y - \beta z
\end{aligned}
```

with the classic ``\sigma = 10``, ``\beta = 8/3`` and the heating ``\rho``
as the bifurcation parameter. The equations are unchanged under
``(x, y) \to (-x, -y)``, and this symmetry shapes the whole diagram.

## Files: choosing what to plot with `record`

`examples/lorenz/lorenz.model.yaml`:

```yaml
name: lorenz
description: "Lorenz system: pitchfork at rho = 1, subcritical Hopf at rho ≈ 24.74"
parameters:
  rho: 28.0      # Rayleigh number (scaled)
  sigma: 10.0    # Prandtl number
  beta: 2.6666666666666665   # 8/3, aspect ratio
variables:
  x: [-20.0, 20.0]
  y: [-20.0, 20.0]
  z: [0.0, 50.0]
record: [x, z]
equations:
  x: sigma*(y - x)
  y: x*(rho - z) - y
  z: x*y - beta*z
```

`record` lists the variables saved along branches and offered for plots
(default: the first two). The diagram shows the first one, here ``x``;
`make diagram ... SET="diagram.y=z"` shows ``z`` instead.

`examples/lorenz/lorenz.settings.toml`:

```toml
model = "lorenz.model.yaml"

[continuation]
param1 = "rho"
range1 = [0.0, 30.0]
param2 = "sigma"
range2 = [5.0, 20.0]
n_seeds = 5
max_steps_po = 150

[simulate]
t_end = 100.0
t_plot = 50.0
initial = [1.0, 1.0, 1.0]
save_every = 0.01
```

## Continue

```
$ make check PARAMS=examples/lorenz/lorenz.settings.toml
3 steady state(s):
  1:  x = -8.4853  z = 27   growth = +0.09396  UNSTABLE (hopf, ω = 10.19)
  2:  x = 2.4128e-12  z = -9.8669e-12   growth = +11.83  UNSTABLE (real)
  3:  x = 8.4853  z = 27   growth = +0.09396  UNSTABLE (hopf, ω = 10.19)
```

At ``\rho = 28`` every steady state is unstable. To see how that happened:

```
$ make continue PARAMS=examples/lorenz/lorenz.settings.toml
== Equilibrium branches: 2
  branch 1: B1 bp at rho = 1.0
  branch 2: H2 hopf at rho = 24.7369  (ω ≈ 9.625)
  branch 2: H1 hopf at rho = 24.7368  (ω ≈ 9.625)
== Codim-2 curves in (rho, sigma): 0 fold, 1 Hopf, 0 switched from codim-2 points
== Periodic-orbit branches: 2
```

![Lorenz](../assets/tutorials/lorenz.png)

- At ``\rho = 1`` the origin (no convection) loses stability at a
  **pitchfork** (BP), exactly as in tutorial 2: the symmetry makes the two
  new steady states ``C_\pm`` (steady convection rolls turning either way)
  appear together. Forca finds them as one branch through the BP.
- ``C_\pm`` lose stability together at a Hopf point at
  ``\rho = 24.737``, the known value ``\sigma(\sigma + \beta + 3)/(\sigma -
  \beta - 1) = 24.7368``. It is reported twice, once for each of ``C_\pm``.
- The cycles are **unstable** and lie at ``\rho < 24.74``: the Hopf
  bifurcation is subcritical, like Morris–Lecar's. Here, however, they never
  turn round into a stable cycle. Followed down in ``\rho``, their period
  grows towards a homoclinic orbit of the origin at ``\rho \approx 13.93``
  (`max_steps_po` stops the branches a little before it).
- In ``(\rho, \sigma)`` the Hopf curve
  ``\rho = \sigma(\sigma + \beta + 3)/(\sigma - \beta - 1)`` is closest to the
  ``\sigma`` axis at ``\sigma \approx 9.5`` (``\rho \approx 24.70``), so
  ``\sigma = 10`` is close to the easiest Prandtl number to destabilise;
  for ``\sigma < \beta + 1`` the steady states never lose stability this way.

## Simulate: chaos

Past ``\rho = 24.74`` there is no stable steady state and no stable cycle
nearby: the system goes to the **Lorenz attractor**.

```
$ make sim PARAMS=examples/lorenz/lorenz.settings.toml
```

![Lorenz attractor](../assets/tutorials/lorenz_sim.png)

``x`` switches irregularly between circling ``C_+`` and ``C_-``. The
"period" that `make sim` prints for such a run is only the mean spacing of
peaks: a continuation diagram shows where the steady states and cycles are,
and a simulation is still needed to see what the system does when none of
them is stable.

## Where next

- [The Rössler system](@ref tutorial_roessler) follows a cycle through one period doubling after
  another into chaos.
- [Model files](../model_files.md) has the full format of a model file.
- [The settings file](../parameters.md) lists every setting.
- [Continuation](../continuation.md) explains the method and every option of the diagram.
- [From a sweep to bifurcations](@ref tutorial_sweep) starts from a large model and rough
  bounds, and finds the interesting sets first.
- [Exploring parameter space](../exploring.md) samples and sweeps many parameter sets
  at once.
