# [7. The Morris–Lecar neuron](@id tutorial_morris_lecar)

A conductance-based model of an excitable cell: membrane potential ``V``
and the fraction ``w`` of open potassium channels, driven by an applied
current ``I``. Calcium channels open instantly, with
``m_\infty(V)``; potassium channels relax towards ``w_\infty(V)`` with a
voltage-dependent time scale ``\tau_w(V)``:

```math
\begin{aligned}
C\,\dot V &= I - g_L (V - V_L) - g_{Ca}\, m_\infty(V)\,(V - V_{Ca}) - g_K\, w\,(V - V_K) \\
\dot w &= \phi\, \frac{w_\infty(V) - w}{\tau_w(V)}
\end{aligned}
```

With the parameters of Rinzel and Ermentrout (1989) the neuron starts to
fire through a **subcritical** Hopf bifurcation. This tutorial shows what
that means, and how to set the continuation steps for a parameter that
spans hundreds of units.

## Model file: many parameters, several expressions

`examples/morris-lecar/morris-lecar.model.yaml`:

```yaml
name: morris-lecar
description: "Morris–Lecar neuron: subcritical Hopf, fold of cycles, bistability"
parameters:
  I: 60.0        # applied current (µA/cm²)
  C: 20.0        # membrane capacitance (µF/cm²)
  gL: 2.0        # leak conductance (mS/cm²)
  gCa: 4.4       # calcium conductance
  gK: 8.0        # potassium conductance
  VL: -60.0      # reversal potentials (mV)
  VCa: 120.0
  VK: -84.0
  V1: -1.2       # calcium activation midpoint and slope
  V2: 18.0
  V3: 2.0        # potassium activation midpoint and slope
  V4: 30.0
  phi: 0.04      # potassium rate
variables:
  V: [-80.0, 60.0]     # membrane potential (mV)
  w: [0.0, 1.0]        # fraction of open potassium channels
expressions:
  m_inf: 0.5*(1 + tanh((V - V1)/V2))
  w_inf: 0.5*(1 + tanh((V - V3)/V4))
  tau_w: 1/cosh((V - V3)/(2*V4))
equations:
  V: (I - gL*(V - VL) - gCa*m_inf*(V - VCa) - gK*w*(V - VK))/C
  w: phi*(w_inf - w)/tau_w
```

Expressions can use earlier expressions and any function from the list in
[Model files](../model_files.md) (`tanh`, `cosh`, `exp`, …).

## Settings file: step sizes

`examples/morris-lecar/morris-lecar.settings.toml`:

```toml
model = "morris-lecar.model.yaml"

[continuation]
param1 = "I"
range1 = [0.0, 300.0]
param2 = "gCa"
range2 = [3.0, 6.0]
n_seeds = 5
dsmax = 1.0          # I spans hundreds of units: allow longer steps
dsmax_po = 0.3

[diagram]
y = "V"

[simulate]
t_end = 2000.0
t_plot = 500.0
```

The default largest step, `dsmax = 0.1`, suits ranges a few units wide
(tutorials 1 to 6). Across 300 µA/cm² it would need thousands of steps, so
it is raised to 1. Along the cycles, `dsmax_po` (default 0.05) is raised to
0.3 so that the branch can cross the whole range in `max_steps_po = 300`
steps. Larger is not always better: with `dsmax_po = 1` the Newton
iterations along the cycles diverge. If a branch of cycles stops short,
raise `max_steps_po` or `dsmax_po` a little at a time.

## Continue

```
$ make continue PARAMS=examples/morris-lecar/morris-lecar.settings.toml
== Equilibrium branches: 1
  branch 1: H1 hopf at I = 93.8576  (ω ≈ 0.07978)
  branch 1: H2 hopf at I = 212.019  (ω ≈ 0.1486)
== Codim-2 curves in (I, gCa): 0 fold, 2 Hopf, 0 switched from codim-2 points
  gh on hopf curve at I = 266.494, gCa = 3.35308
== Periodic-orbit branches: 2
  from Hopf at I = 93.8576: fold of cycles at I = 88.2931
  from Hopf at I = 212.019: fold of cycles at I = 216.903
```

![Morris–Lecar](../assets/tutorials/morris_lecar.png)

This is the classic picture of a class II neuron:

- The rest state is stable up to the Hopf point at ``I = 93.86`` and again
  after the second Hopf point at ``I = 212.0``.
- At both Hopf points the cycles are born **unstable** (open circles) and
  move back, into the region where rest is stable: both Hopf bifurcations
  are subcritical.
- Each unstable branch turns round at a **fold of cycles (LPC)**, at
  ``I = 88.29`` and ``I = 216.9``, and becomes the large **stable** cycle
  (filled): repetitive firing, with spikes up to +35 mV.
- So for ``88.3 < I < 93.9`` the neuron is **bistable**: it can rest or
  fire, depending on where it starts, and the unstable cycle is the
  boundary between the two. Firing starts with a finite amplitude and a
  finite frequency.
- In ``(I, g_{Ca})`` the two Hopf curves bound the region where rest is
  unstable. The GH point at ``g_{Ca} = 3.35`` on the upper curve is where
  that Hopf bifurcation turns supercritical.

## Simulate repetitive firing

```
$ make sim PARAMS=examples/morris-lecar/morris-lecar.settings.toml SET="I=150.0"
Leading eigenvalue λ = 0.26387 +0i (predicted growth rate 0.2639)
Final 500 time units: V in [-42.54, 35.26]
Oscillating: amplitude(V) = 77.8, period ≈ 66.17
```

![Morris–Lecar firing](../assets/tutorials/morris_lecar_sim.png)

The simulated spikes match the cycle that the continuation computed at
``I = 150.15`` (`periodic_orbits.csv`): ``V`` from −42.52 to 35.25 mV and a
period of 66.14.

[Tutorial 10](@ref tutorial_own_figures) turns this diagram into a curve of the firing rate.

Next: [the Lorenz system](@ref tutorial_lorenz), with three variables and
chaos.
