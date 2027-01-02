# [10. Your own figure from a diagram](@id tutorial_own_figures)

A bifurcation diagram shows how large an oscillation is. Often the question is another one, such as
*how fast does this neuron fire at each current?* The answer is already in the diagram, because Forca works out the period of
every cycle. This tutorial takes the numbers out of two finished diagrams and draws the firing-rate curves of two
Morris–Lecar neurons in one figure.

It starts where [tutorial 7](@ref tutorial_morris_lecar) ends, and uses Python with `numpy` and `matplotlib`. The same in Julia is
[at the end](@ref own_figures_julia).

## Step 1: make the diagram

```
$ forca continue morris-lecar
…
Saved results in …/results/morris-lecar/continuation
(results.json there has every branch and bifurcation in one file)
```

This takes a few minutes, and only has to be done once. Everything below reads `results.json`, and takes no time.

## Step 2: look inside

Start Python in the Forca folder:

```python
import json
import matplotlib.pyplot as plt
import numpy as np

def load(name):
    return json.load(open(f"results/{name}/continuation/results.json"))

d = load("morris-lecar")
for name, b in d["branches"].items():
    print(name, b["type"], len(b["param"]), "points")
for name, q in d["points"].items():
    print(f'{name:5} {q["type"]:15} {d["param_name"]} = {q["param"]:.4f}')
```

```
steady_1 steady 232 points
cycle_H1 cycle 301 points
cycle_H2 cycle 301 points
H1    hopf            I = 93.8576
H2    hopf            I = 212.0188
LPC1  fold_of_cycles  I = 88.2932
LPC2  fold_of_cycles  I = 216.9004
```

`d` is an ordinary dictionary. `d["branches"]` are the lines of the diagram and `d["points"]` its labels, both by name: `cycle_H1` is
the branch of cycles that starts at `H1`. A branch is a set of lists that belong
together: entry 17 of `b["param"]`, `b["stable"]` and `b["period"]` is the current, stability and period of the 17th cycle, counted from 0.
[Using a diagram elsewhere](@ref using_results) lists everything there is.

There are two branches of cycles because Forca follows one from each Hopf point. Between the folds they are the same cycle, met from both ends.

## Step 3: a first answer

In tutorial 7 the neuron could rest or fire between a fold of cycles and a Hopf point. The points have names, so the exact ranges take two lines:

```python
at = {name: q["param"] for name, q in d["points"].items()}
print(f'rest or firing: {at["LPC1"]:.2f} < I < {at["H1"]:.2f} and {at["H2"]:.2f} < I < {at["LPC2"]:.2f}')
```

```
rest or firing: 88.29 < I < 93.86 and 212.02 < I < 216.90
```

## Step 4: the firing rate

Time is in milliseconds in this model, so a period ``T`` is a rate of ``1000/T`` Hz. Only stable cycles are firing that lasts. This function
gives the rate along a branch, with a gap (NaN) where the cycles are unstable:

```python
def rate(b):
    return np.array(b["param"]), np.where(b["stable"], 1000 / np.array(b["period"]), np.nan)

current, hz = rate(d["branches"]["cycle_H1"])
ok = ~np.isnan(hz)
print(f"firing starts at I = {current[ok][0]:.2f} with {hz[ok][0]:.1f} Hz")
print(f"at I = 100: {np.interp(100, current[ok], hz[ok]):.2f} Hz")
```

```
firing starts at I = 88.29 with 7.4 Hz
at I = 100: 11.72 Hz
```

A simulation gives the same: `forca sim morris-lecar I=100` ends with `period ≈ 85.29`, which is 11.72 Hz.

This neuron cannot fire slowly. It jumps from rest to about 7 Hz, which is called **class II** excitability.

## Step 5: a second neuron

With four parameters changed (Rinzel and Ermentrout, 1989) the same model starts to fire in another way. They are in a settings file of
their own, `examples/morris-lecar/morris-lecar-class1.settings.yaml`. It names the model, and what it leaves out is taken from
the settings in `morris-lecar.yaml`:

```yaml
model: morris-lecar

parameters:
  gCa: 4.0
  V3: 12.0
  V4: 17.4
  phi: 0.06667

continuation:
  range1: [0.0, 150.0]
  param2: null         # no second parameter, unlike in morris-lecar.yaml
  …
```

```
$ forca continue morris-lecar-class1
== Equilibrium branches: 2
  branch 1: F1 fold at I = 39.9632
  branch 2: H1 hopf at I = 97.7866  (ω ≈ 0.2522)
== Periodic-orbit branches: 1
  from Hopf at I = 97.7866: fold of cycles at I = 116.149
  from Hopf at I = 97.7866: SNIC (saddle-node on the cycle) at I = 39.9632
```

Here the cycles end at a **SNIC**, a fold of the steady states that lies on the cycle itself, where the period becomes infinite.

## Step 6: both in one figure

```python
fig, ax = plt.subplots(figsize=(6.4, 4), layout="constrained")
for name, color, label in (("morris-lecar", "#2a78d6", "class II"), ("morris-lecar-class1", "#d1495b", "class I")):
    for b in load(name)["branches"].values():
        if b["type"] == "cycle":
            ax.plot(b["param"], 1000 / np.array(b["period"]), ":", color=color, lw=1)      # all cycles, thin
            ax.plot(*rate(b), color=color, lw=2.5, label=label)                            # the stable ones on top
            label = None                                                                   # one entry in the legend
ax.set(xlabel="applied current I (µA/cm²)", ylabel="firing rate (Hz)", xlim=(30, 225), ylim=(0, 45))
ax.legend(frameon=False)
fig.savefig("firing-rate.png", dpi=150)
```

![Firing rate against current for the two neurons: one starts at zero, the other at about 7 Hz](../assets/tutorials/firing_rate.png)

Solid lines are stable firing, dotted lines unstable cycles.

- **Class I** (red) starts at rate zero, and a small change in the current gives any low rate you like.
- **Class II** (blue) starts with a jump, and its rate then stays between 7 and 16 Hz over the whole range of currents.

Neither of these can be read off the usual diagram, which shows the voltage.

## Step 7: test a prediction

Close to a SNIC the rate should grow like the square root of the distance from it, ``f \propto \sqrt{I - I_c}``. The file has
``I_c`` and cycles very close to it, so this can be tested:

```python
d = load("morris-lecar-class1")
snic = d["points"]["SNIC1"]["param"]
current, hz = rate(d["branches"]["cycle_H1"])
for i in (-60, -40, -20, -1):
    x = current[i] - snic
    print(f"I - Ic = {x:7.3f}: {hz[i]:5.2f} Hz, divided by the square root {hz[i] / np.sqrt(x):.2f}")
```

```
I - Ic =  10.237: 13.34 Hz, divided by the square root 4.17
I - Ic =   0.356:  3.13 Hz, divided by the square root 5.25
I - Ic =   0.043:  1.15 Hz, divided by the square root 5.51
I - Ic =   0.018:  0.75 Hz, divided by the square root 5.56
```

The last column settles to a constant as the distance goes to zero, as it should. Ten units away the square root is no longer
a good description.

## [The same in Julia](@id own_figures_julia)

[`load_results`](@ref) reads the file into the same dictionary, with ordinary vectors:

```julia
using Forca, Plots

d = load_results("results/morris-lecar/continuation")
fig = plot(xlabel = "applied current I", ylabel = "firing rate (Hz)", legend = false)
for b in values(d["branches"])
    b["type"] == "cycle" || continue
    plot!(fig, b["param"], ifelse.(b["stable"], 1000 ./ b["period"], NaN), color = :blue, lw = 2.5)
end
savefig(fig, "firing-rate-julia.png")
```

If you ran the continuation from Julia, with `res = explore(…)`, then `results_dict(res)` is the same dictionary and no file is needed.

## Things to try

- Draw the size of the spikes against the current, `b["max"]["V"]` minus `b["min"]["V"]`. Which neuron has spikes that shrink?
- Take `phi` between the two values with `forca continue morris-lecar-class1 phi=0.1` and see whether the curve still starts at zero.
- Put the unstable rest state in the figure of your own model: a steady branch has `b["values"]["V"]` instead of `max` and `min`.
