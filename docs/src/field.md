# Field instabilities

For a model with a `field` section, `make instabilities` finds every instability of
the spatially homogeneous steady states along `param1`, at every wavenumber.

## Exact spectrum with delays

Linearising about a homogeneous state u* with a perturbation e^{λt+ikx}
gives

```
λ δu = J_loc δu + Σ_j B_j δψ_j − D k² δu,      δψ_j = Ŵ_j(k, λ) ∇s_j · δu
```

with `J_loc = ∂f/∂u` at fixed inputs, `B_j = ∂f/∂ψ_j`, `D` the diffusion
coefficients and `Ŵ_j(k, λ) = ∫ w_j(x) e^{−λ|x|/c} e^{−ikx} dx`. For the
exponential and wizard-hat kernels Ŵ is a *rational* function of λ, so it is
realised as a small linear system (`ż = A z + b s`, `ψ = c·z`): the delays
become a few extra linear states, and the spectrum at each k is the set of
eigenvalues of one finite matrix, [`field_matrix`](@ref). No root finding,
no missed roots. At k = 0 without delays it is the point model's Jacobian.

| kernel | w(x) | Ŵ (B = 1 + σλ/c, q = σk) | ∫w |
|---|---|---|---|
| exponential | e^{−\|x\|/σ}/(2σ) | B / (B² + q²) | 1 |
| wizard_hat | (\|x\|/σ − 1) e^{−\|x\|/σ}/σ | 2(B²−q²)/(B²+q²)² − 2B/(B²+q²) | 0 |
| gaussian | e^{−x²/2σ²}/(σ√2π) | e^{−q²/2} (no delays) | 1 |
| local | δ(x) | 1 | 1 |

A kernel that the model file gives as a formula ([Your own kernel](@ref)) is
written as `w(r) = C·e^{Ar} b` with a small matrix `A`, made from the values of the
formula. Then `Ŵ = 2 C·M (M² + k²)⁻¹ b` with `M = λ/c − A`, which is rational in λ
as well, so the same method applies and nothing else changes. In 2D
`Ŵ = 2π C·M (M² + k²)^{−3/2} b`.

## Two space dimensions

`dimension = 2` in `[field]` makes the field two-dimensional.
Everything that uses the dispersion relation (`check`, `field`,
`explore MODE=sample`) then uses the 2D kernels. x becomes the distance r,
and each kernel keeps its shape and total weight:

| kernel | w(r) | Ŵ (B = 1 + σλ/c, q = σk) |
|---|---|---|
| exponential | e^{−r/σ}/(2πσ²) | B / (B² + q²)^{3/2} |
| wizard_hat | 2(r/2σ − 1) e^{−r/σ}/(2πσ²) | (2B²−q²)/(B²+q²)^{5/2} − 2B/(B²+q²)^{3/2} |
| gaussian | e^{−r²/2σ²}/(2πσ²) | e^{−q²/2} (no delays) |

What changes from 1D to 2D:

- The steady states do not change, because the total weights are the same.
- Gaussian kernels: Ŵ is the same, so the dispersion relation and every label
  are the same.
- Exponential kernels: Ŵ falls faster with k (as k⁻³ instead of k⁻²), so
  Turing and wave instabilities can appear, disappear or change wavelength.
- With a finite speed `c` the mean distance a signal travels is 2σ instead
  of σ, so conduction delays are longer and even the bulk (k = 0)
  oscillation changes.

So a parameter set keeps its 1D label for certain only with Gaussian kernels.
Otherwise screen again with `SET="field.dimension=2"`.

With a finite `c` the 2D Ŵ contains fractional powers of λ and the spectrum
is not that of a finite matrix. The growth rates are found by Newton's
method on the characteristic equation ([`Forca.sheet_eigen`](@ref)), started from
an approximate matrix, from the uncoupled local dynamics and from the
neighbouring wavenumber.

## Mode types

The eigenvalue at the peak of its growth over k classifies each instability:

- `real`: k = 0, real (fold / branch point of the homogeneous state)
- `hopf`: k = 0, complex (bulk oscillation)
- `turing`: k > 0, real (static pattern)
- `turing_hopf`: k > 0, complex (travelling or standing waves)
- `hopf+turing`: the k = 0 oscillation is unstable as well as the static
  mode, even if it grows a little slower. The static pattern may then never
  settle: simulate the set to see which one wins
- `short_wave`: growth largest at `k_max`: no preferred pattern size
- `local`: the same growth at every k: a mode of the local dynamics that
  the coupling does not touch (every point oscillates on its own). Also a
  curve that peaks at some k > 0 but still grows at least half as fast at
  `k_max` ([`is_unselective`](@ref)): the kernels have died out there, so
  every short wave grows about equally and a simulation forms grid-scale
  structure that gets finer as the grid is refined

A mode counts also where another one grows faster. The dispersion curve shows only the
largest growth rate at each k, so a fast local oscillation can lie above a Turing or
Turing–Hopf mode at every k. FORCA follows each eigenvalue from one wavenumber to the next
([`unstable_modes`](@ref), [`find_onsets`](@ref)), and such a set is labelled `local+turing`.
The events of `make instabilities` are still the points where the first mode starts to grow.

## Output

`make instabilities` writes `events.csv` (type, location, critical k and ω, steady
state), `dispersion.csv` (Re/Im λ(k) either side of each event) and, if
`continuation.param2` is set and `instabilities.n2 > 0`, `onset_map.csv`: the
onset of each type in the (param1, param2) plane. With Plots:
`dispersion.png` and `onset_map.png`.

Events are located without continuation by [`locate_events`](@ref): steady
states on an `n1`-point grid, tracked by nearest neighbour, and every sign
change of the growth rate (or change in the number of states) refined by
bisection.
