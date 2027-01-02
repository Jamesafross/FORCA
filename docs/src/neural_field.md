# Example: neural field models

`projects/example-neural-field/` holds E–I next-generation neural field models with
gap junctions (Byrne, Ross, Nicks & Coombes 2022, *Brain Topography*
35:36–53). These were the models of
[Neural_Field_with_gaps](https://github.com/Jamesafross/Neural_Field_with_gaps),
which Forca was extracted from.

| model | gap junctions | synapses |
|---|---|---|
| `nogap` | none | current |
| `gap-ii` | I–I | current |
| `gap-all` | E–E, I–I, E–I (κv_EI = κv_IE) | current |
| `gap-ii-conductance` | I–I | conductance (voltage shunts) |

Four settings files go with them: `neural-field` (the bulk Hopf of `gap-ii`), `neural-field-turing` (static Turing
patterns), `neural-field-sweep` (a wide search, step by step in
[From a sweep to bifurcations](@ref tutorial_sweep)) and `neural-field-shunting` (Turing–Hopf waves of
`gap-ii-conductance`). Their bank has the sets `stripes`, `front` and `hysteresis`.

For each population A ∈ {E, I}:

```
τ_A dR_A/dt = −κv R_A + 2 R_A V_A + Δ_A/(π τ_A)
τ_A dV_A/dt = η_A + V_A² − (π τ_A R_A)² + Σ_B κ_AB U_AB   (+ gap currents κv_EI (V_B − V_A))
(1 + α_AB⁻¹ d/dt)² U_AB = Ψ_AB,      Ψ_AB = w_AB ⊗ R_B   (with conduction delays)
```

written as `U̇ = P, Ṗ = α²(Ψ − U) − 2αP`, so the point model has 12
variables. Index convention: `kappaAB`, `alphaAB`, `sigmaAB` mean "onto A
from B".

By default excitation reaches further than inhibition in these models
and searches: `sigmaEE` and `sigmaIE` (the kernels of E cells) are longer than
`sigmaEI` and `sigmaII` (those of I cells). Set the four `sigma`s in
`[parameters]` or `[sample.ranges]` for anything else.

The right-hand sides, Jacobians, steady states, dispersion relations and
continuation results were checked against the original hand-written code
(identical to round-off; the same Hopf, Hopf–Hopf, Bautin and
Bogdanov–Takens points). Values computed independently in Python are
part of the test suite: the Hopf of `gap-ii` at `etaI ≈ −14.0206` with
ω ≈ 3.991, and the Turing–Hopf onset of `gap-ii-conductance`
(`neural-field-shunting.settings.toml`) at `etaE ≈ 0.3126` with k ≈ 1.5, ω ≈ 0.141.

```
forca use neural-field
forca continue                                    # bifurcation diagram of the point model
forca continue -m gap-all                         # the same with gaps between all populations

forca use neural-field-turing
forca sim bank:stripes --gif                      # stripes grow out of the uniform state
forca sim bank:stripes --2d                       # the same set in 2D
forca continue all bank:stripes --vary etaE       # the branch they lie on

forca instabilities neural-field-shunting         # where Turing–Hopf waves start
```
