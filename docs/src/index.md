# Forca

```@raw html
<div class="forca-hero">
  <p class="forca-tagline">Bifurcation diagrams from a short text file.</p>
  <p>Forca is a Julia tool in the spirit of XPP and AUTO, for ordinary and delay differential equations, reaction–diffusion
  equations and neural fields. Write down a model, and Forca finds its steady states, follows them as parameters change, and simulates it.</p>
</div>
<div class="forca-buttons">
```

[Get started](getting_started.md)
[The browser app](app.md)
[Examples](projects/index.md)
[Source on GitHub](https://github.com/Jamesafross/FORCA)

```@raw html
</div>
```

**Forca is pre-alpha software.** Names, file layouts and results can change from one version to the next, and it is tested
on Linux only. Check important results in another way, and please
[report what looks wrong](https://github.com/Jamesafross/FORCA/issues).

![Bifurcation diagram of the Wilson–Cowan model: steady states with two folds and a Hopf point, limit cycles that end on a homoclinic orbit, and the fold and Hopf curves in two parameters](assets/wilson_cowan.png)

The Wilson–Cowan model of excitatory and inhibitory cells, one of the examples.
This diagram takes two commands:

```
forca use wilson-cowan
forca continue
```

## In your browser

The same commands run from a page in your browser. Choose a model, type in parameter values and press Run:

[![The browser app showing the bifurcation diagram and the two-parameter diagram of the Wilson–Cowan model](assets/app/wilson_cowan.png)](app.md)

The app runs on your own computer and comes with Forca: `forca app-setup` once, then `forca app`.
[See what it can do](app.md).

Forca's continuation of steady states and limit cycles is done by
[BifurcationKit.jl](https://github.com/bifurcationkit/BifurcationKit.jl). MIT licence.
