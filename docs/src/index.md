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
[Examples](projects/index.md)
[Source on GitHub](https://github.com/Jamesafross/FORCA)

```@raw html
</div>
```

![Bifurcation diagram of the Morris–Lecar neuron: steady states, two Hopf points, and limit cycles with their folds](assets/tutorials/morris_lecar.png)

The Morris–Lecar neuron, one of the examples. This diagram takes two commands:

```
forca use morris-lecar
forca continue
```

Forca is young research software, tested on Linux only. Its continuation of steady states and limit cycles is done by
[BifurcationKit.jl](https://github.com/bifurcationkit/BifurcationKit.jl). MIT licence.
