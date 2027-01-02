# Example project: rabbits and foxes in space

A first PDE project: the prey and predator of
[`example-rabbits-foxes`](../example-rabbits-foxes), now spreading along a wood
of length L, with none surviving outside it:

```
∂R/∂t = r R (1 - R/K) - a R F + D ∂²R/∂x²
∂F/∂t = b a R F - m F         + D ∂²F/∂x²,   R = F = 0 at both ends
```

```
forca use rabbits-foxes-space   # work with rabbits-foxes-space.settings.toml from now on
forca check                     # can a few animals settle in this wood?
forca continue                  # rabbits need L > 3.14, foxes L > 4.95
forca sim space L=4             # large enough for rabbits, too small for foxes
```

The tutorial [Rabbits and foxes in space](../../docs/src/projects/rabbits_foxes_space.md)
goes through every step. Start with the project without space if you are new
to Forca.
