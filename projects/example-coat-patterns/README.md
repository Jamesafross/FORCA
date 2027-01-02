# Example project: animal coat patterns

Spots and stripes from two chemicals on a square piece of skin: `u` makes more
of itself and switches on pigment, `v` is used up and spreads faster.

```
∂u/∂t = a - u + u²v + Du ∇²u
∂v/∂t = b - u²v     + Dv ∇²v
```

```
forca use coat-patterns   # work with coat-patterns.settings.toml from now on
forca check               # can a pattern grow?
forca instabilities       # it can while b < 1.558
forca sim space           # b = 1: spots
forca sim space b=1.45    # stripes
```

The tutorial [Animal coat patterns](../../docs/src/projects/coat_patterns.md)
goes through every step. Start with
[`example-rabbits-foxes`](../example-rabbits-foxes) if you are new to Forca.
