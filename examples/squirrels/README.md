# Example project: red and grey squirrels

Grey squirrels compete with the native red ones for food in one wood:

```
dR/dt = r_R R (1 - (R + c_G G)/K_R)
dG/dt = r_G G (1 - (G + c_R R)/K_G)
```

```
forca use squirrels
forca check                  # who wins?
forca continue               # could they have shared it?
```

The tutorial [Red and grey squirrels](../../docs/src/projects/squirrels.md) goes
through every step.
