# Example project: rabbits and foxes

A small, complete Forca project: one model file and one settings file, for a
prey and its predator. Rabbits `R` grow logistically and foxes `F` eat them:

```
dR/dt = r R (1 - R/K) - a R F
dF/dt = b a R F - m F
```

```
forca use rabbits-foxes   # work with rabbits-foxes.settings.toml from now on
forca check               # steady states: nothing, rabbits only, both
forca continue            # the foxes die out when their death rate m passes 1
forca sim                 # foxes and rabbits chase each other, then settle
```

The tutorial [An example project: rabbits and foxes](../../docs/src/projects/rabbits_foxes.md)
goes through every step and shows how to turn a copy of this folder into a
project of your own. The next one, with space, is
[`example-rabbits-foxes-space`](../example-rabbits-foxes-space).
