# An epidemic that travels

SIRS with movement, a PDE: a front that crosses a country, waves that come back,
which of them are stable, and a spiral on a square. The tutorial is
[docs/src/projects/epidemic.md](../../docs/src/projects/epidemic.md).

```
forca sim space epidemic                 # a front, on a line
forca sim space epidemic-sheet --gif     # the same on a square, with bumps that even out
forca sim epidemic-waves                 # immunity in 8 stages: the epidemic comes back
forca continue wave epidemic-waves       # the wave, its speed and stability (about 2 minutes)
forca sim space epidemic-spiral --gif    # a wave with a loose end
```
