# Example project: red and grey squirrels

Grey squirrels compete with the native red ones for food, first in one wood and
then on a map of Great Britain and Ireland, let go where and when they really
were:

```
∂R/∂t = r_R R (1 - (R + c_G G)/K_R) + D ∇²R
∂G/∂t = r_G G (1 - (G + c_R R)/K_G) + D ∇²G
```

```
forca use squirrels          # one wood, no map
forca check                  # who wins?
forca continue               # could they have shared it?

forca use squirrels-uk       # the map
forca sim space --gif        # 1876 to 2026, about a minute
```

The tutorials [Red and grey squirrels](../../docs/src/projects/squirrels.md) and
[Squirrels on a map](../../docs/src/projects/squirrels_map.md) go through every
step. The map is an illustration, not a forecast: the second tutorial says what
it leaves out.

`maps/britain-ireland.csv` is the coastline, in km on the British National Grid,
made with Natural Earth (public domain) by `scripts/make_map.py`.
