# [Squirrels on a map](@id project_squirrels_map)

The [red and grey squirrels](@ref project_squirrels) again, now wandering about
on a map of Great Britain and Ireland. The greys are let go where and when they
really were, from 1876 on.

![Reds and greys from 1876 to 2026](../assets/projects/squirrels_map.gif)

This is an illustration of what a simple model does, not a reconstruction or a
forecast. [What it leaves out](@ref squirrels_missing) is at the end.

```math
\begin{aligned}
\frac{\partial R}{\partial t} &= r_R R \left(1 - \frac{R + c_G G}{K_R}\right) + D \nabla^2 R \\
\frac{\partial G}{\partial t} &= r_G G \left(1 - \frac{G + c_R R}{K_G}\right) + D \nabla^2 G
\end{aligned}
\qquad \text{and nothing crosses the coast}
```

Okubo and others wrote down this kind of model for the grey squirrel in 1989
([doi:10.1098/rspb.1989.0070](https://doi.org/10.1098/rspb.1989.0070)).

## The model file

`projects/example-squirrels/models/squirrels-uk.yaml` has the equations of
`squirrels.yaml`, one more parameter, and two more sections:

```yaml
parameters:
  …
  D: 5.0       # how fast the squirrels spread, km2 per year
…
diffusion:
  red: D
  grey: D
space:
  region: ../maps/britain-ireland.csv    # the coastline, in km
  points: 400                            # cells along the longest side: 3 km each
  boundary: neumann                      # nothing crosses the coast
```

`region` is a file with the outline of the domain, instead of a `length`. Forca
fills it with square cells. [Map-shaped domains](@ref map_domains) describes the
file, so you can use an outline of your own.

## The parameter file

`projects/example-squirrels/params/squirrels-uk.toml`:

```toml
model = "../models/squirrels-uk.yaml"

[parameters]             # replace the defaults of the model file
D = 5.0                  # km2 a year: how fast the squirrels spread

[simulate]               # forca sim space
initial = { red = 2.4, grey = 0.0 }    # reds everywhere, no greys
t_end = 2026.0
save_every = 1.0

[simulate_space]
t_start = 1876.0
gif_frames = 151         # with --gif: one frame a year
colors = ["Reds", "Greys"]

[[simulate_space.releases]]
name = "Henbury Park, Cheshire"
t = 1876.0
at = [387.0, 374.0]
variable = "grey"
amount = 2.0             # squirrels
radius = 5.0             # spread over the land within 5 km
```

and six more releases like the last one: Woburn (1890), Loch Long (1892),
Richmond Park (1902), Wrexham (1903), Castle Forbes in Ireland (1911) and
Aberdare (1922). Time is the year, and places are kilometres east and north on
the British National Grid. The places, years and numbers are from
[Wildlife Online](https://www.wildlifeonline.me.uk/questions/answer/whats-the-story-behind-the-grey-squirrel-in-britain),
which lists more releases than these. The number at Aberdare is a guess, because
nobody wrote it down.

## Run it

```
$ forca use squirrels-uk
$ forca sim space --gif
Starting from red = 2.4, grey = 0.0 at every point
Grid: britain-ireland.csv, 34249 cells of side 3.018, neumann boundary
End state: moving or still evolving pattern, red ∈ [2.072e-32, 2.4]
```

It takes about a minute. `pattern.gif` is the animation above, and `pattern.png`
shows four of its years:

![The map in 1876, 1926, 1976 and 2026](../assets/projects/squirrels_map.png)

- Every release grows into a disc of greys with a sharp edge, and the reds
  disappear behind the edge.
- The discs grow at a steady speed, so the later a place is reached, the further
  it is from any release.
- The greys never reach Anglesey, the Isle of Wight or the Scottish islands,
  because nothing crosses the sea here.

By hand: greys move into land full of reds at the speed

```math
2\sqrt{D\, r_G \left(1 - c_R \frac{K_R}{K_G}\right)} = 2.95 \text{ km a year},
```

and at ``2\sqrt{D\, r_G} = 4`` km a year where there are no reds. The reds lose,
but they do slow the greys down.

## How close is it?

``D`` is the least certain number. A range of 1 to 20 km² a year is
[quoted from Okubo and others](https://doi.org/10.1007/s12080-018-0371-6). We
chose 5 by comparing a few runs with the years below, so this table shows how
well one number can do, and is not a test of the model.

| | greys in the model | on record (Wildlife Online) |
|---|---|---|
| York | 1924 | most of Yorkshire by the mid-1950s |
| Carlisle | 1953 | Cumbria by the mid-1980s |
| Belfast | 1976 | middle of Ulster by the late 1970s |
| Truro | 2026 | most of Cornwall by the mid-1980s |

The year in the model is the first with half of the greys that the land can feed.
The model is some 30 years early in the north of England and 40 years late in
Cornwall. No single ``D`` mends both.

## [What it leaves out](@id squirrels_missing)

- **The land.** Here it is the same everywhere. Real greys do best in broadleaved
  woods, and reds hold out in conifers.
- **The reds that are left.** In this model the greys take all of the mainland.
  In reality reds still live in much of Scotland, in the north of England and in
  Ireland, helped by people who keep the greys out.
- **Disease.** Greys carry squirrelpox, which kills reds.
- **Chance.** Two squirrels often die out. Here they always multiply, and even a
  small part of a squirrel does.
- **People.** They carried greys to many more places than these seven.
- Reds start on every island of the map, whether or not they ever lived there.

## Things to try

- Faster squirrels: `forca sim space --gif D=20`. The speed doubles.
- Greys that take less food: `forca sim space --gif c_G=0.5`. The greys still
  spread, but the reds stay, in smaller numbers.
- A quick look on a coarse map: `forca sim space --points 150`. Cells that are
  wider than the edge of a disc make it move a little too fast.
- Let greys go on the Isle of Wight: add a release at `[450.0, 87.0]`.
- Another map: `projects/example-squirrels/scripts/make_map.py` made this
  coastline from [Natural Earth](https://www.naturalearthdata.com) (public
  domain). Change the box of longitudes and latitudes at its top.
