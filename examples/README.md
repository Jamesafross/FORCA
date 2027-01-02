# Examples

Each folder holds a model with the settings of every command in one file, `NAME.yaml`. A file
`NAME.settings.yaml` holds other settings for a model next to it. Type the name to use one:
`forca continue fold`. `forca use` and `forca models` list them all.

**Start here**: small studies, each with a [tutorial](../docs/src/projects/index.md)

| folder | what it is |
|---|---|
| `rabbits-foxes` | a prey and its predator: when do the foxes die out? |
| `rabbits-foxes-space` | the same two in a wood: a PDE in 1D |
| `coat-patterns` | spots and stripes: a PDE in 2D |
| `squirrels` | grey squirrels replace the red ones |
| `epidemic` | an epidemic that travels: waves in a PDE |
| `neural-field` | excitatory and inhibitory cells with gap junctions, a sweep and a bank of sets |

**One equation or a few**, most with a [tutorial](../docs/src/tutorials/index.md)

| folder | what it shows |
|---|---|
| `fold`, `pitchfork`, `hopf`, `cusp` | one kind of bifurcation each |
| `brusselator` | a chemical oscillator |
| `predator-prey` | several steady states, and oscillations |
| `fitzhugh-nagumo`, `morris-lecar`, `wilson-cowan` | neurons and populations of them |
| `lorenz`, `roessler` | chaos |
| `neural-mass` | two neural masses with an [isola](../docs/src/continuation.md#isolas) of cycles |

**Delays and space**: [delays](../docs/src/delays.md), [PDEs](../docs/src/space.md)

| folder | what it shows |
|---|---|
| `hutchinson`, `mackey-glass`, `delayed-neurons` | delay differential equations |
| `brusselator-turing`, `vegetation-stripes` | patterns in a PDE, standing and moving |
| `diffusive-logistic-delay` | a PDE with a delay |
| `delayed-neural-field`, `own-kernel` | neural fields: two delays, and a kernel given as a formula |

Your own work goes in [`projects/`](../projects/README.md). To add an example here, see
[Adding an example to Forca](../docs/src/projects/index.md#adding-an-example-to-forca).
