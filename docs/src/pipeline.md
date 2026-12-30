# The pipeline

`make pipeline` chains three stages, each of which also runs on its own and
saves what the next one reads:

1. **select** (`STAGE=select`): sample parameter space with `[sample]` and
   keep, for each label in `pipeline.labels`, the `per_label` sets nearest
   an onset. Each is saved as a complete parameter file, usable as `PARAMS=`.
2. **events** (`STAGE=events`): for one parameter file, the steady states and
   every bifurcation along `param1` within ± `window` × the range width of
   its value → `events.csv` (optionally the full continuation too).
3. **simpast** (`STAGE=simpast`): for each event whose type is in
   `pipeline.types`, step `offset` × range width onto the unstable side,
   kick the state that has just lost stability along the critical mode and
   simulate with the matching mode: the field on a ring at the field level
   (k and ω from the event), the point model at the mass level. The
   parameter set itself is simulated too if it is already unstable.

With `pipeline.source = "current"` the pipeline skips selection and works
on the parameter file as it is. `summary.csv` lists every simulation with
the predicted and measured growth rates and the end state.
