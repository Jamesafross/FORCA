# Tests against AUTO-07p

Each folder here is one model that both Forca and [AUTO-07p](https://github.com/auto-07p/auto-07p)
worked out on their own. The numbers AUTO found are saved in `reference.toml`. The tests run Forca and
fail if a number differs from AUTO's by more than the check allows, so a change that breaks one shows a
red cross on its pull request. There, GitHub runs AUTO again first and compares with its new numbers. On
your own machine AUTO is only needed to make or renew the saved ones.

## Run them

```
make test-auto                      # every check (also part of make test)
make test-auto NAME=morris-lecar    # one check
```

## Add one

Say your model is `examples/mymodel/mymodel.model.yaml` with `mymodel.settings.toml` next to it.

1. Once: `sudo apt install gfortran` and `make auto-setup`, which downloads and compiles AUTO.
2. Copy `test/auto/morris-lecar` to `test/auto/mymodel`, and rename two files in it to `mymodel.f90`
   and `mymodel.auto`. The folder and these files need the same name.
3. `mymodel.f90`: type your equations into `FUNC`, and a parameter value with its steady state into
   `STPNT`. Type them from the paper, not from the YAML file, so that a mistake in either one is found.
   Write decimals as `4.4D0`.
4. `mymodel.auto`: set `e=`, `NDIM` (the number of variables), the names in `unames` and `parnames`, and
   the range. Parameter 11 is always the period. The last line saves under your name.
5. `make auto-reference NAME=mymodel` runs AUTO and writes `reference.toml`. Look in it to see what AUTO
   found. Run this again whenever you change the `.f90` or `.auto` file.
6. `check.jl`: one `compare(name, forca, auto; rtol)` for each number.
7. `make test-auto NAME=mymodel`, then commit the folder.

To see what Forca found, add `foreach(println, forca["points"])` to `check.jl`;
[Using a diagram elsewhere](../../docs/src/results.md) says what else is in there. `tools.jl` has the
functions the checks use.

## If the numbers differ

`rtol` is the largest relative difference allowed. Choose it before you look, from how accurate the
numbers should be: about 1e-6 for a steady state or Hopf point, 1e-5 for a fold of cycles, 1e-3 for a
value read between two points of a branch. If a check fails, do not raise `rtol` until it passes. Find
out which program is off: give each one smaller steps (`dsmax`, `dsmax_po` in Forca, `DSMAX` in AUTO)
or a finer mesh (`po_mesh`, `NTST`) and see which number moves.

If Forca is off and the fault can't be fixed at once, say why in a comment above the line and add
`known=true`. The table then says KNOWN and the tests still pass. Take it away with the fix, so that the
fault can't come back unnoticed.

## Why not XPP?

XPP can run a simulation from the command line (`xppaut model.ode -silent`), but its AUTO window only
opens in the interface, so its bifurcation diagrams can't be made by a script. XPP's AUTO window runs an
older version of the same AUTO, so AUTO-07p is the comparison to make.
