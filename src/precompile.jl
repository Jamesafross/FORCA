# precompile.jl
# Runs a few tiny jobs while Forca is being installed, so Julia keeps their
# compiled code. Without this every command spends up to three minutes compiling
# before it gives a result. It costs a few minutes, once, each time Forca changes.
# To switch it off while you change Forca's own code, see CONTRIBUTING.md.
using PrecompileTools: PrecompileTools, @compile_workload

# A small field model of its own, so this does not depend on any project
const TINY_MODEL = """
name: precompile
parameters:
  a: 2.0
  b: 0.5
  s: 1.0
  c: 1.0
variables:
  u: [-3.0, 3.0]
  v: [-3.0, 3.0]
equations:
  u: -u + a*psi_u - b*psi_v
  v: 0.5*(-v + u)
field:
  inputs:
    psi_u:
      source: tanh(u)
      kernel: exponential
      scale: s
      speed: c
    psi_v:
      source: v
      kernel: exponential
      scale: s
      speed: c
"""
# A point model, r' = r (a + b r² - r⁴), θ' = w - r cos θ: cycles from the Hopf point a = 0,
# back to their fold at a = -b²/4, and on to a fold of the steady states (a SNIC) at r = w.
# It has two variables, like most small models: the codes for the derivatives in the curves of
# two parameters are for one number of variables each.
const TINY_CYCLES = """
name: cycles
parameters:
  a: -0.2
  b: 1.0
  w: 1.2
variables:
  x: [-1.5, 1.5]
  y: [-1.5, 1.5]
expressions:
  r2: x^2 + y^2
equations:
  x: x*(a + b*r2 - r2^2) - y*(w - x)
  y: y*(a + b*r2 - r2^2) + x*(w - x)
continuation:
  param1: a
  range1: [-0.4, 0.8]
  param2: b
  range2: [0.5, 1.5]
  n_seeds: 2
  po_mesh: [20, 4]
  dsmax_po: 0.1
  max_steps: 100
  max_steps_codim2: 20
  max_steps_po: 60
"""
const TINY_SETTINGS = """
model: model
parameters:
  a: 2.5
steady_states:
  n_starts: 20
field:
  k_max: 5.0
  n_k: 20
simulate:
  t_end: 2.0
simulate_space:
  t_end: 1.0
  n_x: 16
sample:
  n: 4
  ranges:
    a: [1.5, 3.0]
    b: [0.1, 1.0]
"""

# Run commands on a tiny model, quietly: each job is (command, mode, settings file,
# overrides...)
function run_tiny_jobs(jobs)
    mktempdir() do dir
        write(joinpath(dir, "model.yaml"), TINY_MODEL)
        write(joinpath(dir, "field.settings.yaml"), TINY_SETTINGS)
        write(joinpath(dir, "cycles.yaml"), TINY_CYCLES)
        with_logger(NullLogger()) do
            redirect_stdio(; stdout=devnull, stderr=devnull) do
                for (command, mode, file, overrides...) in jobs
                    main(
                        [command, mode, joinpath(dir, file), overrides...];
                        results_root=joinpath(dir, "results"),
                    )
                end
            end
        end
    end
end

@compile_workload run_tiny_jobs([
    ("check", "", "field.settings.yaml"),
    ("sim", "point", "field.settings.yaml"),
    ("sim", "space", "field.settings.yaml"),
    ("explore", "sample", "field.settings.yaml"),
    ("sim", "space", "field.settings.yaml", "field.dimension=2"),
    ("continue", "steady-state", "cycles.yaml"),
    ("continue", "all", "cycles.yaml"),
])
