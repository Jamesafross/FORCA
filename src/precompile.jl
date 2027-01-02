# precompile.jl
# Runs a few tiny jobs while Forca is being installed, so Julia keeps their
# compiled code. Without this every command spends most of a minute compiling
# before it starts. It costs about a minute, once, each time Forca changes.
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

# Run commands on the tiny model, quietly: each job is (command, mode, overrides...)
function run_tiny_jobs(jobs)
    mktempdir() do dir
        write(joinpath(dir, "model.yaml"), TINY_MODEL)
        settings = joinpath(dir, "p.settings.yaml")
        write(settings, TINY_SETTINGS)
        with_logger(NullLogger()) do
            redirect_stdout(devnull) do
                for (command, mode, overrides...) in jobs
                    main(
                        [command, mode, settings, overrides...];
                        results_root=joinpath(dir, "results"),
                    )
                end
            end
        end
    end
end

@compile_workload run_tiny_jobs([
    ("check", ""),
    ("sim", "point"),
    ("sim", "space"),
    ("explore", "sample"),
    ("sim", "space", "field.dimension=2"),
])
