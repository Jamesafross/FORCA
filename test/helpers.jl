# helpers.jl
# Models and shortcuts shared by the test files. To run one file on its own:
#   julia --project=cli -e 'include("test/helpers.jl"); include("test/continuation/waves.jl")'

using Forca, Test, LinearAlgebra

const ROOT = pkgdir(Forca)
const MODELS = joinpath(ROOT, "examples", "models")
const NF = joinpath(ROOT, "projects", "example-neural-field")
# the neural field setup of these tests
const GAP_II = joinpath(NF, "params", "neural-field.toml")
# a model by name: examples/models or projects/*/models
model(name; kw...) = load_model(Forca.resolve_model_path(name, pwd()); kw...)

# the files of a folder; a project can do without models/ or params/
files_in(dir) = isdir(dir) ? readdir(dir; join=true) : String[]

# A model file written on the fly
function tmp_model(text)
    path = tempname() * ".yaml"
    write(path, text)
    return path
end

# gap-ii with two slow variables that spread by diffusion: K, positive, which shifts the
# drives, and A
const SLOW_MODEL = tmp_model(
    replace(
        read(joinpath(NF, "models", "gap-ii.yaml"), String),
        "name: gap-ii\n" => "name: slow-field\n",
        "\nparameters:\n" => "\nparameters:\n  tauK: 100.0\n  tauA: 200.0\n  gK: 1.0\n  DK: 1.0\n  DA: 0.5\n",
        "\nexpressions:\n" => "  K:\n    range: [1.0, 100.0]\n    positive: true\n  A: [0.0, 10.0]\n\nexpressions:\n",
        "VE: (etaE " => "VE: (etaE + gK*log(K) ",
        "\nfield:\n" => "  K: (1 - K + RE + RI)/tauK\n  A: (-A + RE + RI)/tauA\n\nfield:\n  diffusion:\n    K: DK/tauK\n    A: DA/tauA\n",
    ),
)

const FOLD_MODEL = """
name: fold
parameters:
  mu: 1.0
variables:
  x: [-3.0, 3.0]
equations:
  x: mu - x^2
"""

# One population with a balanced kernel, u' = -u + A w ⊗ f(u): u = 0 is the uniform state
# when h = 0. Ŵ < 0 for this kernel, so A < 0 excites wavelengths near 2π sigma.
const RING_MODEL = tmp_model("""
name: ring
parameters:
  beta: 1.0
  h: 0.0
  A: -8.0
  sigma: 1.0
variables:
  u: [-3.0, 3.0]
equations:
  u: -u + A*Psi
field:
  inputs:
    Psi:
      source: 1/(1 + exp(-beta*(u - h)))
      kernel: wizard_hat
      scale: sigma
record: [u]
""")

# z = u + iv with z' = (μ + iω)z - |z|²z + A w ⊗ z has the exact waves z = r e^{i(kx - Ωt)}:
#   r² = μ + A Re Ŵ,  -Ω = ω + A Im Ŵ,  Ŵ = Ŵ(k, -iΩ) with the conduction delays
const PLANE_WAVES = """
name: plane-waves
parameters: {mu: 0.5, omega: -1.0, A: 1.5, sigma: 1.0, c: 2.0}
variables:
  u: [-2.0, 2.0]
  v: [-2.0, 2.0]
equations:
  u: mu*u - omega*v - (u^2 + v^2)*u + A*Pu
  v: mu*v + omega*u - (u^2 + v^2)*v + A*Pv
field:
  inputs:
    Pu: {source: u, kernel: exponential, scale: sigma, speed: c}
    Pv: {source: v, kernel: exponential, scale: sigma, speed: c}
record: [u, v]
"""

# The same without inputs, in a PDE: z' = (μ + iω)z - (1 + iβ)|z|²z + D∇²z has the exact
# waves r e^{i(kx - Ωt)}, r² = μ - Dk², Ω = βr² - ω
const DIFFUSIVE_WAVES = """
name: diffusive-waves
parameters: {mu: 1.0, omega: -1.0, b: 3.0, D: 1.0, L: 25.0}
variables:
  u: [-2.0, 2.0]
  v: [-2.0, 2.0]
equations:
  u: mu*u - omega*v - (u^2 + v^2)*(u - b*v)
  v: mu*v + omega*u - (u^2 + v^2)*(v + b*u)
diffusion: {u: D, v: D}
space: {length: L, points: 100, boundary: periodic, dimensions: 1}
record: [u, v]
"""

# J₀ from its integral
bessel_j0(x) = sum(cos(x * sin((i - 0.5) * π / 200)) for i in 1:200) / 200

# a model by name as a field on a sheet
sheet_model(name) = set_field_dimension!(model(name), 2)

# the [simulate_space] settings of a config, some of them changed
function sim_settings(cfg; changes...)
    return merge(
        Forca.field_sim_settings(cfg),
        Dict{String,Any}(string(name) => value for (name, value) in changes),
    )
end

# A sheet run that was not simulated: its first variable is 0.5 + f(x, y, t) at the times
# `ts`, the others are 0
function made_up_run(f, m, g, ts; j=3, λ=0.0im)
    points = [(x, y) for y in g.axis.x for x in g.axis.x]
    frame(t) = hcat([Float32(0.5 + f(x, y, t)) for (x, y) in points], zeros(Float32, g.N))
    return Forca.SheetRun(
        m,
        (; t=ts, u=frame.(ts), retcode=:Success),
        (; t=ts),
        g,
        fill(0.5, n_variables(m)),
        j,
        j * 2π / g.L,
        λ,
        "random",
        0.0,
        nothing,
    )
end

# what every diagram has, whatever made it, and the file reads back as the same dictionary
function check_results(res)
    d = results_dict(res)
    @test all(
        haskey(d, key) for key in (
            "format",
            "kind",
            "model",
            "variables",
            "parameters",
            "param_name",
            "param_range",
            "branches",
            "points",
            "curves",
            "curve_points",
        )
    )
    for b in values(d["branches"])
        n = length(b["param"])
        @test n > 0 && length(b["stable"]) == n && b["stable"] isa Vector{Bool}
        for key in ("values", "max", "min", "mean"), v in values(get(b, key, Dict()))
            @test length(v) == n
        end
        @test b["type"] == "steady" || b["from"] == "set" || haskey(d["points"], b["from"])
    end
    @test all(haskey(d["branches"], q["branch"]) for q in values(d["points"]))
    @test all(length(c["param"]) == length(c["param2"]) > 0 for c in values(d["curves"]))
    @test all(
        haskey(d["points"], name) for c in values(d["curves"]) for
        name in get(c, "points", [])
    )
    @test all(
        haskey(d["curves"], name) for q in values(d["curve_points"]) for name in q["on"]
    )
    file = joinpath(mktempdir(), "results.json")
    @test save_results(res, file) == file
    @test isequal(load_results(file), d) && isequal(load_results(dirname(file)), d)
    # strict JSON: no NaN or Infinity outside strings
    @test !occursin(r"NaN|Infinity|[:,\[]-?Inf", read(file, String))
    return d
end
