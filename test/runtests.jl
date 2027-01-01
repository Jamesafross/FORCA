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

@testset "Forca" begin
    include("models.jl")
    include("stability.jl")
    include("continuation.jl")
    include("simulation.jl")
    include("explore.jl")
    include("examples.jl")
    include("modes.jl")
    include("failures.jl")
    include("results.jl")
    include("two_par.jl")
    include("waves.jl")
    include("branches.jl")
    include("doubling.jl")
    include("delays_space.jl")
    include("outline.jl")
    include("sheet.jl")
    include("auto/run.jl")
    include("cli.jl")
    include("quality.jl")
end
