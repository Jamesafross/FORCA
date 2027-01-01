using Documenter, Forca

makedocs(;
    sitename="Forca",
    modules=[Forca],
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://forcabif.org/stable/",
        collapselevel=1,
        assets=["assets/forca.css"],
        size_threshold=400_000,
        size_threshold_warn=300_000,   # the API pages are long
        description="Bifurcation analysis of ODEs, delay equations, PDEs and neural fields from a text file",
    ),
    pages=[
        "Home" => "index.md",
        "Getting started" => "getting_started.md",
        "The browser app" => "app.md",
        "Examples" => [
            "Overview" => "projects/index.md",
            "1: Rabbits and foxes" => "projects/rabbits_foxes.md",
            "2: Rabbits and foxes in space (PDE)" => "projects/rabbits_foxes_space.md",
            "3: Animal coat patterns (PDE in 2D)" => "projects/coat_patterns.md",
            "4: Red and grey squirrels" => "projects/squirrels.md",
            "5: An epidemic that travels (waves in a PDE)" => "projects/epidemic.md",
            "6: Neural field models" => "neural_field.md",
        ],
        "Tutorials" => [
            "Overview" => "tutorials/index.md",
            "Tutorial 1: The fold" => "tutorials/fold.md",
            "Tutorial 2: The pitchfork" => "tutorials/pitchfork.md",
            "Tutorial 3: The Hopf bifurcation" => "tutorials/hopf.md",
            "Tutorial 4: The cusp" => "tutorials/cusp.md",
            "Tutorial 5: The Brusselator" => "tutorials/brusselator.md",
            "Tutorial 6: Predator and prey" => "tutorials/predator_prey.md",
            "Tutorial 7: The Morris–Lecar neuron" => "tutorials/morris_lecar.md",
            "Tutorial 8: The Lorenz system" => "tutorials/lorenz.md",
            "Tutorial 9: From a sweep to bifurcations" => "tutorials/sweep_to_bifurcations.md",
            "Tutorial 10: Your own figure from a diagram" => "tutorials/own_figures.md",
            "Tutorial 11: The Rössler system" => "tutorials/roessler.md",
        ],
        "Guide" => [
            "The forca command" => "command.md",
            "Model files" => "model_files.md",
            "The parameter file" => "parameters.md",
            "Continuation" => "continuation.md",
            "Using a diagram elsewhere" => "results.md",
            "Simulation" => "simulation.md",
            "Exploring parameter space" => "exploring.md",
            "The pipeline" => "pipeline.md",
            "Delay differential equations" => "delays.md",
            "PDEs and spatial DDEs" => "space.md",
            "Field instabilities" => "field.md",
        ],
        "API reference" => [
            "Models, continuation, exploration" => "api.md",
            "Neural fields" => "api_field.md",
            "Delays and PDEs" => "api_space.md",
        ],
    ],
    warnonly=[:missing_docs, :cross_references],
)

# Documenter deploys only if `repo` is the name GitHub uses, so the site would stop, without an
# error, when the repository is renamed: both its names work here
const REPOSITORY = let here = get(ENV, "GITHUB_REPOSITORY", "")
    if here in ("Jamesafross/FORCA", "Jamesafross/Forca.jl")
        here
    else
        "Jamesafross/Forca.jl"
    end
end

deploydocs(;
    repo="github.com/$REPOSITORY.git",
    cname="forcabif.org",
    devbranch="main",
    push_preview=false,
)
