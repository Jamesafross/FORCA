# Runs the tests: every file in the folders below, which are those of src/. A new file in one
# of them needs no other change. For some folders only:
#   make test-part DIR="pde delays", or  julia --project=cli test/runtests.jl pde delays

include("helpers.jl")

const FOLDERS = [
    "models",
    "stability",
    "delays",
    "pde",
    "simulation",
    "continuation",
    "explore",
    "commandline",
    # the examples and the package as a whole
    "package",
    # whole models against an exact solution, and against AUTO-07p
    "exact",
    "auto",
]

# The test files of a folder; exact and auto have a runner of their own
function test_files(folder)
    folder in ("exact", "auto") && return [joinpath(@__DIR__, folder, "run.jl")]
    return filter(endswith(".jl"), readdir(joinpath(@__DIR__, folder); join=true))
end

let unknown = setdiff(ARGS, FOLDERS)
    isempty(unknown) ||
        error("No test folder $(join(unknown, ", ")). There are: $(join(FOLDERS, ", "))")
end

@testset "Forca" begin
    @testset "$folder" for folder in (isempty(ARGS) ? FOLDERS : ARGS)
        foreach(include, test_files(folder))
    end
end
