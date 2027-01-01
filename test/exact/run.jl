# Compare what Forca finds for a whole model with an answer worked out by hand. Runs with all
# the tests (make test), or on its own:  make test-exact , or for one  make test-exact NAME=cusp
# Every other file here is one model: it says what the exact answer is, runs Forca as
# `forca continue` does, and compares. A new file needs no other change.

isdefined(@__MODULE__, :tmp_model) || include(joinpath(@__DIR__, "..", "helpers.jl"))
# run_forca, forca_points and value_at, as in the comparisons with AUTO
isdefined(@__MODULE__, :run_forca) || include(joinpath(@__DIR__, "..", "auto", "tools.jl"))

@testset "Forca against exact solutions" begin
    all_models = [f[1:(end - 3)] for f in readdir(@__DIR__) if f != "run.jl"]
    # arguments are names of models only when this file is what was started
    chosen = abspath(PROGRAM_FILE) == @__FILE__() && !isempty(ARGS) ? ARGS : all_models
    @testset "$name" for name in chosen
        name in all_models ||
            error("No model \"$name\"; there are: $(join(all_models, ", "))")
        include(joinpath(@__DIR__, name * ".jl"))
    end
end
