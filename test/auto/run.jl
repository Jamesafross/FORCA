# Compare Forca with the numbers saved from AUTO-07p. Runs with all the tests (make test), or
# on its own:  make test-auto , or for one check  make test-auto NAME=morris-lecar
# Every folder here with a check.jl is one check; README.md says how to add one.

include("tools.jl")

@testset "Forca against AUTO-07p" begin
    all_checks = filter(d -> isfile(joinpath(@__DIR__, d, "check.jl")), readdir(@__DIR__))
    # arguments are names of checks only when this file is what was started
    chosen = abspath(PROGRAM_FILE) == @__FILE__() && !isempty(ARGS) ? ARGS : all_checks
    @testset "$name" for name in chosen
        name in all_checks ||
            error("No check \"$name\"; there are: $(join(all_checks, ", "))")
        print_header(name)
        include(joinpath(@__DIR__, name, "check.jl"))
    end
end
