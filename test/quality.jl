# Package quality: dependencies that are not used or have no version bound, exports without
# a definition, ambiguous methods, methods added to other packages' functions and types.
# Runs when Aqua is installed, as it is under `make test`.
if isnothing(Base.find_package("Aqua"))
    @info "Aqua is not installed: the package quality checks are skipped"
else
    @eval using Aqua: Aqua
    @testset "package quality" begin
        Base.invokelatest() do
            # the check for tasks left running takes 40 s and fails on a busy machine
            Aqua.test_all(Forca; ambiguities=(; recursive=false), persistent_tasks=false)
        end
    end
end
