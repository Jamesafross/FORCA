# Runs the tests: every file in the folders below, which are those of src/. A new file in one
# of them needs no other change. For some folders only:
#   make test-part DIR="pde delays", or  julia --project=cli test/runtests.jl pde delays
#
# All of them (no folders named) run in several processes at once, four if the computer has the
# processors and the memory. FORCA_TEST_PROCESSES=1 runs them one after the other.

using Distributed, Test

# The slowest first, so that no process is left with a long one at the end
const FOLDERS = [
    # whole models against an exact solution, and against AUTO-07p
    "exact",
    "auto",
    "continuation",
    "stability",
    "simulation",
    "pde",
    "delays",
    "explore",
    "commandline",
    "models",
    # the examples and the package as a whole
    "package",
]

# The test files of a folder; exact and auto have a runner of their own
function test_files(folder)
    folder in ("exact", "auto") && return [joinpath(@__DIR__, folder, "run.jl")]
    return filter(endswith(".jl"), readdir(joinpath(@__DIR__, folder); join=true))
end

# A process takes about 2.5 GB
function number_of_processes(n_files)
    asked = get(ENV, "FORCA_TEST_PROCESSES", "")
    isempty(asked) || return clamp(parse(Int, asked), 1, n_files)
    room = floor(Int, Sys.total_memory() / 3.5e9)
    return clamp(min(Sys.CPU_THREADS, room), 1, min(4, n_files))
end

let unknown = setdiff(ARGS, FOLDERS)
    isempty(unknown) ||
        error("No test folder $(join(unknown, ", ")). There are: $(join(FOLDERS, ", "))")
end

const FILES = reduce(vcat, test_files.(isempty(ARGS) ? FOLDERS : ARGS))
const PROCESSES = isempty(ARGS) ? number_of_processes(length(FILES)) : 1

if PROCESSES == 1
    include("helpers.jl")
    @testset "Forca" begin
        @testset "$(relpath(file, @__DIR__))" for file in FILES
            include(file)
        end
    end
else
    println("Running $(length(FILES)) test files in $PROCESSES processes")
    addprocs(PROCESSES; exeflags=`--project=$(Base.active_project())`)
    @everywhere include($(joinpath(@__DIR__, "helpers.jl")))
    # Runs one file and gives back how long it took, whether it passed and what it printed
    @everywhere function run_test_file(file, name)
        log = tempname()
        passed, seconds = true, 0.0
        open(log, "w") do io
            # what goes through display() does not follow stdout
            pushdisplay(TextDisplay(io))
            redirect_stdio(; stdout=io, stderr=io) do
                seconds = @elapsed try
                    @testset "$name" begin
                        include(file)
                    end
                catch err
                    passed = false
                    # failed tests have been printed already
                    err isa Test.TestSetException || showerror(io, err, catch_backtrace())
                end
            end
            popdisplay()
        end
        return (; passed, seconds, output=read(log, String))
    end
    @testset "Forca" begin
        queue, results = copy(FILES), Pair{String,Bool}[]
        @sync for worker in workers()
            @async while !isempty(queue)
                file = popfirst!(queue)
                name = relpath(file, @__DIR__)
                # a process that dies fails its file
                died = false
                result = try
                    remotecall_fetch(run_test_file, worker, file, name)
                catch err
                    died = true
                    (; passed=false, seconds=NaN, output=sprint(showerror, err))
                end
                push!(results, name => result.passed)
                result.passed || println(result.output)
                println(
                    result.passed ? "passed  " : "FAILED  ",
                    rpad(name, 36),
                    lpad(round(result.seconds; digits=1), 6),
                    " s",
                )
                flush(stdout)
                died && break
            end
        end
        @testset "$name" for (name, passed) in results
            @test passed
        end
        # files that no process was left for
        @test isempty(queue)
    end
end
