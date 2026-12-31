# Run AUTO-07p on the checks of this folder and save the points it finds in reference.toml,
# which the tests compare Forca with:  make auto-reference  (all), or
# make auto-reference NAME=morris-lecar. Needs AUTO:  make auto-setup

using TOML: TOML

const AUTO_DIR = get(ENV, "AUTO_DIR", joinpath(@__DIR__, "auto-07p"))

"The type of a labelled point, by the number AUTO writes for it in the TY column."
const AUTO_TYPES = Dict(
    1 => "BP",      # branch point (transcritical, pitchfork) of steady states
    2 => "LP",      # fold of steady states
    3 => "HB",      # Hopf point
    4 => "UZ",      # a parameter value asked for with UZR or UZSTOP
    5 => "LPC",     # fold of limit cycles
    6 => "BPC",     # branch point of limit cycles
    7 => "PD",      # period doubling
    8 => "TR",      # torus (Neimark–Sacker)
    9 => "EP",      # end of a branch
)

"""
    run_auto(folder, name)

Run AUTO on `name.auto` and `name.f90` in `folder` and return the labelled points it saved
in `b.name`, see [`read_auto`](@ref). AUTO works in a temporary copy of the folder, so it
leaves no files behind.
"""
function run_auto(folder, name)
    auto = joinpath(AUTO_DIR, "bin", "auto")
    isfile(auto) || error("AUTO-07p is not in $AUTO_DIR. Install it with  make auto-setup")
    work = joinpath(mktempdir(), name)
    cp(folder, work)
    # one thread: AUTO is slower with several on a small problem
    command = addenv(`$auto $name.auto`, "AUTO_DIR" => AUTO_DIR, "OMP_NUM_THREADS" => "1")
    log = joinpath(work, "auto.log")
    ran = success(pipeline(Cmd(command; dir=work); stdout=log, stderr=log))
    found = joinpath(work, "b.$name")
    ran && isfile(found) || error("AUTO failed:\n" * read(log, String))
    return read_auto(found)
end

"""
    read_auto(file)

The labelled points in an AUTO `b.` file, in the order AUTO found them: a dictionary for
each, with `"type"` (see `AUTO_TYPES`), `"branch"` (its number) and one number for every
column of the file, by the names in the `.auto` script, such as `"I"`, `"V"` or `"MAX V"`.
"""
function read_auto(file)
    points = Dict{String,Any}[]
    columns = String[]
    for line in eachline(file)
        if occursin(r"^\s*0\s+PT\s+TY\s+LAB", line)
            # the header of a branch; names may contain one space ("MAX V")
            columns = split(strip(line), r"\s{2,}")[5:end]
        elseif !isempty(columns) && !occursin(r"^\s*0(\s|$)", line)
            values = split(line)
            branch, _, type, label = parse.(Int, values[1:4])
            label == 0 && continue
            point = Dict{String,Any}(zip(columns, parse.(Float64, values[5:end])))
            point["branch"] = abs(branch)
            point["type"] = AUTO_TYPES[abs(type) % 10]
            push!(points, point)
        end
    end
    return points
end

"Save the points of `name` in its reference.toml."
function save_reference(name)
    folder = joinpath(@__DIR__, name)
    points = run_auto(folder, name)
    file = joinpath(folder, "reference.toml")
    open(file, "w") do io
        println(io, "# What AUTO-07p found with $name.auto and $name.f90.")
        println(io, "# Written by  make auto-reference NAME=$name ; don't edit by hand.")
        return TOML.print(io, Dict("points" => points); sorted=true)
    end
    println("Saved $(length(points)) points in $file")
    return nothing
end

has_script(name) = isfile(joinpath(@__DIR__, name, "$name.auto"))
foreach(save_reference, isempty(ARGS) ? filter(has_script, readdir(@__DIR__)) : ARGS)
