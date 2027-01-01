# files.jl
# What `forca` remembers between runs, where parameter files are found, the results folder,
# and suggestions for a mistyped name.

"""
File with the remembered parameter file and last simulation in space
(`~/.config/forca/state.toml`).
"""
function state_file()
    return joinpath(
        get(ENV, "XDG_CONFIG_HOME", joinpath(homedir(), ".config")), "forca", "state.toml"
    )
end

load_state(file=state_file()) = isfile(file) ? TOML.parsefile(file) : Dict{String,Any}()

function save_state(state, file=state_file())
    mkpath(dirname(file))
    tmp = file * ".$(getpid())"
    open(io -> TOML.print(io, state; sorted=true), tmp, "w")
    mv(tmp, file; force=true)
    return file
end

# --------------------------------------------------------------------------
# Parameter files and the results folder

"""
    project_roots()

Folders that hold projects: those of the environment variable `FORCA_PROJECTS`
(one or more, separated as in PATH), then projects/ of the Forca folder.
"""
function project_roots()
    yours = split(
        get(ENV, "FORCA_PROJECTS", ""), Sys.iswindows() ? ';' : ':'; keepempty=false
    )
    return filter(
        isdir, unique([abspath.(expanduser.(String.(yours))); joinpath(ROOT, "projects")])
    )
end

"""
Every project, a folder with models/ and params/ in one of [`project_roots`](@ref); yours
first.
"""
function project_dirs()
    return [
        joinpath(root, p) for root in project_roots() for
        p in readdir(root) if isdir(joinpath(root, p))
    ]
end

"""
The parameter files found by name, as `name => path`: params/, examples/params/ and the
params/ of every project.
"""
function param_files()
    dirs = [
        joinpath(ROOT, "params");
        joinpath(ROOT, "examples", "params");
        joinpath.(project_dirs(), "params")
    ]
    out = Pair{String,String}[]
    for d in filter(isdir, dirs), f in readdir(d)
        endswith(f, ".toml") &&
            !startswith(f, "bank") &&
            push!(out, splitext(f)[1] => joinpath(d, f))
    end
    return out
end

"""
Path of a parameter file given as a path, or by the name of one of [`param_files`](@ref);
`nothing` if there is none.
"""
function find_params(name)
    path = expanduser(name)
    isfile(path) && endswith(path, ".toml") && return abspath(path)
    name = get(OLD_PARAM_FILES, name, name)
    for (nm, f) in param_files()
        (name == nm || name == nm * ".toml") && return f
    end
    return nothing
end

function need_params(name)
    path = find_params(name)
    isnothing(path) || return path
    names = first.(param_files())
    return usage_error(
        "No parameter file \"$name\".",
        suggest(name, names),
        "\n`forca use` lists the files that come with Forca; for your own, give the path to a .toml file.",
    )
end

"""
    results_root(params)

Where results of parameter file `params` go, whatever folder the command
runs in: `results/` in the Forca folder for the files in it (as the make
commands do from there) and in a project of `FORCA_PROJECTS`, else `results/` next to the
parameter file. The environment variable `FORCA_RESULTS` names another folder than the one
in the Forca folder. A file that is itself inside a results folder uses that folder.
"""
function results_root(params)
    parts = splitpath(params)
    i = findfirst(==("results"), parts[1:(end - 1)])
    isnothing(i) || return joinpath(parts[1:i]...)
    inside = any(
        root -> startswith(realpath(params), joinpath(realpath(root), "")),
        [ROOT; project_roots()],
    )
    inside || return joinpath(dirname(params), "results")
    chosen = get(ENV, "FORCA_RESULTS", "")
    return isempty(chosen) ? joinpath(ROOT, "results") : abspath(expanduser(chosen))
end

# --------------------------------------------------------------------------
# "Did you mean"

# edits (insert, delete, replace, swap two neighbours) that turn a into b
function edit_distance(a, b)
    a, b = collect(a), collect(b)
    D = [
        if i == 0
            j
        elseif j == 0
            i
        else
            0
        end for i in 0:length(a), j in 0:length(b)
    ]
    for i in eachindex(a), j in eachindex(b)
        D[i + 1, j + 1] = min(D[i, j + 1] + 1, D[i + 1, j] + 1, D[i, j] + (a[i] != b[j]))
        if i > 1 && j > 1 && a[i] == b[j - 1] && a[i - 1] == b[j]
            D[i + 1, j + 1] = min(D[i + 1, j + 1], D[i - 1, j - 1] + 1)
        end
    end
    return D[end, end]
end

function suggest(name, names; prefix="")
    near = filter(
        n ->
            edit_distance(name, n) <= max(1, length(name) ÷ 3) ||
            (length(name) >= 3 && occursin(name, n)),
        unique(names),
    )
    isempty(near) && return ""
    sort!(near; by=n -> edit_distance(name, n))
    return " Did you mean " * join(prefix .* first(near, 3), ", ", " or ") * "?"
end
