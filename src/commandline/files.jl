# files.jl
# What `forca` remembers between runs, where settings files are found, the results folder,
# and suggestions for a mistyped name.

"""
File with the remembered settings file and last simulation in space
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
# Settings files and the results folder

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

"The settings used when none are given; they explain every setting."
const DEFAULT_SETTINGS = joinpath(ROOT, "params", "default.settings.yaml")

"Every project, a folder in one of [`project_roots`](@ref); yours first."
function project_dirs()
    return [
        joinpath(root, p) for root in project_roots() for
        p in readdir(root) if isdir(joinpath(root, p))
    ]
end

"The folders of the examples that come with Forca."
function example_dirs()
    return filter(isdir, readdir(joinpath(ROOT, "examples"); join=true))
end

"""
How the name of a settings file ends: fold-slow.settings.yaml holds the settings
`fold-slow`. They are for a second study of a model; the first has its settings in the
model file itself.
"""
const SETTINGS_ENDING = ".settings.yaml"

# Endings that files of Forca had for a while: still read, but no file is written with them
const OLD_MODEL_ENDING = ".model.yaml"
const OLD_SETTINGS_ENDING = ".settings.toml"

"Whether `word` of a command line is the name of a model or settings file, by its ending."
names_a_file(word::AbstractString) = endswith(word, ".yaml") || endswith(word, ".toml")

"""
    short_name(file)

What a model or settings file is called on the command line and in the names of its
results: `fold` for fold.yaml, `fold-slow` for fold-slow.settings.yaml, and `old` for
old.toml.
"""
function short_name(file::AbstractString)
    name = basename(file)
    for ending in (SETTINGS_ENDING, OLD_MODEL_ENDING, OLD_SETTINGS_ENDING)
        endswith(name, ending) && return String(chopsuffix(name, ending))
    end
    return splitext(name)[1]
end

_is_bank(file::AbstractString) = startswith(basename(file), "bank")

function _is_settings_file(file::AbstractString)
    return endswith(file, SETTINGS_ENDING) || endswith(file, OLD_SETTINGS_ENDING)
end

"Whether `file` is a model file: YAML with equations."
function is_model_file(file::AbstractString)
    endswith(file, ".yaml") && !_is_settings_file(file) && isfile(file) || return false
    return any(startswith("equations:"), eachline(file))
end

# The files in a subfolder of `folder`: models/ or params/, where projects made for
# Forca 0.1 keep them
function _in_old_subfolder(folder::AbstractString, name::AbstractString)
    subfolder = joinpath(folder, name)
    return isdir(subfolder) ? readdir(subfolder; join=true) : String[]
end

function _models_in(folders)
    return [
        short_name(f) => f for folder in folders for f in [
            filter(is_model_file, readdir(folder; join=true))
            filter(endswith(".yaml"), _in_old_subfolder(folder, "models"))
        ]
    ]
end

# The files with settings: settings files, then the models whose name no settings file has
function _settings_in(folders)
    settings = [
        short_name(f) => f for folder in folders for f in [
            filter(_is_settings_file, readdir(folder; join=true))
            filter(names_a_file, _in_old_subfolder(folder, "params"))
        ] if !_is_bank(f)
    ]
    taken = Set(first.(settings))
    append!(settings, filter(((name, _),) -> !(name in taken), _models_in(folders)))
    # by folder, in the order of `folders`
    place(f) = findfirst(folder -> startswith(f, joinpath(folder, "")), folders)
    return sort!(settings; by=((_, f),) -> something(place(f), 0))
end

"""
The model files found by name, as `name => path`: those of your projects, then the
examples.
"""
model_files() = _models_in([project_dirs(); example_dirs()])

"""
The files with settings found by name, as `name => path`: params/default.settings.yaml,
those of your projects, then the examples. A model file counts as one: it can hold
settings, and a model without any can still be checked and simulated.
"""
function param_files()
    general = filter(names_a_file, readdir(joinpath(ROOT, "params"); join=true))
    return [
        short_name.(general) .=> general
        _settings_in(project_dirs())
        _settings_in(example_dirs())
    ]
end

"""
    moved_file(path)

`path`, or where that file is now if it is one that comes with Forca and had that path in an
earlier version: in examples/models, examples/params or projects/example-NAME, or with
another ending. Such paths are in the saved settings of old runs, in parameter sets and in
the state of `forca use`.
"""
function moved_file(path::AbstractString)::String
    isfile(path) && return path
    full = normpath(abspath(path))
    startswith(full, joinpath(ROOT, "")) || return path
    parts = splitpath(relpath(full, ROOT))
    parts == ["params", "default.toml"] && return DEFAULT_SETTINGS
    folders = if parts[1] == "projects" && startswith(get(parts, 2, ""), "example-")
        [joinpath(ROOT, "examples", chopprefix(parts[2], "example-"))]
    elseif parts[1] == "examples" && get(parts, 2, "") in ("models", "params")
        example_dirs()
    elseif parts[1] == "examples" && length(parts) == 3
        [dirname(full)]
    else
        return path
    end
    filter!(isdir, folders)
    settings = _is_settings_file(full) || endswith(full, ".toml")
    name = short_name(full)
    name = get(OLD_PARAM_FILES, name, name)
    for (now, file) in (settings ? _settings_in(folders) : _models_in(folders))
        now == name && return file
    end
    return path
end

"""
    old_folders(folder)

Where the files of `folder` were in earlier versions of Forca, the latest first. Your own
sets (bank.local.yaml), which are not in git, may still be there.
"""
function old_folders(folder::AbstractString)
    old = [joinpath(folder, "params")]
    if dirname(folder) == joinpath(ROOT, "examples")
        project = joinpath(ROOT, "projects", "example-" * basename(folder))
        append!(empty!(old), [project, joinpath(project, "params")])
    end
    return old
end

"""
Path of a file with settings given as a path, or by the name of one of [`param_files`](@ref);
`nothing` if there is none.
"""
function find_params(name::AbstractString)
    path = moved_file(expanduser(name)::AbstractString)
    isfile(path) && names_a_file(path) && return abspath(path)
    if names_a_file(name) && !occursin('/', name)
        name = short_name(name)
    end
    name = get(OLD_PARAM_FILES, name, name)
    for (nm, f) in param_files()
        name == nm && return f
    end
    return nothing
end

function need_params(name::AbstractString)
    path = find_params(name)
    isnothing(path) || return path
    names = first.(param_files())
    return usage_error(
        "No settings file \"$name\".",
        suggest(name, names),
        "\n`forca use` lists the files that come with Forca; for your own, give the path to a .yaml file.",
    )
end

"""
    results_root(params)

Where results of settings file `params` go, whatever folder the command
runs in: `results/` in the Forca folder for the files in it (as the make
commands do from there) and in a project of `FORCA_PROJECTS`, else `results/` next to the
settings file. The environment variable `FORCA_RESULTS` names another folder than the one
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
