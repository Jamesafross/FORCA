# cli.jl
# The `forca` command (bin/forca → scripts/forca.jl): turns short arguments
#
#   forca sim turing:1 --2d --gif --t-end 3000
#
# into what `Forca.main` takes (command, mode, parameter file, overrides).
# Only the standard library is used here, so scripts/forca_args.jl can load
# this file alone: help, `forca use` and mistakes answer at once, before Forca
# and its packages are loaded.

"""
    Forca.CLI

The arguments, help and remembered parameter file of the `forca` command.
"""
module CLI

# quicker to interpret this module than to compile it: nothing here runs for long
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using TOML

const ROOT = dirname(dirname(@__DIR__))      # the Forca folder
# bin/forca passes these on to make
const MAKE_TARGETS = ("setup", "test", "docs", "app-setup", "app")

"A mistake in the arguments: printed without a stack trace."
struct UsageError <: Exception
    msg::String
end
Base.showerror(io::IO, e::UsageError) = print(io, e.msg)
usage_error(msg...) = throw(UsageError(string(msg...)))

# --------------------------------------------------------------------------
# Commands, and the parameter-file sections whose settings are their options.
# A setting in two sections of a mode belongs to the first one.

"""
    ModeSpec(summary, sections; set = "")

One mode of a command: `sections` are the parameter-file sections it reads,
whose settings become `--options`, and `set` is the setting that a
parameter set such as `turing:1` or `bank:name` goes to ("" = takes none).
"""
struct ModeSpec
    summary::String
    sections::Vector{String}
    set::String
end
ModeSpec(summary, sections; set="") = ModeSpec(summary, sections, set)

const FIELD_SIM = ["simulate_field", "field", "steady_states"]

"""
`command => (summary, default mode, mode => ModeSpec)`, the modes in the order they are
listed.
"""
const COMMANDS = [
    "check" => (
        "steady states and their stability (instant)",
        "",
        ["" => ModeSpec("", ["steady_states", "field"])],
    ),
    "continue" => (
        "follow steady states, and what branches off them",
        "steady-state",
        [
            "steady-state" => ModeSpec(
                "automatic bifurcation diagram of the point model, in one or two parameters",
                ["continuation", "diagram", "steady_states", "space"];
                set="continuation.set",
            ),
            "pattern" => ModeSpec(
                "the static pattern from a Turing onset, round its folds, with its stability",
                ["continuation", "field", "steady_states"];
                set="continuation.set",
            ),
            "cycle" => ModeSpec(
                "the limit cycle from every bulk Hopf point",
                ["continuation", "field", "steady_states"];
                set="continuation.set",
            ),
            "wave" => ModeSpec(
                "the travelling wave from a Turing–Hopf onset, or from the set: shape, speed and stability, round its folds (ring only)",
                ["continuation", "field", "steady_states"];
                set="continuation.set",
            ),
            "all" => ModeSpec(
                "name every bifurcation along one parameter (T1, H1, F1, …) and follow all that can be",
                ["continuation", "field", "steady_states"];
                set="continuation.set",
            ),
            "two-par" => ModeSpec(
                "two parameters: Turing, Hopf, Turing–Hopf and fold curves of the uniform state, and where they meet (--vary a,b)",
                ["continuation", "field", "steady_states"];
                set="continuation.set",
            ),
        ],
    ),
    "diagram" => (
        "redraw the diagram of the last continue",
        "",
        ["" => ModeSpec("", ["diagram", "continuation"]; set="continuation.set")],
    ),     # the continue options too: they name the folder of its results
    "field" => (
        "field instabilities (Hopf / Turing / Turing–Hopf) and onset map",
        "",
        ["" => ModeSpec("", ["field", "field_scan", "continuation", "steady_states"])],
    ),
    "onset" => (
        "exact bifurcations around one parameter set",
        "",
        ["" => ModeSpec("", ["onset", "field", "steady_states"]; set="onset.set")],
    ),
    "sim" => (
        "time simulation",
        "mass",
        [
            "mass" =>
                ModeSpec("point-model time series", ["simulate", "steady_states"]),
            "field" => ModeSpec(
                "neural field on a ring, or on a sheet with --2d (chosen for you when you give a set)",
                FIELD_SIM;
                set="simulate_field.set",
            ),
            "replot" => ModeSpec(
                "redraw a finished field simulation; `forca replot` alone redraws the last one",
                FIELD_SIM;
                set="simulate_field.set",
            ),
            "compare" => ModeSpec(
                "one set at a few values of a parameter, side by side: forca compare turing:1 --vary a --values 1,2,3 (or --vary a,b --factors 0.5,1,1.5, one at a time)",
                ["compare", FIELD_SIM...];
                set="simulate_field.set",
            ),
            "space" => ModeSpec(
                "PDE model on its grid",
                ["simulate", "simulate_space", "space", "steady_states"],
            ),
        ],
    ),
    "explore" => (
        "search parameter space",
        "sample",
        [
            "sample" => ModeSpec(
                "random parameter sets, labelled by regime",
                ["sample", "field", "steady_states"],
            ),
            "regroup" => ModeSpec(
                "rebuild sets_by_regime.toml from the last sample with another --keep",
                ["sample"],
            ),
            "static" => ModeSpec(
                "simulate the turing sets of the last 2D search on a sheet; save those that stand still as static:1, static:2, …",
                ["sample", "simulate_field", "field", "steady_states"],
            ),
            "simulate" => ModeSpec(
                "simulate random sets and classify how each run ends",
                ["sim_sample", "simulate_field", "field", "steady_states"],
            ),
            "sweep" => ModeSpec(
                "bifurcation diagrams over a third parameter",
                ["sweep", "continuation", "steady_states"],
            ),
            "sensitivity" => ModeSpec(
                "how far each parameter moves each bifurcation",
                ["sensitivity", "continuation", "field", "steady_states"],
            ),
        ],
    ),
    "pipeline" => (
        "select → events → simulate just past each bifurcation",
        "all",
        [
            m => ModeSpec(
                s,
                [
                    "pipeline",
                    "sample",
                    "continuation",
                    "simulate_field",
                    "field",
                    "simulate",
                    "steady_states",
                ],
            ) for (m, s) in (
                "all" => "all three stages",
                "select" => "sample and save interesting sets",
                "events" => "steady states and bifurcations near the parameter file",
                "simpast" => "simulate just past each bifurcation",
            )
        ],
    ),
    "bank" => (
        "named parameter sets worth keeping",
        "list",
        [
            "list" => ModeSpec("list them", ["bank"]),
            "add" => ModeSpec(
                "save one: forca bank add NAME [turing:1] [--note \"…\"]",
                ["bank", "field"];
                set="bank.from",
            ),
            "import" => ModeSpec(
                "copy the sets of another bank file into yours: forca bank import FILE",
                ["bank"],
            ),
        ],
    ),
    "models" =>
        ("list the models that come with Forca", "", ["" => ModeSpec("", String[])]),
]

"Modes that also work as a command of their own: `forca replot` is `forca sim replot`."
const SHORTCUTS = Dict(
    "replot" => "sim",
    "compare" => "sim",
    "sample" => "explore",
    "regroup" => "explore",
    "sweep" => "explore",
    "sensitivity" => "explore",
)

"Commands that are gone, and what does their work now."
const REMOVED = Dict(
    "hysteresis" => "forca continue pattern",
    "regions" => "forca continue two-par --vary a,b",
)

function command_spec(cmd)
    return (
        i=findfirst(c -> first(c) == cmd, COMMANDS);
        isnothing(i) ? nothing : last(COMMANDS[i])
    )
end
mode_spec(cmd, mode) = last(only(filter(m -> first(m) == mode, command_spec(cmd)[3])))
mode_names(cmd) = [first(m) for m in command_spec(cmd)[3]]

# --------------------------------------------------------------------------
# Settings: read from params/default.toml, where each is documented by a
# comment, plus the ones that file leaves out.

"""
A setting of a section: name, comment, whether it is on/off or a list, and its value in
params/default.toml.
"""
struct Setting
    name::String
    comment::String
    switch::Bool
    list::Bool
    value::String
end
Setting(name, comment, switch, list) = Setting(name, comment, switch, list, "")

const EXTRA_SETTINGS = Dict(
    "onset" => [
        Setting(
            "vary",
            "parameter(s) to move, one at a time: a or a,b (default: every sampled parameter)",
            false,
            false,
        ),
        Setting("range", "lo,hi: range to move them over", false, true),
        Setting("n_steps", "steps across the range", false, false),
        Setting("which_state", "number of the steady state to follow", false, false),
        Setting("show", "how many to print", false, false),
        Setting("set", "", false, false),
    ],
    "bank" => [
        Setting("name", "name of the set", false, false),
        Setting("note", "a note to save with it", false, false),
        Setting("replace", "overwrite a set of that name", true, false),
        Setting(
            "file",
            "your bank (default: bank.local.toml next to the parameter file)",
            false,
            false,
        ),
        Setting(
            "shared",
            "the bank of examples, never written (default: bank.toml)",
            false,
            false,
        ),
        Setting("import", "", false, false),
        Setting("from", "", false, false),
    ],
    "simulate_field" => [
        Setting("which_state", "number of the steady state to start from", false, false),
        Setting("save_from", "save only from this time on", false, false),
        Setting(
            "directions",
            "sheets: how the conduction delays are computed: auto, or a number of wave directions",
            false,
            false,
        ),
        Setting("reltol", "sheets: relative tolerance of the solver", false, false),
        Setting(
            "delays",
            "sheets: history (stores the past, exact kernel), waves (faster) or auto",
            false,
            false,
        ),
        Setting("sets_file", "sets_by_regime.toml to take the set from", false, false),
    ],
    "continuation" => [
        Setting(
            "vary",
            "the parameter to move (default: param1); two-par and --line: a,b",
            false,
            false,
        ),
        Setting("range", "lo,hi: range to move it over (default: range1)", false, true),
        Setting(
            "line",
            "a1,b1,a2,b2: pattern, cycle, wave, all: move two parameters together (--vary a,b) along the straight line between these points",
            false,
            true,
        ),
        Setting(
            "from",
            "pattern, cycle, wave, all: continue only from these points, e.g. T1 or H1,T2; wave: or from \"set\", a wave simulated there",
            false,
            false,
        ),
        Setting(
            "both",
            "two-par: curves on a line (1D) and on a sheet (2D), side by side",
            true,
            false,
        ),
        Setting(
            "patterns",
            "two-par: also the fold curves of the static patterns (the far edge of bistability; --no-patterns leaves them out)",
            true,
            false,
        ),
        Setting(
            "curve_step",
            "two-par: largest step along a curve, as a fraction of the box (default 0.02)",
            false,
            false,
        ),
        Setting(
            "max_points",
            "two-par: most points of a curve in each direction (default 500)",
            false,
            false,
        ),
        Setting(
            "k",
            "pattern, wave: its wavenumber (default: the critical one)",
            false,
            false,
        ),
        Setting(
            "n_wavelengths",
            "pattern, wave: wavelengths on the ring or sheet used to test stability (default 6)",
            false,
            false,
        ),
        Setting(
            "n_harmonics",
            "patterns and waves: cosines to start with (default 16, more if needed)",
            false,
            false,
        ),
        Setting("max_harmonics", "wave: most harmonics (default 200)", false, false),
        Setting(
            "max_steps_pattern",
            "patterns and waves: steps along a branch (default 400)",
            false,
            false,
        ),
        Setting("which_state", "number of the steady state of the set", false, false),
        Setting("set", "", false, false),
        Setting(
            "dsmax",
            "largest step (raise it if the parameter spans tens of units)",
            false,
            false,
        ),
        Setting("dsmax_po", "the same for periodic orbits", false, false),
        Setting(
            "period_doublings",
            "how many period doublings in a row to follow (default 3; 0: only mark them)",
            false,
            false,
        ),
        Setting("ds", "first step", false, false),
        Setting(
            "switch_at_codim2",
            "follow the curves that start at BT / ZH / HH points",
            true,
            false,
        ),
        Setting("po_mesh", "intervals,degree of the periodic-orbit mesh", false, true),
        Setting("verbosity", "0 to 3: how much BifurcationKit prints", false, false),
    ],
    "diagram" => [
        Setting("xlims2", "lo,hi: axis limits of the two-parameter panel", false, true),
        Setting("ylims2", "", false, true),
    ],
    "steady_states" =>
        [Setting("max_iter", "", false, false), Setting("tol", "", false, false)],
    "simulate" => [
        Setting("mode", "PDE models: the mode to perturb", false, false),
        Setting("seed", "for --perturb random", false, false),
        Setting(
            "lyapunov",
            "also measure the largest Lyapunov exponent (positive: chaos)",
            true,
            false,
        ),
    ],
    "simulate_space" => [
        Setting("t_start", "time at the start of the run", false, false),
        Setting("gif", "also write an animation, pattern.gif", true, false),
        Setting("gif_frames", "", false, false),
        Setting("gif_fps", "frames a second", false, false),
        Setting("show", "a,b: variables to draw", false, true),
        Setting("colors", "reds,greys: a colour gradient for each of them", false, true),
    ],
    "sample" =>
        [Setting("file", "samples.csv to regroup (default: the newest)", false, false)],
    "sweep" => [
        Setting("range", "lo,hi: instead of values, with n", false, true),
        Setting("n", "", false, false),
    ],
    "space" => [
        Setting("points", "grid points", false, false),
        Setting("boundary", "boundary condition", false, false),
        Setting("dimensions", "1 (a line) or 2 (a square)", false, false),
        Setting("max_patterns", "", false, false),
        Setting("max_steps_pattern", "", false, false),
        Setting("ds_pattern", "", false, false),
    ],
)

"""
    read_settings(file)

`section => [Setting…]` of a parameter file, from its `key = value  # comment`
lines, commented-out ones (`# key = value`) included.
"""
function read_settings(file)
    out = Dict{String,Vector{Setting}}()
    section = ""
    for line in eachline(file)
        s = match(r"^\[([\w.]+)\]", line)
        if !isnothing(s)
            section = String(s[1])
            continue
        end
        kv = match(
            r"^(?:#\s*)?([a-z]\w*)\s*=\s*(\[[^\]]*\]|\"[^\"]*\"|[^#\s]+)\s*(?:#\s*(.*))?$",
            line,
        )
        isnothing(kv) && continue
        list = get!(out, section, Setting[])
        any(x -> x.name == kv[1], list) && continue
        push!(
            list,
            Setting(
                kv[1],
                something(kv[3], ""),
                kv[2] in ("true", "false"),
                startswith(kv[2], "["),
                startswith(line, "#") ? "" : replace(kv[2], '"' => ""),
            ),
        )
    end
    return out
end

"Every known setting by section: params/default.toml and `EXTRA_SETTINGS`."
function known_settings()
    all = read_settings(joinpath(ROOT, "params", "default.toml"))
    for (section, extra) in EXTRA_SETTINGS
        list = get!(all, section, Setting[])
        names = Set(s.name for s in list)
        append!(list, filter(s -> !(s.name in names), extra))
    end
    return all
end

# (section, Setting) of option `name` for a mode, or nothing. Any kernel_<input> is a field
# setting.
function find_setting(settings, spec::ModeSpec, name)
    for section in spec.sections, s in get(settings, section, Setting[])
        s.name == name && return (section, s)
    end
    if startswith(name, "kernel_") && "field" in spec.sections
        return ("field", Setting(name, "", false, false))
    end
    return nothing
end

# --------------------------------------------------------------------------
# What `forca` remembers between runs

"""
File with the remembered parameter file and last field simulation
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

# --------------------------------------------------------------------------
# Arguments

"""
    Run

A parsed command line: what `Forca.main` needs, and `replayed` = the
arguments were taken from the last field simulation.
"""
Base.@kwdef struct Run
    command::String
    mode::String = ""
    params::String = ""
    overrides::Vector{String} = String[]
    results::String = ""
    debug::Bool = false
    replayed::Bool = false
end

const PLOT_ONLY = (
    "simulate_field.t_plot",
    "simulate_field.gif",
    "simulate_field.gif_frames",
    "simulate_field.gif_fps",
    "simulate_field.show",
)
is_plot_only(override) = first(split(override, '=')) in PLOT_ONLY

is_set(arg) = occursin(r"^(bank:[\w.-]+|[A-Za-z_][\w+-]*:\d+)$", arg)
flag_name(s) = replace(s, '-' => '_')
option_name(s) = "--" * replace(s, '_' => '-')

const MAKE_WORDS = Dict(
    "PARAMS" => "--params FILE, or once and for all: forca use FILE",
    "MODEL" => "--model NAME",
    "MODE" => "the mode itself, as in forca sim field",
    "STAGE" => "the stage itself, as in forca pipeline events",
    "SET" => "name=value for a model parameter and --option value for a setting",
    "FROM" => "the set itself, as in forca onset turing:1",
    "VARY" => "--vary NAME",
    "NAME" => "the name itself, as in forca bank add NAME",
    "NOTE" => "--note \"…\"",
    "FILE" => "the file itself, as in forca bank import FILE",
    "THREADS" => "--threads N",
)

# The options every command has. `--threads` is read by bin/forca, which starts Julia.
const COMMON = Dict(
    "p" => "params",
    "params" => "params",
    "m" => "model",
    "model" => "model",
    "o" => "results",
    "results" => "results",
    "threads" => "threads",
)

"""
    parse_args(args; state = load_state())

Turn the arguments of `forca <command> …` into a [`Run`](@ref). In any order:

- the mode (`field`), a parameter set (`turing:1`, `bank:name`), a parameter
  file (path or name)
- `name=value`: a model parameter; `section.key=value`: any setting
- `--option value` / `--option=value`: a setting of this command;
  on/off settings are `--option` and `--no-option`; `--2d` = field.dimension 2
"""
function parse_args(args; state=load_state())
    args = collect(String, args)
    cmd = popfirst!(args)
    if haskey(SHORTCUTS, cmd)
        pushfirst!(args, cmd)
        cmd = SHORTCUTS[cmd]
    end
    spec = command_spec(cmd)
    haskey(REMOVED, cmd) && usage_error("forca $cmd is now  $(REMOVED[cmd])")
    isnothing(spec) && usage_error(
        "Unknown command \"$cmd\".",
        suggest(
            cmd,
            vcat(first.(COMMANDS), collect(keys(SHORTCUTS)), ["use", MAKE_TARGETS...]),
        ),
        " `forca help` lists the commands.",
    )
    _, default, _ = spec
    modes = mode_names(cmd)
    mode = !isempty(args) && args[1] != "" && args[1] in modes ? popfirst!(args) : nothing

    settings = known_settings()
    # an option may belong to several modes; which mode is meant is only known at the end
    candidates = isnothing(mode) ? (cmd == "sim" ? [default, "field"] : [default]) : [mode]
    specs = [mode_spec(cmd, md) for md in candidates]
    fits = trues(length(specs))
    options = Tuple{String,Any}[]               # name => value (true/false for a switch)
    raw, common, words, set = String[], Dict{String,String}(), String[], ""
    debug = false

    while !isempty(args)
        a = popfirst!(args)
        if a in ("--2d", "--1d")
            push!(options, ("dimension", string(a[3])))
        elseif a == "--debug"
            debug = true
        elseif startswith(a, "-") && length(a) > 1
            body = lstrip(a, '-')
            name, value = if occursin('=', body)
                String.(split(body, '='; limit=2))
            else
                (String(body), nothing)
            end
            function take_value()
                isnothing(value) || return value
                (isempty(args) || startswith(args[1], "--")) &&
                    usage_error("$a needs a value, e.g. $a VALUE.")
                return popfirst!(args)
            end
            if haskey(COMMON, name)
                common[COMMON[name]] = take_value()
            elseif occursin('.', name)
                push!(raw, flag_name(name) * "=" * take_value())
            else
                key = flag_name(name)
                off = startswith(key, "no_") ? key[4:end] : ""
                found = [find_setting(settings, s, key) for s in specs]
                found_off = [
                    isempty(off) ? nothing : find_setting(settings, s, off) for s in specs
                ]
                hit = findfirst(!isnothing, found)
                if !isnothing(hit)
                    switch = found[hit][2].switch
                    push!(options, (key, switch ? something(value, "true") : take_value()))
                elseif any(f -> !isnothing(f) && f[2].switch, found_off)
                    push!(options, (off, "false"))
                else
                    known = unique(
                        s.name for sp in specs for sec in sp.sections for
                        s in get(settings, sec, Setting[])
                    )
                    usage_error(
                        "forca $cmd has no option $a.",
                        suggest(
                            replace(key, '_' => '-'),
                            replace.(known, '_' => '-');
                            prefix="--",
                        ),
                        " `forca $cmd --help` lists its options.",
                    )
                end
            end
        elseif occursin('=', a)
            key = first(split(a, '='))
            haskey(MAKE_WORDS, key) &&
                usage_error("$key=… is for make. With forca, write $(MAKE_WORDS[key]).")
            push!(raw, a)
        elseif is_set(a)
            isempty(set) || usage_error("Two parameter sets given: $set and $a.")
            set = a
        else
            push!(words, a)
        end
    end

    # which mode: the first one that has every option, and takes a set if one is given
    for (i, s) in enumerate(specs)
        fits[i] =
            (isempty(set) || !isempty(s.set)) &&
            all(o -> !isnothing(find_setting(settings, s, o[1])), options)
    end
    i = findfirst(fits)
    if isnothing(i)
        isempty(set) ||
            all(s -> isempty(s.set), specs) ||
            usage_error(
                "These options do not go together: $(join(option_name.(first.(options)), ", ")).",
            )
        isempty(set) || usage_error(
            "forca $(strip("$cmd $(something(mode, ""))")) does not take a parameter set ($set). These do: forca sim, forca continue, forca onset, forca bank add.",
        )
        missing_opt = first(
            o for
            o in options if any(s -> isnothing(find_setting(settings, s, o[1])), specs)
        )
        usage_error(
            "forca $(strip("$cmd $(something(mode, default))")) has no option $(option_name(missing_opt[1])).",
        )
    end
    mode, spec = candidates[i], specs[i]

    overrides = copy(raw)
    for (key, value) in options
        section, s = find_setting(settings, spec, key)
        # a list may be given as a,b
        always_list = section in ("sample", "sim_sample", "pipeline", "compare")
        if s.list && !startswith(value, "[") && (occursin(',', value) || always_list)
            value = "[$value]"
        end
        push!(overrides, "$section.$key=$value")
    end
    isempty(set) || push!(overrides, "$(spec.set)=$set")

    # words left over: the name for `bank add`, the file for `bank import`, then a parameter
    # file
    if cmd == "bank" && mode == "add" && !any(startswith("bank.name="), overrides)
        isempty(words) && usage_error(
            "Give the set a name: forca bank add NAME [turing:1] [--note \"…\"]"
        )
        push!(overrides, "bank.name=" * popfirst!(words))
    end
    if cmd == "bank" && mode == "import" && !any(startswith("bank.import="), overrides)
        isempty(words) &&
            usage_error("Give the bank file to copy from: forca bank import FILE")
        push!(overrides, "bank.import=" * abspath(expanduser(popfirst!(words))))
    end
    for w in words
        path = find_params(w)
        if isnothing(path)
            endswith(w, ".toml") && need_params(w)
            usage_error(
                "\"$w\" is not a mode of forca $cmd or a parameter file.",
                suggest(w, vcat(filter(!isempty, modes), first.(param_files()))),
                " `forca $cmd --help` shows what it takes.",
            )
        end
        haskey(common, "params") &&
            usage_error("Two parameter files given: $(common["params"]) and $w.")
        common["params"] = path
    end
    if haskey(common, "model")
        model = expanduser(common["model"])
        push!(overrides, "model=" * (isfile(model) ? abspath(model) : model))
    end

    # `forca replot` with nothing but plot options: the last field simulation
    last_sim = get(state, "last_field_simulation", nothing)
    if mode == "replot" &&
        isempty(common) &&
        all(is_plot_only, overrides) &&
        !isnothing(last_sim)
        return Run(;
            command=cmd,
            mode,
            params=last_sim["params"],
            results=last_sim["results"],
            debug,
            replayed=true,
            overrides=normalise(
                vcat(filter(!is_plot_only, String.(last_sim["overrides"])), overrides)
            ),
        )
    end

    params =
        haskey(common, "params") ? need_params(common["params"]) : current_params(state)
    results = if haskey(common, "results")
        abspath(expanduser(common["results"]))
    else
        results_root(params)
    end
    return Run(; command=cmd, mode, params, overrides=normalise(overrides), results, debug)
end

# One override per key (the last one given), in name order, so the results
# folder does not depend on the order the options were typed in.
function normalise(overrides)
    values = Dict{String,String}()
    for o in overrides
        key, value = split(o, '='; limit=2)
        values[replace(key, r"^parameters\." => "")] = value
    end
    return ["$k=$(values[k])" for k in sort!(collect(keys(values)))]
end

"""
The parameter file used when none is given: the one of `forca use`, else
params/default.toml.
"""
function current_params(state=load_state())
    path = get(state, "params", joinpath(ROOT, "params", "default.toml"))
    isfile(path) || usage_error(
        "The remembered parameter file is gone: $path\nChoose another with  forca use FILE",
    )
    return path
end

"Write a [`Run`](@ref) to a file, for the Julia process that does the work."
function save_run(file, r::Run)
    return open(
        io -> TOML.print(io, Dict(String(f) => getfield(r, f) for f in fieldnames(Run))),
        file,
        "w",
    )
end

"Read a file of [`save_run`](@ref)."
load_run(file) = Run(; (Symbol(k) => v for (k, v) in TOML.parsefile(file))...)

"The arguments for `Forca.main`."
main_args(r::Run) = filter(!isempty, [r.command, r.mode, r.params, r.overrides...])

"Remember a finished field simulation for `forca replot`."
function remember!(r::Run; file=state_file())
    r.command == "sim" && r.mode == "field" || return nothing
    state = load_state(file)
    state["last_field_simulation"] = Dict(
        "params" => r.params, "overrides" => r.overrides, "results" => r.results
    )
    save_state(state, file)
    return nothing
end

# --------------------------------------------------------------------------
# forca use

"""
    use(args; io = stdout, file = state_file())

`forca use FILE`: remember the parameter file for the next commands.
`forca use`: show it, and the files that come with Forca.
"""
function use(args; io=stdout, file=state_file())
    state = load_state(file)
    length(args) <= 1 || usage_error("forca use takes one parameter file.")
    if isempty(args)
        current = get(state, "params", joinpath(ROOT, "params", "default.toml"))
        println(io, "Parameter file: ", current, isfile(current) ? "" : "  (gone!)")
        println(io, "\nChange it with  forca use NAME  (or a path to your own .toml file):")
        folder = ""
        for (name, path) in param_files()
            dirname(path) == folder || println(io, "  ", relpath(dirname(path), ROOT), ":")
            folder = dirname(path)
            println(io, "    ", name)
        end
        return nothing
    end
    path = need_params(args[1])
    state["params"] = path
    save_state(state, file)
    return println(io, "Parameter file: ", path, "\nResults go to:  ", results_root(path))
end

# --------------------------------------------------------------------------
# Help

const EXAMPLES = """
Examples:
  forca use neural-field-turing           use this parameter file from now on
  forca check                             its steady states
  forca continue morris-lecar             another parameter file, just this once
  forca explore --n 2000                  sample parameter space
  forca explore --2d --static             the same on a sheet, and simulate which Turing sets stay static
  forca sim turing:1 --2d --gif           simulate the first Turing set found, on a sheet
  forca replot --t-plot 500               redraw that run, last 500 time units
  forca compare turing:1 --vary etaI --values 0,0.4,0.8 --gif   the same set at three values, side by side
  forca compare turing:1 --vary etaI,etaE,c --2d --gif           several parameters, one at a time: a GIF for each
  forca continue all turing:1 --vary etaE   every bifurcation named, and all branches from them in one diagram
  forca continue wave turing_hopf:1 --vary etaE   the travelling wave and its speed
  forca onset turing:1 --vary etaI        the exact bifurcation next to it
  forca continue two-par turing:1 --vary etaE,sigmaIE --both   two parameters: a shaded map of what is stable, 1D and 2D
  forca bank add stripes turing:1         keep it under a name (then: forca sim bank:stripes)"""

"`forca help`: every command."
function print_help(io=stdout)
    println(
        io,
        "forca <command> [mode] [set] [parameter file] [name=value …] [--option value …]\n",
    )
    println(
        io,
        "  ",
        rpad("use [FILE]", 13),
        "choose the parameter file for the next commands; alone: show it",
    )
    for (cmd, (summary, _, modes)) in COMMANDS
        println(
            io,
            "  ",
            rpad(cmd, 13),
            summary,
            length(modes) > 1 ? ": " * join(first.(modes), " | ") : "",
        )
    end
    println(io, "\n  setup, app-setup, app, test, docs   as make setup, make app, …\n")
    println(io, EXAMPLES)
    return println(io, "\n`forca <command> --help` lists the options of a command.")
end

"`forca <command> --help`: its modes and options."
function print_help(cmd::AbstractString, mode=nothing; io=stdout)
    if haskey(SHORTCUTS, cmd)
        cmd, mode = SHORTCUTS[cmd], cmd
    end
    if cmd == "use"
        println(
            io,
            "forca use [FILE]\n\nRemember FILE (a path, or the name of a file that comes with Forca) as the\nparameter file of the next commands. Without FILE: show it and list the names.",
        )
        return nothing
    end
    spec = command_spec(cmd)
    isnothing(spec) && return print_help(io)
    summary, default, modes = spec
    several = length(modes) > 1
    takes_set = any(m -> !isempty(last(m).set), modes)
    println(
        io,
        "forca ",
        cmd,
        several ? " [mode]" : "",
        takes_set ? " [set]" : "",
        " [parameter file] [name=value …] [--option value …]\n\n",
        summary,
    )
    if several
        println(io, "\nModes:")
        for (md, s) in modes
            println(io, "  ", rpad(md * (md == default ? " (default)" : ""), 24), s.summary)
        end
    end
    takes_set && println(
        io,
        "\nSet: turing:1 (label:number, from `forca explore`) or bank:NAME (from `forca bank`)",
    )
    println(io, "\nname=value changes a model parameter for this run, e.g. b=2.5")
    settings = known_settings()
    shown = isnothing(mode) ? modes : filter(m -> first(m) == mode, modes)
    # every stage has the same options
    if cmd == "pipeline"
        shown = shown[1:1]
    end
    for (md, s) in shown
        isempty(s.sections) && continue
        println(io, "\nOptions", several && cmd != "pipeline" ? " of $cmd $md" : "", ":")
        seen = Set{String}()
        "field" in s.sections &&
            md != "replot" &&
            println(io, "  --2d, --1d              the field on a sheet, or on a line")
        # the mode's own section in full; the names of the rest
        own, others = first(s.sections), s.sections[2:end]
        for x in get(settings, own, Setting[])
            push!(seen, x.name)
            x.name in ("set", "from", "import") && continue       # given as turing:1
            own == "bank" && md != "add" && !(x.name in ("file", "shared")) && continue
            md == "replot" && !("$own.$(x.name)" in PLOT_ONLY) && continue
            println(
                io,
                "  ",
                rstrip(
                    rpad(option_name(x.name), 24) *
                    (isempty(x.value) ? "" : "[$(x.value)] ") *
                    forca_message(x.comment),
                ),
            )
        end
        md == "replot" && (
            println(
                io,
                "  and the options the run was made with, unless it was the last one",
            );
            continue
        )
        rest = String[]
        for section in others, x in get(settings, section, Setting[])
            if !(x.name in seen)
                push!(seen, x.name)
                push!(rest, option_name(x.name))
            end
        end
        isempty(rest) || println(io, "  also: ", join(rest, " "))
    end
    println(io, "\nEvery command:")
    println(
        io,
        "  -p, --params FILE       parameter file for this run (default: the one of `forca use`)",
    )
    println(io, "  -m, --model NAME        another model")
    println(io, "  -o, --results FOLDER    where to save results")
    println(io, "  --threads N             Julia threads (default: all)")
    println(io, "  --section.key value     any other setting of the parameter file")
    println(io, "  --debug                 full error messages")
    return println(
        io,
        "\nAn on/off option is --gif or --no-gif; a list is a,b. [value]: the one in params/default.toml,\nwhich documents every setting; your own parameter file may have another.",
    )
end

# --------------------------------------------------------------------------
# Errors of Forca

"An error message of Forca, with the make commands it mentions written as forca commands."
function forca_message(msg)
    msg = replace(msg, r"\bmake ([a-z]+) (?:MODE|STAGE)=([\w-]+)" => s"forca \1 \2")
    return replace(
        msg,
        r"\bmake (setup|check|continue|diagram|field|onset|sim|explore|pipeline|bank|models)\b" =>
            s"forca \1",
        " NAME=…" => " NAME",
        " FILE=" => " ",
        " (same PARAMS and SET)" => " with the same options",
        "with the same PARAMS / SET" => "with the same options",
        "with the same PARAMS and SET" => "with the same options",
        "with the same PARAMS" => "with the same parameter file",
    )
end

"For a name=value that is not a model parameter but is a setting: how to write it."
function setting_hint(r::Run)
    settings = known_settings()
    hints = String[]
    for o in r.overrides
        key, value = split(o, '='; limit=2)
        occursin('.', key) ||
            key == "model" ||
            isnothing(find_setting(settings, mode_spec(r.command, r.mode), key)) ||
            push!(hints, "$(option_name(key)) $value")
    end
    return if isempty(hints)
        ""
    else
        "\nTo change a setting rather than a model parameter, write " * join(hints, " ")
    end
end

end # module CLI
