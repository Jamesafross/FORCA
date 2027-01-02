# arguments.jl
# Turn the words after `forca` into a Run.

"""
    Run

A parsed command line: what `Forca.main` needs, and `replayed` = the
arguments were taken from the last simulation in space.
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
    "simulate_space.t_plot",
    "simulate_space.gif",
    "simulate_space.gif_frames",
    "simulate_space.gif_fps",
    "simulate_space.show",
    "simulate_space.colors",
)
is_plot_only(override) = first(split(override, '=')) in PLOT_ONLY

is_set(arg) = occursin(r"^(bank:[\w.-]+|[A-Za-z_][\w+-]*:\d+)$", arg)
flag_name(s) = replace(s, '-' => '_')
option_name(s::AbstractString) = "--" * replace(s, '_' => '-')

const MAKE_WORDS = Dict(
    "PARAMS" => "--params FILE, or once and for all: forca use FILE",
    "MODEL" => "--model NAME",
    "MODE" => "the mode itself, as in forca sim space",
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

# What the arguments after the command and its mode say, before the mode is known
Base.@kwdef mutable struct Words
    # name => value ("true" or "false" for a switch)
    options::Vector{Tuple{String,Any}} = Tuple{String,Any}[]
    # section.key=value and name=value, as they were typed
    raw::Vector{String} = String[]
    # options that every command has (see COMMON)
    common::Dict{String,String} = Dict{String,String}()
    # everything else: names of files and sets
    others::Vector{String} = String[]
    set::String = ""
    debug::Bool = false
end

# Sort the arguments of `cmd` into Words; `specs` are the modes that may be meant
function _read_words(args, cmd, specs, settings)::Words
    W = Words()
    while !isempty(args)
        a = popfirst!(args)
        if a in ("--2d", "--1d")
            push!(W.options, ("dimension", string(a[3])))
        elseif a == "--debug"
            W.debug = true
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
                W.common[COMMON[name]] = take_value()
            elseif occursin('.', name)
                push!(W.raw, flag_name(name) * "=" * take_value())
            else
                option = _named_option(a, name, value, take_value, cmd, specs, settings)
                push!(W.options, option)
            end
        elseif occursin('=', a)
            key = first(split(a, '='))
            haskey(MAKE_WORDS, key) &&
                usage_error("$key=… is for make. With forca, write $(MAKE_WORDS[key]).")
            push!(W.raw, a)
        elseif is_set(a)
            isempty(W.set) || usage_error("Two parameter sets given: $(W.set) and $a.")
            W.set = a
        else
            push!(W.others, a)
        end
    end
    return W
end

# (setting, value) of the option --`name`, typed as `a`, if one of the modes has it
function _named_option(a, name, value, take_value, cmd, specs, settings)
    key = flag_name(name)
    off = startswith(key, "no_") ? key[4:end] : ""
    found = [find_setting(settings, s, key) for s in specs]
    found_off = [isempty(off) ? nothing : find_setting(settings, s, off) for s in specs]
    hit = findfirst(!isnothing, found)
    if !isnothing(hit)
        switch = found[hit][2].switch
        return key, switch ? something(value, "true") : take_value()
    elseif any(f -> !isnothing(f) && f[2].switch, found_off)
        return off, "false"
    else
        known = unique(
            s.name for sp in specs for sec in sp.sections for
            s in get(settings, sec, Setting[])
        )
        usage_error(
            "forca $cmd has no option $a.",
            suggest(replace(key, '_' => '-'), replace.(known, '_' => '-'); prefix="--"),
            " `forca $cmd --help` lists its options.",
        )
    end
end

# The number of the mode meant: the first one that has every option, and takes a set if one
# is given
function _choose_mode(W::Words, cmd, mode, default, specs, settings)
    options, set = W.options, W.set
    i = findfirst(specs) do s
        return (isempty(set) || !isempty(s.set)) &&
               all(o -> !isnothing(find_setting(settings, s, o[1])), options)
    end
    isnothing(i) || return i
    isempty(set) ||
        all(s -> isempty(s.set), specs) ||
        usage_error(
            "These options do not go together: $(join(option_name.(first.(options)), ", ")).",
        )
    isempty(set) || usage_error(
        "forca $(strip("$cmd $(something(mode, ""))")) does not take a parameter set ($set). These do: forca sim, forca continue, forca onset, forca bank add.",
    )
    missing_opt = first(
        o for o in options if any(s -> isnothing(find_setting(settings, s, o[1])), specs)
    )
    return usage_error(
        "forca $(strip("$cmd $(something(mode, default))")) has no option $(option_name(missing_opt[1])).",
    )
end

# The options as section.key=value
function _add_options!(overrides, options, spec, settings)
    for (key, value) in options
        section, s = find_setting(settings, spec, key)
        # a list may be given as a,b
        always_list = section in ("sample", "sim_sample", "pipeline", "compare")
        if s.list && !startswith(value, "[") && (occursin(',', value) || always_list)
            value = "[$value]"
        end
        push!(overrides, "$section.$key=$value")
    end
    return overrides
end

# Words left over: the name for `bank add`, the file for `bank import`, then a settings
# file
function _use_other_words!(overrides, W::Words, cmd, mode)
    words = W.others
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
                "\"$w\" is not a mode of forca $cmd or a settings file.",
                suggest(w, vcat(filter(!isempty, mode_names(cmd)), first.(param_files()))),
                " `forca $cmd --help` shows what it takes.",
            )
        end
        haskey(W.common, "params") &&
            usage_error("Two settings files given: $(W.common["params"]) and $w.")
        W.common["params"] = path
    end
    return overrides
end

"""
    parse_args(args; state = load_state())

Turn the arguments of `forca <command> …` into a [`Run`](@ref). In any order:

- the mode (`space`), a parameter set (`turing:1`, `bank:name`), a settings
  file (path or name)
- `name=value`: a model parameter; `section.key=value`: any setting
- `--option value` / `--option=value`: a setting of this command;
  on/off settings are `--option` and `--no-option`; `--2d` = field.dimension 2
"""
function parse_args(args; state=load_state())
    args = collect(String, args)
    cmd = new_command(popfirst!(args))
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
    mode = if !isempty(args) && args[1] != "" && new_mode(cmd, args[1]) in mode_names(cmd)
        new_mode(cmd, popfirst!(args))
    end

    settings = known_settings()
    # an option may belong to several modes; which mode is meant is only known at the end
    candidates = isnothing(mode) ? (cmd == "sim" ? [default, "space"] : [default]) : [mode]
    specs = [mode_spec(cmd, md) for md in candidates]
    W = _read_words(args, cmd, specs, settings)
    i = _choose_mode(W, cmd, mode, default, specs, settings)
    mode, spec = candidates[i], specs[i]

    overrides = _add_options!(copy(W.raw), W.options, spec, settings)
    isempty(W.set) || push!(overrides, "$(spec.set)=$(W.set)")
    _use_other_words!(overrides, W, cmd, mode)
    common::Dict{String,String} = W.common
    debug = W.debug
    if haskey(common, "model")
        model = expanduser(common["model"])
        push!(overrides, "model=" * (isfile(model) ? abspath(model) : model))
    end

    # `forca replot` with nothing but plot options: the last simulation
    last_sim = get(state, "last_field_simulation", nothing)
    if mode == "replot" &&
        isempty(common) &&
        all(is_plot_only, overrides) &&
        !isnothing(last_sim)
        return Run(;
            command=cmd,
            mode,
            params=moved_file(last_sim["params"]),
            results=last_sim["results"],
            debug,
            replayed=true,
            overrides=normalise(
                vcat(filter(!is_plot_only, new_override.(last_sim["overrides"])), overrides)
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
        key, value = split(new_override(o), '='; limit=2)
        values[replace(key, r"^parameters\." => "")] = value
    end
    return ["$k=$(values[k])" for k in sort!(collect(keys(values)))]
end

"""
The settings file used when none is given: the one of `forca use`, else
params/default.toml.
"""
function current_params(state=load_state())
    path = moved_file(get(state, "params", joinpath(ROOT, "params", "default.toml")))
    isfile(path) || usage_error(
        "The remembered settings file is gone: $path\nChoose another with  forca use FILE",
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

"Remember a finished simulation in space for `forca replot`."
function remember!(r::Run; file=state_file())
    r.command == "sim" && r.mode == "space" || return nothing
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

`forca use FILE`: remember the settings file for the next commands.
`forca use`: show it, and the files that come with Forca.
"""
function use(args; io=stdout, file=state_file())
    state = load_state(file)
    length(args) <= 1 || usage_error("forca use takes one settings file.")
    if isempty(args)
        current = moved_file(get(state, "params", joinpath(ROOT, "params", "default.toml")))
        println(io, "Settings file: ", current, isfile(current) ? "" : "  (gone!)")
        println(io, "\nChange it with  forca use NAME  (or a path to your own .toml file):")
        folder = ""
        for (name, path) in param_files()
            # one heading for all the examples, and one for each project
            now = dirname(path)
            if dirname(now) == joinpath(ROOT, "examples")
                now = dirname(now)
            end
            now == folder || println(io, "  ", relpath(now, ROOT), ":")
            folder = now
            println(io, "    ", name)
        end
        return nothing
    end
    path = need_params(args[1])
    state["params"] = path
    save_state(state, file)
    return println(io, "Settings file: ", path, "\nResults go to:  ", results_root(path))
end
