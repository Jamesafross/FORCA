# commands.jl
# The command line: every make target calls scripts/run.jl, which calls
# `Forca.main(ARGS)`. One command per kind of work, some with a mode:
#
#   check                        steady states + stability
#   continue steady-state | pattern | cycle | wave | all   follow steady states and what branches off them
#   diagram                      redraw the XPP-style diagram from saved results
#   instabilities                where the uniform state loses stability + onset map
#   onset                        exact bifurcations around one parameter set
#   sim      point | space | replot | compare   time simulation
#   explore  sample | regroup | simulate | sweep | sensitivity
#   pipeline all | select | events | simpast
#   bank     list | add | import the bank of saved parameter sets
#   models                       list the example models

"""
    run_check(cfg)

`make check`: every steady state of the point model with its leading
eigenvalue, and the field-level growth if the model has a field section.
Instant; no plots.
"""
function run_check(cfg::AbstractDict)
    m, p = cfg["_model"], model_params(cfg)
    println(m, isempty(m.description) ? "" : "\n  " * m.description)
    has_delays(m) && println(
        "Delays: ",
        join(
            (
                "$e = $(round(v, sigdigits = 4))" for
                (e, v) in zip(m.delays.exprs, delay_values(m, p))
            ),
            ", ",
        ),
    )
    states = find_steady_states(m, p; settings=steady_state_settings(cfg))
    probes = [mass_probe(u, m, p) for u in states]
    println(
        "Point model",
        has_delays(m) ? " (stability from the characteristic equation)" : "",
        ": ",
    )
    describe_states(m, states, probes)
    why = if isnothing(m.space) || !has_advection(m)
        ""
    else
        no_wavenumbers(m, space_grid(cfg, p))
    end
    if !isempty(why)
        println(why)
    elseif is_spatial(m)
        fs = field_settings(cfg)
        println(
            isnothing(m.space) ? "Field" : "Spatial modes of the domain",
            " (k ∈ [$(round(minimum(fs.ks), sigdigits = 3)), $(round(maximum(fs.ks), sigdigits = 3))]):",
        )
        describe_states(m, states, [field_probe(u, m, p, fs) for u in states])
    end
    return states
end

"""
    list_models(io = stdout)

Print the models that can be given by name (`MODEL=name`): those of each of your projects,
then the examples that come with Forca.
"""
function list_models(io=stdout)
    listed = ""
    for (name, file) in CLI.model_files()
        folder = dirname(file)
        if basename(folder) == "models"
            folder = dirname(folder)
        end
        # one heading for each of your projects, and one for all the examples
        if dirname(folder) == EXAMPLES_DIR
            folder = EXAMPLES_DIR
        end
        if folder != listed
            println(io, isempty(listed) ? "" : "\n", relpath(folder, CLI.ROOT), ":")
            listed = folder
        end
        println(io, "  ", rpad(name, 26), get(read_data(file), "description", ""))
    end
end

"""
    COMMANDS

`command => (default mode, mode => (function, description))`. Each function
takes a config from [`load_config`](@ref).
"""
const COMMANDS = Dict(
    "check" => ("", Dict("" => (run_check, "steady states and their stability (instant)"))),
    "continue" => (
        "steady-state",
        Dict(
            "steady-state" => (
                run_continuation,
                "automatic bifurcation diagram: branches, folds, Hopfs, codim-2 points, periodic orbits (PDE models: Turing patterns)",
            ),
            "pattern" => (
                cfg -> run_continue(cfg, :pattern),
                "follow the static pattern from a Turing onset, round its folds, with its stability (FROM=turing:1 or bank:name, VARY=parameter)",
            ),
            "cycle" => (
                cfg -> run_continue(cfg, :cycle),
                "follow the limit cycle from every bulk Hopf point (FROM, VARY)",
            ),
            "wave" => (
                cfg -> run_continue(cfg, :wave),
                "follow the travelling wave from a Turing–Hopf onset, or from the set, with its speed and stability; 1D (FROM, VARY)",
            ),
            "all" => (
                cfg -> run_continue(cfg, :all),
                "name every bifurcation along one parameter and follow all that can be, in one diagram (FROM, VARY)",
            ),
            "two-par" => (
                run_two_par,
                "onset curves of the uniform state in two parameters (Turing, Hopf, Turing–Hopf, folds) and their codimension-two points (FROM, VARY=a,b)",
            ),
        ),
    ),
    "diagram" => (
        "",
        Dict(
            "" => (
                run_diagram,
                "redraw the XPP-style bifurcation diagram from the last `continue` (seconds; diagram options)",
            ),
        ),
    ),
    "instabilities" => (
        "",
        Dict(
            "" => (
                run_instabilities,
                "where the uniform state loses stability, at every wavelength (Hopf / Turing / Turing–Hopf), along param1, and onset map",
            ),
        ),
    ),
    "onset" => (
        "",
        Dict(
            "" => (
                run_onset,
                "exact bifurcations around one set (FROM=turing_hopf:3 or bank:name, VARY=parameter; default all)",
            ),
        ),
    ),
    "sim" => (
        "point",
        Dict(
            "point" => (run_simulation, "the model at a single point: a time series"),
            "space" => (
                run_space_simulation,
                "the model in space, 1D or 2D: a PDE or a neural field, whichever the model file describes",
            ),
            "replot" => (
                run_field_replot,
                "redraw the last simulation in space (t_plot, gif) without simulating again; neural fields",
            ),
            "compare" => (
                run_compare,
                "one set at a few values of one parameter, side by side (compare.vary, compare.values)",
            ),
        ),
    ),
    "explore" => (
        "sample",
        Dict(
            "sample" => (
                run_sample,
                "Latin-hypercube sampling of parameter space, labelled by regime",
            ),
            "regroup" => (
                run_regroup,
                "rebuild sets_by_regime.yaml from the last samples.csv with the current sample.keep (no new screening)",
            ),
            "static" => (
                run_static,
                "simulate the turing sets of the last 2D search and keep those that end up static",
            ),
            "simulate" => (
                run_sim_sample,
                "simulate random parameter sets; classify the end of each run as steady / hopf / turing / turing_hopf",
            ),
            "sweep" => (run_sweep, "2-parameter diagrams over a third parameter"),
            "sensitivity" =>
                (run_sensitivity, "how far each parameter moves each bifurcation"),
        ),
    ),
    "pipeline" => (
        "all",
        Dict(
            "all" => (
                run_pipeline,
                "select → events → simpast for every selected set, with summary",
            ),
            "select" => (run_select, "sample; save interesting sets as settings files"),
            "events" =>
                (run_events, "steady states + bifurcations near PARAMS → events.csv"),
            "simpast" =>
                (run_simpast, "simulate just past each bifurcation in events.csv"),
        ),
    ),
    "bank" => (
        "list",
        Dict(
            "list" => (
                run_bank_list,
                "the saved parameter sets of this settings file's bank",
            ),
            "import" => (
                run_bank_import,
                "copy the sets of another bank file (FILE=…) into your own bank (bank.local.yaml)",
            ),
            "add" => (
                run_bank_add,
                "save a set: NAME=…, FROM=label:n (a sampled set; default: this file's parameters), NOTE=\"…\"",
            ),
        ),
    ),
    "models" => ("", Dict("" => (nothing, "list the example models"))),
)

const COMMAND_ORDER = (
    "check",
    "continue",
    "diagram",
    "instabilities",
    "onset",
    "sim",
    "explore",
    "pipeline",
    "bank",
    "models",
)

"Print every command and mode."
function print_usage(io=stdout)
    println(
        io,
        "make <command> [MODE=…] [PARAMS=file.yaml] [MODEL=name or path.yaml] [SET=\"key=value …\"]\n",
    )
    println(io, "  setup                     install packages (first time only)")
    println(io, "  test                      run the test suite")
    println(io, "  docs                      build the documentation site")
    for cmd in COMMAND_ORDER
        def, modes = COMMANDS[cmd]
        if length(modes) == 1
            println(io, "  ", rpad(cmd, 26), only(values(modes))[2])
        else
            println(io, "  ", cmd)
            for md in sort(collect(keys(modes)); by=x -> (x != def, x))
                println(
                    io,
                    "      MODE=",
                    rpad(md * (md == def ? " (default)" : ""), 19),
                    modes[md][2],
                )
            end
        end
    end
end

"""
    config_from_args(args; default_params, results_root)

Turn command-line arguments into a config. An argument ending in `.yaml` or
`.toml` with no `=` is the file with the settings, and so is an existing file (the results
folder `rabbits-foxes__m=1.2` has a `=` in its name); every other argument (so also
`simulate_space.sets_file=path.yaml`) is an override `key=value`,
`section.key=value` or `model=...` (see [`load_config`](@ref)).
"""
function config_from_args(
    args::AbstractVector{<:AbstractString};
    default_params=joinpath(pwd(), "params", basename(CLI.DEFAULT_SETTINGS)),
    results_root=joinpath(pwd(), "results"),
)
    params = default_params
    overrides = String[]
    for a in String[args...]
        isempty(strip(a)) && continue
        if CLI.names_a_file(a) && (!occursin('=', a) || isfile(a))
            params = a
        else
            push!(overrides, a)
        end
    end
    println(
        "Parameters: ", params, isempty(overrides) ? "" : "  with  " * join(overrides, " ")
    )
    return load_config(params; overrides, results_root)
end

"""
    main(args; results_root = joinpath(pwd(), "results"))

`scripts/run.jl <command> [mode] [settings.yaml] [key=value …]`: run one
command of [`COMMANDS`](@ref). An empty mode means the default. The `forca`
command ([`Forca.CLI`](@ref)) ends here too.
"""
function main(args::AbstractVector; results_root=joinpath(pwd(), "results"))
    words = String[a for a in args if !isempty(strip(a))]
    if isempty(words) || words[1] in ("help", "-h", "--help")
        print_usage()
        return nothing
    end
    cmd = CLI.new_command(words[1])
    haskey(CLI.REMOVED, cmd) && error("\"$cmd\" is now: $(CLI.REMOVED[cmd])")
    if !haskey(COMMANDS, cmd)
        print_usage()
        error("Unknown command '$cmd'")
    end
    cmd == "models" && return list_models()
    def, modes = COMMANDS[cmd]
    rest::Vector{String} = words[2:end]
    mode = if !isempty(rest) && haskey(modes, CLI.new_mode(cmd, rest[1]))
        CLI.new_mode(cmd, popfirst!(rest))
    else
        def
    end
    if !isempty(rest) && !CLI.names_a_file(rest[1]) && !occursin('=', rest[1])
        error(
            "Unknown mode '$(rest[1])' for $cmd. Modes: $(join(sort(collect(keys(modes))), ", "))",
        )
    end
    return modes[mode][1](config_from_args(rest; results_root))
end
