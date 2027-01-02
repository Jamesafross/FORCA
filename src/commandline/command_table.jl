# command_table.jl
# Every command with its modes: the summary shown by --help, and the sections of the
# settings file whose settings are its options. A setting in two sections of a
# mode belongs to the first one.

"""
    ModeSpec(summary, sections; set = "")

One mode of a command: `sections` are the parameter-file sections it reads,
whose settings become `--options` (`section.name`: only that one), and `set` is the setting that a
parameter set such as `turing:1` or `bank:name` goes to ("" = takes none).
"""
struct ModeSpec
    summary::String
    sections::Vector{String}
    set::String
end
ModeSpec(summary, sections; set="") = ModeSpec(summary, sections, set)

const FIELD_SIM = ["simulate_space", "field", "steady_states"]
const SPACE_SIM = ["simulate_space", "space", "field", "steady_states"]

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
                ["continuation", "field", "steady_states", "diagram.colors"];
                set="continuation.set",
            ),
            "cycle" => ModeSpec(
                "the limit cycle from every bulk Hopf point",
                ["continuation", "field", "steady_states", "diagram.colors"];
                set="continuation.set",
            ),
            "wave" => ModeSpec(
                "the travelling wave from a Turing–Hopf onset, or from the set: shape, speed and stability, round its folds (ring only)",
                ["continuation", "field", "steady_states", "diagram.colors"];
                set="continuation.set",
            ),
            "all" => ModeSpec(
                "name every bifurcation along one parameter (T1, H1, F1, …) and follow all that can be",
                ["continuation", "field", "steady_states", "diagram.colors"];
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
    "instabilities" => (
        "where the uniform state loses stability, at every wavelength (Hopf / Turing / Turing–Hopf), and onset map",
        "",
        ["" => ModeSpec("", ["field", "instabilities", "continuation", "steady_states"])],
    ),
    "onset" => (
        "exact bifurcations around one parameter set",
        "",
        ["" => ModeSpec("", ["onset", "field", "steady_states"]; set="onset.set")],
    ),
    "sim" => (
        "time simulation",
        "point",
        [
            "point" => ModeSpec(
                "the model at a single point: a time series",
                ["simulate", "steady_states"],
            ),
            "space" => ModeSpec(
                "the model in space, 1D or 2D: a PDE or a neural field, whichever the model file describes (chosen for you when you give a set)",
                SPACE_SIM;
                set="simulate_space.set",
            ),
            "replot" => ModeSpec(
                "redraw a finished simulation in space (neural fields); `forca replot` alone redraws the last one",
                FIELD_SIM;
                set="simulate_space.set",
            ),
            "compare" => ModeSpec(
                "one set at a few values of a parameter, side by side: forca compare turing:1 --vary a --values 1,2,3 (or --vary a,b --factors 0.5,1,1.5, one at a time)",
                ["compare", FIELD_SIM...];
                set="simulate_space.set",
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
                "rebuild sets_by_regime.yaml from the last sample with another --keep",
                ["sample"],
            ),
            "static" => ModeSpec(
                "simulate the turing sets of the last 2D search; save those that stand still as static:1, static:2, …",
                ["sample", "simulate_space", "field", "steady_states"],
            ),
            "simulate" => ModeSpec(
                "simulate random sets and classify how each run ends",
                ["sim_sample", "simulate_space", "field", "steady_states"],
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
                    "simulate_space",
                    "field",
                    "simulate",
                    "steady_states",
                ],
            ) for (m, s) in (
                "all" => "all three stages",
                "select" => "sample and save interesting sets",
                "events" => "steady states and bifurcations near the settings file",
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
function mode_spec(cmd, mode)
    return last(only(filter(m -> first(m) == mode, (@something command_spec(cmd))[3])))
end
mode_names(cmd) = [first(m) for m in (@something command_spec(cmd))[3]]
