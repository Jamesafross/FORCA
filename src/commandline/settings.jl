# settings.jl
# The settings a command accepts as options, read from params/default.settings.yaml with their
# explanations.

# Settings: read from params/default.settings.yaml, where each is documented by a
# comment, plus the ones that file leaves out.

"""
A setting of a section: name, comment, whether it is on/off or a list, and its value in
params/default.settings.yaml.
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
            "your bank (default: bank.local.yaml next to the settings file)",
            false,
            false,
        ),
        Setting(
            "shared",
            "the bank of examples, never written (default: bank.yaml)",
            false,
            false,
        ),
        Setting("import", "", false, false),
        Setting("from", "", false, false),
    ],
    "simulate_space" => [
        Setting("which_state", "number of the steady state to start from", false, false),
        Setting("save_from", "save only from this time on", false, false),
        Setting(
            "directions",
            "2D fields: how the conduction delays are computed: auto, or a number of wave directions",
            false,
            false,
        ),
        Setting("reltol", "2D fields: relative tolerance of the solver", false, false),
        Setting(
            "delays",
            "2D fields: history (stores the past, exact kernel), waves (faster) or auto",
            false,
            false,
        ),
        Setting("sets_file", "sets_by_regime.yaml to take the set from", false, false),
        Setting(
            "initial",
            "PDE models: start from these values (a,b) at every point",
            false,
            false,
        ),
        Setting("mode", "PDE models: the mode that --perturb cos adds", false, false),
        Setting("t_start", "PDE models: time at the start of the run", false, false),
        Setting(
            "colors",
            "PDE models: reds,greys: a colour gradient for each variable drawn",
            false,
            true,
        ),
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
            "pattern, cycle, wave, all: continue only from these points, e.g. T1 or H1,T2; cycle, all, wave: or from \"set\", a cycle or wave simulated there",
            false,
            false,
        ),
        Setting("both", "two-par: curves in 1D and in 2D, side by side", true, false),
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
            "pattern, wave: wavelengths across the domain used to test stability (default 6)",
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
        Setting(
            "search_cycles",
            "cycle, all: also look for limit cycles by simulation, such as isolas, at this many values of the parameter (default 0)",
            false,
            false,
        ),
        Setting(
            "search_starts",
            "runs at each of those values, from different states (default 6)",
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
        Setting(
            "po_mesh_max",
            "most intervals when delicate cycles are solved again (default 160; 0: never)",
            false,
            false,
        ),
        Setting("verbosity", "0 to 3: how much BifurcationKit prints", false, false),
    ],
    "diagram" => [
        Setting("xlims2", "lo,hi: axis limits of the two-parameter panel", false, true),
        Setting("ylims2", "", false, true),
    ],
    "steady_states" =>
        [Setting("max_iter", "", false, false), Setting("tol", "", false, false)],
    "simulate" => [
        Setting("seed", "for --perturb random", false, false),
        Setting(
            "lyapunov",
            "also measure the largest Lyapunov exponent (positive: chaos)",
            true,
            false,
        ),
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

`section => [Setting…]` of a settings file, from its `key: value  # comment` lines,
commented-out ones (`# key: value`) included. They are two spaces to the right of the name
of their section; what is further in belongs to the setting above it.
"""
function read_settings(file)
    out = Dict{String,Vector{Setting}}()
    section = ""
    for line in eachline(file)
        s = match(r"^(\w+):\s*(#.*)?$", line)
        if !isnothing(s)
            section = String(@something(s[1]))
            continue
        end
        kv = match(
            r"^  (# )?([a-z]\w*):\s+(\[[^\]]*\]|\"[^\"]*\"|[^#\s]+)\s*(?:#\s*(.*))?$", line
        )
        isnothing(kv) && continue
        name, value = @something(kv[2]), @something(kv[3])
        list = get!(out, section, Setting[])
        any(x -> x.name == name, list) && continue
        push!(
            list,
            Setting(
                name,
                something(kv[4], ""),
                value in ("true", "false"),
                startswith(value, "["),
                isnothing(kv[1]) ? replace(value, '"' => "", ".inf" => "inf") : "",
            ),
        )
    end
    return out
end

"Every known setting by section: params/default.settings.yaml and `EXTRA_SETTINGS`."
function known_settings()::Dict{String,Vector{Setting}}
    all = read_settings(DEFAULT_SETTINGS)
    for (section, extra) in EXTRA_SETTINGS
        list = get!(all, section, Setting[])
        names = Set(s.name for s in list)
        append!(list, filter(s -> !(s.name in names), extra))
    end
    # the one setting of `diagram` that the diagrams of `continue all`, ... have too
    all["diagram.colors"] = filter(s -> s.name == "colors", all["diagram"])
    return all
end

# (section, Setting) of option `name` for a mode, or nothing. Any kernel_<input> is a field
# setting.
function find_setting(settings, spec::ModeSpec, name)
    for section in spec.sections, s in get(settings, section, Setting[])
        s.name == name && return (String(first(split(section, '.'))), s)
    end
    if startswith(name, "kernel_") && "field" in spec.sections
        return ("field", Setting(name, "", false, false))
    end
    return nothing
end
