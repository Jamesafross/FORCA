# settings_file.jl
# Read the settings of a run. They are in the model file, next to the equations:
#
#   name: fold                     # the model
#   parameters:
#     mu: 0.5
#   equations:
#     x: mu - x^2
#   continuation:                  # the settings of `forca continue`
#     param1: mu
#     range1: [-1.0, 1.0]
#
# or in a settings file of their own, for a second study of a model. It names the model and
# holds what differs from the settings in the model file:
#
#   model: fold
#   parameters:                    # values that replace the model's defaults
#     mu: 0.2

"Sections that describe a model: they are in a model file only."
const MODEL_SECTIONS = (
    "name",
    "description",
    "variables",
    "equations",
    "expressions",
    "quantities",
    "record",
    "diffusion",
)

"Sections with settings, in a model file or in a settings file."
const RUN_SECTIONS = (
    "steady_states",
    "continuation",
    "diagram",
    "simulate",
    "field",
    "instabilities",
    "simulate_space",
    "space",
    "compare",
    "sensitivity",
    "sample",
    "sim_sample",
    "sweep",
    "pipeline",
    "onset",
    "bank",
    "delays",
)

"The keys of `field` and of `space` in a model file that belong to the model."
const MODEL_KEYS = Dict(
    "field" => ("inputs", "kernels", "diffusion", "nonnegative_kernels"),
    "space" => ("length", "points", "boundary", "dimensions", "boundary_values", "region"),
)

"The line of a settings file that leaves the settings in the model file out of account."
const USE_MODEL_SETTINGS = "use_model_settings"

# Settings that say something about another one: (section, key) => the settings that go with
# it. A study that varies another parameter does not inherit the range of the first.
const _GOES_WITH = Dict(
    ("continuation", "param1") => ("range1", "vary", "range"),
    ("continuation", "param2") => ("range2",),
    ("continuation", "vary") => ("range",),
    ("sweep", "param3") => ("values", "range", "n"),
    ("compare", "vary") => ("values",),
)

"""
    read_settings_file(path; other_model = false)

The settings in the model or settings file at `path`, as `section => Dict(key => value)`,
with `"model"` the model. Those of a settings file are completed with the ones in the model
file it names. `other_model`: another model replaces that one, so it need not exist.
"""
function read_settings_file(path::AbstractString; other_model=false)
    data = read_data(path)
    # files of Forca 0.1 hold all their settings
    endswith(path, ".toml") && return CLI.rename_sections!(data)
    if haskey(data, "equations")
        settings = _settings_of_model(data, path)
        settings["model"] = abspath(path)
        return _without_empty!(settings)
    end
    settings = _checked_settings(data, path)
    use_model = pop!(settings, USE_MODEL_SETTINGS, true)
    use_model isa Bool || error("$path: $USE_MODEL_SETTINGS must be true or false")
    haskey(settings, "model") || error(
        "$path has no `equations:`, so it is not a model, and no line `model: NAME` that " *
        "names the model its settings are for",
    )
    settings["model"] = string(settings["model"])
    if use_model
        file = find_model(settings["model"], dirname(abspath(path)))
        if isnothing(file)
            # the error names the places where it was looked for
            other_model || resolve_model_path(settings["model"], dirname(abspath(path)))
        else
            settings = _inherit(_settings_of_model(read_data(file), file), settings)
        end
    end
    return _without_empty!(settings)
end

# The settings in a model file: what is left without the model
function _settings_of_model(data::AbstractDict, path::AbstractString)
    haskey(data, "model") && error(
        "$path has equations, so it is a model file itself: take out its line `model:`"
    )
    settings = filter(
        ((name, _),) -> !(name in MODEL_SECTIONS || name == "parameters"), data
    )
    for (name, model_keys) in MODEL_KEYS
        section = get(settings, name, nothing)
        section isa AbstractDict || continue
        settings[name] = filter(((key, _),) -> !(key in model_keys), section)
    end
    return _checked_settings(settings, path)
end

# `settings` with the present names of its sections, and every one of them known
function _checked_settings(settings::AbstractDict, path::AbstractString)
    for (name, section) in settings
        name in ("model", USE_MODEL_SETTINGS) && continue
        name in MODEL_SECTIONS && error(
            "$path: `$name` describes a model, so it belongs in the model file, not in a " *
            "settings file",
        )
        known = (RUN_SECTIONS..., "parameters", keys(CLI.OLD_SECTIONS)...)
        name in known || error(
            "$path: unknown section `$name`.",
            CLI.suggest(name, [known...]),
            " Sections with settings: $(join(RUN_SECTIONS, ", "))",
        )
        if isnothing(section)
            settings[name] = Dict{String,Any}()     # a name with nothing under it
        elseif !(section isa AbstractDict)
            error(
                "$path: `$name` is a section, so it needs lines such as `  name: value` " *
                "under it, not \"$section\"",
            )
        end
    end
    return CLI.rename_sections!(settings)
end

# The settings of a study, completed with those in the model file
function _inherit(model::AbstractDict, study::AbstractDict)
    settings = merge(model, study)
    for (name, section) in study
        inherited = get(model, name, nothing)
        inherited isa AbstractDict && section isa AbstractDict || continue
        inherited = copy(inherited)
        for ((in_section, key), others) in _GOES_WITH
            in_section == name && haskey(section, key) || continue
            get(inherited, key, nothing) == section[key] && continue
            foreach(other -> delete!(inherited, other), others)
        end
        settings[name] = merge(inherited, section)
    end
    return settings
end

# Without the settings that have no value (`param2:` or `param2: null`): they are left out,
# also where the model file has them
function _without_empty!(settings::AbstractDict)
    for section in values(settings)
        section isa AbstractDict && filter!(((_, value),) -> !isnothing(value), section)
    end
    return settings
end
