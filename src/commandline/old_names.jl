# old_names.jl
# Names of Forca 0.1 that keep working: modes, commands and sections of the
# parameter file that were named after neural fields, though they serve every model.

"Commands that have a new name: old => new."
const OLD_COMMANDS = Dict("field" => "instabilities")

"Modes of a command that have a new name: (command, old) => new."
const OLD_MODES = Dict(("sim", "mass") => "point", ("sim", "field") => "space")

"Sections of the parameter file that have a new name: old => new."
const OLD_SECTIONS = Dict(
    "simulate_field" => "simulate_space", "field_scan" => "instabilities"
)

"Values of the setting `level` that have a new name: old => new."
const OLD_LEVELS = Dict("mass" => "point", "field" => "space")

"Parameter files that come with Forca and have a new name: old => new."
const OLD_PARAM_FILES = Dict("epidemic-sheet" => "epidemic-2d")

new_command(cmd::AbstractString) = get(OLD_COMMANDS, cmd, cmd)
new_mode(cmd::AbstractString, mode::AbstractString) = get(OLD_MODES, (cmd, mode), mode)
new_level(level) = get(OLD_LEVELS, level, level)

"An override `section.key=value` with the present name of its section."
function new_override(override::AbstractString)
    parts = split(override, '.'; limit=2)
    length(parts) == 2 && haskey(OLD_SECTIONS, parts[1]) || return String(override)
    return OLD_SECTIONS[parts[1]] * "." * parts[2]
end

"An override as it was written with the old name of its section."
function old_override(override::AbstractString)
    for (old, new) in OLD_SECTIONS
        startswith(override, new * ".") && return old * override[(length(new) + 1):end]
    end
    return String(override)
end

"""
    rename_sections!(cfg)

Give the sections of a parameter file their present names. Where a file has both the old
and the new section, a setting in the new one wins.
"""
function rename_sections!(cfg::AbstractDict)
    for (old, new) in OLD_SECTIONS
        haskey(cfg, old) || continue
        cfg[new] = merge(pop!(cfg, old), get(cfg, new, Dict{String,Any}()))
    end
    return cfg
end
