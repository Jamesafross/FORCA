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

include("old_names.jl")
include("command_table.jl")
include("settings.jl")
include("files.jl")
include("arguments.jl")
include("help.jl")

# --------------------------------------------------------------------------
# Errors of Forca

"An error message of Forca, with the make commands it mentions written as forca commands."
function forca_message(msg)
    msg = replace(msg, r"\bmake ([a-z]+) (?:MODE|STAGE)=([\w-]+)" => s"forca \1 \2")
    return replace(
        msg,
        r"\bmake (setup|check|continue|diagram|instabilities|field|onset|sim|explore|pipeline|bank|models)\b" =>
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
