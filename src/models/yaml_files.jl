# yaml_files.jl
# Read and write the YAML files of Forca: models, settings, banks of parameter sets, and
# the parameter sets that a search finds. Files written for Forca 0.1 are TOML, and every
# function here still reads them.

"""
    read_yaml(path; dicttype = Dict{Any,Any})

The content of the YAML file at `path`. A name that is given twice is an error (the package
YAML keeps the last one), as is a file that is not valid YAML.
"""
function read_yaml(path::AbstractString; dicttype=Dict{Any,Any})
    messages = IOBuffer()
    content = try
        with_logger(Logging.SimpleLogger(messages, Logging.Error)) do
            return YAML.load_file(path; dicttype)
        end
    catch e
        e isa InterruptException && rethrow()
        error("$path is not valid YAML: $(sprint(showerror, e))")
    end
    # the package reports a repeated name as a message that ends in `key = name`
    repeated = match(r"Duplicate key.*?key = ([^\n]*)"s, String(take!(messages)))
    isnothing(repeated) ||
        error("$path has \"$(strip(something(repeated[1]), '"'))\" twice in one section")
    return content
end

"""
    read_data(path)

The content of the YAML or TOML file at `path` (by its ending) as a `Dict{String,Any}`.
"""
function read_data(path::AbstractString)::Dict{String,Any}
    endswith(path, ".toml") && return TOML.parsefile(path)
    content = read_yaml(path)
    isnothing(content) && return Dict{String,Any}()
    content isa AbstractDict || error(
        "$path should have lines such as `name: value`, or a name with lines under it"
    )
    return _plain(content)
end

# YAML values as TOML gives them: names and dates are text, lists have a type, and inf is a
# number also without the dot that YAML wants in front of it
_plain(value::Union{Number,Nothing}) = value
_plain(value) = string(value)
_plain(list::AbstractVector) = isempty(list) ? Any[] : identity.(map(_plain, list))
function _plain(content::AbstractDict)
    return Dict{String,Any}(string(name) => _plain(value) for (name, value) in content)
end
function _plain(text::AbstractString)
    text in ("inf", "+inf") && return Inf
    text == "-inf" && return -Inf
    text == "nan" && return NaN
    return text
end

"""
    write_data(path, data; header = "")

Write the dictionary `data` to `path`: as TOML if the name ends in `.toml`, else as YAML
with one value per line. `header` holds comment lines for the top of the file.
"""
function write_data(path::AbstractString, data::AbstractDict; header="")
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        print(io, header)
        if endswith(path, ".toml")
            TOML.print(io, data; sorted=true)
        else
            _write_section(io, data, "")
        end
    end
    return path
end

# The lines of a section: single values first, then the sections inside it, by name
function _write_section(io::IO, data::AbstractDict, indent::String)
    names = sort!(collect(keys(data)); by=name -> (_has_lines(data[name]), string(name)))
    for name in names
        # an empty line between the sections of a file
        isempty(indent) && _has_lines(data[name]) && println(io)
        print(io, indent, _yaml_text(string(name)), ":")
        _write_value(io, data[name], indent * "  ")
    end
    return nothing
end

# Values written on lines of their own, under their name
_has_lines(value) = false
_has_lines(data::AbstractDict) = !isempty(data)
_has_lines(list::AbstractVector) = any(x -> x isa AbstractDict, list)

function _write_value(io::IO, value, indent::String)
    if !_has_lines(value)
        println(io, " ", _yaml_text(value))
    elseif value isa AbstractDict
        println(io)
        _write_section(io, value, indent)
    else
        println(io)
        for entry in value
            lines = sprint() do out
                return if _has_lines(entry)
                    _write_section(out, entry, indent * "  ")
                else
                    println(out, indent, "  ", _yaml_text(entry))
                end
            end
            # the first line of an entry of the list starts with a dash
            print(io, indent, "- ", lines[(sizeof(indent) + 3):end])
        end
    end
    return nothing
end

_yaml_text(::Nothing) = "null"
_yaml_text(value::Union{Bool,Integer}) = string(value)
function _yaml_text(x::AbstractFloat)
    isnan(x) && return ".nan"
    isinf(x) && return x > 0 ? ".inf" : "-.inf"
    return string(x)
end
_yaml_text(list::AbstractVector) = "[" * join(_yaml_text.(list), ", ") * "]"
function _yaml_text(data::AbstractDict)
    return isempty(data) ? "{}" : error("A list of lists of settings cannot be written")
end
_yaml_text(name::Symbol) = _yaml_text(String(name))

# Words that YAML, or a reader of an older version of it, takes for something else than text
const _YAML_WORDS = (
    "true", "false", "null", "yes", "no", "on", "off", "y", "n", "inf", "nan"
)

function _yaml_text(text::AbstractString)
    plain = occursin(r"^[A-Za-z_/]([A-Za-z0-9_./+ -]*[A-Za-z0-9_./+-])?$", text)
    plain && !(lowercase(text) in _YAML_WORDS) && return String(text)
    return JSON.json(text)      # text in quotes means the same in YAML
end
