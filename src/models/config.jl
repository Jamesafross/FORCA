# config.jl
# The shared settings file: one TOML file drives every command
# (continuation, simulation, field analysis, sampling, pipeline), so a
# simulation always uses exactly the parameters of the diagram it checks.
#
#   model = "fold.model.yaml"          # model file, relative to this file
#   [parameters]                       # values that replace the model's defaults
#   [continuation] [simulate] [field] [simulate_space] [sample] [sweep]
#   [sensitivity] [instabilities] [pipeline]

"""
    load_config(path; overrides = String[], results_root = joinpath(pwd(), "results"))

Read a TOML settings file, apply `overrides`, and load its model.
Overrides look like `name=value` (a model parameter), `section.key=value`,
or `model=path/to/model.yaml`. Values use TOML syntax, e.g. `mu=-0.5`,
`continuation.range1=[-20.0,0.0]`, `field.kernel=gaussian`.

Returns a `Dict` with the file's sections, plus `"_model"` (the compiled
[`Model`](@ref)), `"_source"`, `"_overrides"` and `"_results_root"`.
"""
function load_config(
    path::AbstractString; overrides=String[], results_root=joinpath(pwd(), "results")
)
    path = CLI.moved_file(path)
    isfile(path) || error("Settings file not found: $path")
    cfg = CLI.rename_sections!(TOML.parsefile(path))
    cfg["_source"] = abspath(path)
    cfg["_overrides"] = String[]
    cfg["_results_root"] = results_root
    if !haskey(cfg, "parameters")
        cfg["parameters"] = Dict{String,Any}()
    end
    apply_overrides!(cfg, overrides; reload=false)
    _load_model!(cfg)
    return cfg
end

"""
    config_for_model(model; sections...)

A configuration in memory for an already loaded `model` (no file), e.g.
`config_for_model(m; continuation = Dict("param1" => "mu", "range1" => [-1, 1]))`.
"""
function config_for_model(
    model::Model; results_root=joinpath(pwd(), "results"), sections...
)
    cfg = Dict{String,Any}(
        String(k) => Dict{String,Any}(String(a) => b for (a, b) in v) for (k, v) in sections
    )
    CLI.rename_sections!(cfg)
    if !haskey(cfg, "parameters")
        cfg["parameters"] = Dict{String,Any}()
    end
    cfg["_model"] = model
    cfg["_source"] = joinpath(pwd(), model.name * ".toml")
    cfg["_overrides"] = String[]
    cfg["_results_root"] = results_root
    return cfg
end

"""
    resolve_model_path(name, base_dir)

Path of a model given in a settings file or as `MODEL=...`: an existing
path (relative to `base_dir` or the working directory), or the name of a model that comes
with Forca or is in a project (`forca models` lists them).
"""
function resolve_model_path(name, base_dir)
    paths = unique([isabspath(name) ? name : joinpath(base_dir, name), name])
    for path in CLI.moved_file.(paths)
        isfile(path) && return abspath(path)
    end
    models = CLI.model_files()
    i = findfirst(((known, file),) -> name in (known, basename(file)), models)
    isnothing(i) && error(
        "Model '$name' not found: no file $(join(paths, " or ")), and no model of that " *
        "name (`forca models` lists them)",
    )
    return last(models[i])
end

function _load_model!(cfg::AbstractDict)
    haskey(cfg, "model") ||
        error("The settings file has no `model = \"...\"` line naming the model file")
    path = resolve_model_path(cfg["model"], dirname(cfg["_source"]))
    f = get(cfg, "field", Dict{String,Any}())
    kernels = Dict{String,String}()
    if haskey(f, "kernel")
        kernels["all"] = String(f["kernel"])
    end
    for (k, v) in f
        if startswith(k, "kernel_")
            kernels[k[8:end]] = String(v)
        end
    end
    cfg["_model"] = load_model(path; kernels)
    if is_pde(cfg["_model"])
        _use_space_options!(cfg)
    end
    if haskey(f, "dimension")
        set_field_dimension!(cfg["_model"], f["dimension"])
    end
    for k in keys(cfg["parameters"])
        Symbol(k) in user_parameters(cfg["_model"]) || error(
            "Parameter '$k' in [parameters] is not a parameter of model \"$(cfg["_model"].name)\". " *
            "Known: $(join(user_parameters(cfg["_model"]), ", "))",
        )
    end
    return cfg
end

# Options of `forca` that mean the same for every model in space, but that a PDE model
# keeps in its [space] section: --2d or --1d, and --boundary
function _use_space_options!(cfg::AbstractDict)
    for (option, name) in
        ("field.dimension" => "dimensions", "simulate_space.boundary" => "boundary")
        section, key = split(option, '.')
        given = any(startswith(option * "="), cfg["_overrides"])
        given && haskey(get(cfg, section, Dict()), key) || continue
        space = get!(cfg, "space", Dict{String,Any}())
        space[name] = pop!(cfg[section], key)
    end
    return cfg
end

"""
    apply_overrides!(cfg, overrides)

Apply `key=value` / `section.key=value` / `sample.ranges.key=[lo,hi]` overrides to a loaded
config (see [`load_config`](@ref)) and record them in `cfg["_overrides"]` (unless `record =
false`). Changing `model` or a kernel reloads the model.
"""
function apply_overrides!(cfg::AbstractDict, overrides; reload=true, record=true)
    overrides = CLI.new_override.(overrides)
    record && append!(cfg["_overrides"], overrides)
    needs_reload = false
    for ov in overrides
        occursin('=', ov) || error("Override '$ov' should look like key=value")
        key, val = strip.(split(ov, '='; limit=2))
        if key == "model"
            cfg["model"] = String(val)
            needs_reload = true
            continue
        end
        section, name = occursin('.', key) ? split(key, '.'; limit=2) : ("parameters", key)
        if !haskey(cfg, section)
            cfg[section] = Dict{String,Any}()
        end
        if section == "field" && (startswith(name, "kernel") || name == "dimension")
            needs_reload = true
        end
        # one parameter of a table of ranges: sample.ranges.etaE=[0,5] or 0,5
        if startswith(name, "ranges.")
            get!(cfg[section], "ranges", Dict{String,Any}())[String(name[8:end])] = _parse_value(
                startswith(val, "[") ? val : "[$val]"
            )
        else
            cfg[section][name] = _parse_value(val)
        end
    end
    reload && needs_reload && _load_model!(cfg)
    if reload && haskey(cfg, "_model")
        for k in keys(cfg["parameters"])
            Symbol(k) in user_parameters(cfg["_model"]) || error(
                "Unknown model parameter '$k'. Known: $(join(user_parameters(cfg["_model"]), ", "))",
            )
        end
    end
    return cfg
end

# the recorded overrides that set a model parameter
function _parameter_overrides(cfg::AbstractDict)
    filter(cfg["_overrides"]) do ov
        key = strip(split(ov, '='; limit=2)[1])
        return key != "model" && (!occursin('.', key) || startswith(key, "parameters."))
    end
end

# TOML syntax if it parses (numbers, booleans, lists), else a plain string
function _parse_value(val::AbstractString)
    lowercase(val) in ("inf", "+inf") && return Inf
    lowercase(val) == "-inf" && return -Inf
    try
        return TOML.parse("v = $val")["v"]
    catch
    end
    # a list whose quotes the shell removed: [a,b] -> ["a", "b"]
    if startswith(val, "[") && endswith(val, "]")
        return Any[
            _parse_value(strip(x)) for
            x in split(val[2:(end - 1)], ',') if !isempty(strip(x))
        ]
    end
    return String(val)
end

"""
    model_params(cfg)
    model_params(model; values...)

Parameters as a NamedTuple in the model's parameter order: the model file's
defaults, replaced by `[parameters]` of the config (or by keyword
arguments), with the hidden field-input weights set from the kernels.
"""
function model_params(cfg::AbstractDict)
    m = cfg["_model"]
    return model_params(m; (Symbol(k) => v for (k, v) in cfg["parameters"])...)
end

function model_params(m::Model; values...)
    p = m.defaults
    for (k, v) in values
        Symbol(k) in m.parameter_names ||
            error("Unknown parameter '$k' of model \"$(m.name)\"")
        p = merge(p, NamedTuple{(Symbol(k),)}((Float64(v),)))
    end
    return kernel_weights(m, p)
end

"True if `name` is a parameter of model `m` (including field scales and speeds)."
is_parameter(m::Model, name) = Symbol(name) in user_parameters(m)

"""
    param_lens(m, name)

Optic that BifurcationKit uses to vary the parameter `name` of model `m`.
"""
function param_lens(m::Model, name)
    is_parameter(m, name) || error(
        "Unknown parameter '$name' of model \"$(m.name)\". Known: $(join(user_parameters(m), ", "))",
    )
    return PropertyLens{Symbol(name)}()
end

"Set parameter `name` of `p` to `value` (returns a new NamedTuple)."
set_param(p::Parameters, name, value) = set(p, PropertyLens{Symbol(name)}(), value)

"""
    results_dir(cfg, kind)

`results/<settings file name>[__<overrides>]/<kind>/` under the results
root (default: `results/` in the working directory). Writes
`params_used.toml` there, a complete settings file that reproduces the
result when passed back in as PARAMS.
"""
function results_dir(cfg::AbstractDict, kind)
    dir = _results_path(cfg, kind)
    mkpath(dir)
    write_param_file(cfg, joinpath(dir, "params_used.toml"))
    return dir
end

# The folder of results_dir, for the overrides as they are or as `rename` writes them
function _results_path(cfg::AbstractDict, kind; rename=identity)
    base = CLI.short_name(cfg["_source"])
    # plot options only change how results are drawn, not which results they are
    plot_only(o) =
        startswith(o, "diagram.") || any(
            k -> startswith(o, "simulate_space.$k="),
            ("t_plot", "gif", "gif_frames", "gif_fps", "show", "colors"),
        )
    ovs = rename.(filter(!plot_only, cfg["_overrides"]))
    tag = if isempty(ovs)
        base
    else
        base * "__" * replace(join(ovs, "_"), "," => "_", r"[^A-Za-z0-9_.=+-]" => "")
    end
    # file systems allow 255 bytes for a name
    if sizeof(tag) > 200
        tag = first(tag, 180) * "_" * string(hash(tag); base=16)
    end
    return joinpath(cfg["_results_root"], tag, kind)
end

"""
    write_param_file(cfg, path; values = Dict())

Save `cfg` as a complete settings file, with `values` (parameter name =>
value) written into `[parameters]`. The model path is stored as an absolute
path so the file works from anywhere.
"""
function write_param_file(
    cfg::AbstractDict, path::AbstractString; values=Dict{String,Float64}()
)
    c = deepcopy(Dict{String,Any}(k => v for (k, v) in cfg if !startswith(k, "_")))
    if haskey(c, "model") && haskey(cfg, "_source")
        c["model"] = resolve_model_path(c["model"], dirname(cfg["_source"]))
    elseif haskey(cfg, "_model")
        c["model"] = cfg["_model"].file
    end
    c["parameters"] = Dict{String,Any}(get(c, "parameters", Dict{String,Any}()))
    for (nm, v) in values
        c["parameters"][String(nm)] = v
    end
    if haskey(c, "pipeline")
        c["pipeline"]["source"] = "current"
    end
    mkpath(dirname(path))
    open(io -> TOML.print(io, c; sorted=true), path, "w")
    return path
end

_section(cfg::AbstractDict, name) = get(cfg, name, Dict{String,Any}())
