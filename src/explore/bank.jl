# bank.jl
# A bank of parameter sets worth keeping: each saved under a name with its
# model, kernels, every parameter value (full precision), its linear label,
# a note, and a record of what each simulation of it did.
#
# Two files next to the settings file: bank.yaml, a shared set of examples
# kept in git and never written by Forca, and bank.local.yaml, your own sets
# and run records (git ignores it). Names are looked up in both, yours first.
# Banks written by Forca 0.1 are TOML; yours is read from there until the first set or run
# is saved, which writes everything to bank.local.yaml and leaves the old file as it is.
#
#   make bank                                   list the sets
#   make bank MODE=add NAME=… [FROM=turing:1] [NOTE="…"]
#   make bank MODE=import FILE=old-bank.yaml    copy sets from another bank file
#   make sim MODE=space SET="simulate_space.set=bank:NAME"

const BANK_KEYS = ("file", "shared", "name", "from", "note", "replace", "import")

# The path in setting `key` of the section `bank`, or `default` next to the settings file
function _bank_path(cfg::AbstractDict, key, default)
    f = String(get(_checked_section(cfg, "bank", BANK_KEYS), key, default))
    return isabspath(f) ? f : normpath(joinpath(dirname(cfg["_source"]), f))
end

"""
    bank_file(cfg)

Your own bank for this settings file, where new sets and run records go:
`bank.file` (relative to the folder of the settings file), default
`bank.local.yaml` next to the settings file (ignored by git).
"""
bank_file(cfg::AbstractDict) = _bank_path(cfg, "file", OWN_BANK)

const OWN_BANK = "bank.local.yaml"

"""
    shared_bank_file(cfg)

The shared bank of examples for this settings file, read but never written:
`bank.shared`, default `bank.yaml` next to the settings file.
"""
function shared_bank_file(cfg::AbstractDict)
    file = _bank_path(cfg, "shared", "bank.yaml")
    haskey(_section(cfg, "bank"), "shared") && return file
    return saved_file(dirname(file), "bank")
end

"""
    load_bank(file)

The bank in `file` as `Dict(name => entry)`; empty if the file does not exist. While there
is no bank.local.yaml, the sets of a bank.local.toml of an earlier Forca stand in for it.
"""
function load_bank(file)
    isfile(file) && return read_data(file)
    old = _old_own_bank(file)
    isnothing(old) && return Dict{String,Any}()
    return Dict{String,Any}(
        name => _rebase_entry(entry, old, file) for (name, entry) in read_data(old)
    )
end

# The file that holds your sets while `file`, your bank, does not exist, or nothing
function _old_own_bank(file)
    basename(file) == OWN_BANK || return nothing
    folders = [dirname(file); CLI.old_folders(dirname(file))]
    files = [saved_file(folder, splitext(OWN_BANK)[1]) for folder in folders]
    i = findfirst(isfile, files)
    return isnothing(i) ? nothing : files[i]
end

"""
    save_bank(file, bank)

Write `bank` (`Dict(name => entry)`) to `file`, sets in name order.
"""
function save_bank(file, bank)
    header = """
    # Parameter-set bank (Forca). One section per set; edit the notes freely.
    # Simulate one: make sim MODE=space PARAMS=<a settings file next to this one> SET="simulate_space.set=bank:<name>"
    """
    return write_data(file, bank; header)
end

# absolute model path of an entry read from `file`; falls back to the model's
# name (projects and examples) when the relative path no longer exists
function _entry_model(entry, file)
    path = normpath(joinpath(dirname(file), entry["model"]))
    isfile(path) && return path
    return resolve_model_path(CLI.short_name(entry["model"]), dirname(file))
end

# a copy of `entry` (read from `from`) whose model path is relative to `to`
function _rebase_entry(entry, from, to)
    e = deepcopy(entry)
    path = normpath(joinpath(dirname(from), entry["model"]))
    if !isfile(path)
        # a set whose model is gone keeps the path it had
        path = something(find_model(CLI.short_name(path), dirname(from)), path)
    end
    e["model"] = relpath(path, dirname(to))
    return e
end

# (name => (entry, file)) over both banks, yours first; a copy of yours under the old name
# of a set counts under the new one
function _all_bank_entries(cfg::AbstractDict)
    file, shared_file = bank_file(cfg), shared_bank_file(cfg)
    mine = load_bank(file)
    out = Dict{String,Tuple{Any,String}}(
        n => (e, shared_file) for (n, e) in load_bank(shared_file)
    )
    for (n, e) in mine
        now = current_set_name(cfg, n)
        now != n && haskey(mine, now) && continue
        out[now] = (e, file)
    end
    return out
end

# the name that set `name` of `bank` has now: a renamed set lists its earlier names under
# `old_names`
function _name_in_bank(bank, name)
    haskey(bank, name) && return String(name)
    for (now, entry) in bank
        name in get(entry, "old_names", String[]) && return now
    end
    return String(name)
end

"""
    current_set_name(cfg, name)

The name a bank set has now. A renamed set of the shared bank lists its
earlier names under `old_names`, and they keep working: this turns one into
the new name and leaves every other name as it is. A set of your own bank
that has the old name but other values keeps it.
"""
function current_set_name(cfg::AbstractDict, name)
    file, shared_file = bank_file(cfg), shared_bank_file(cfg)
    shared, mine = load_bank(shared_file), load_bank(file)
    now = _name_in_bank(shared, name)
    now != name &&
        haskey(mine, name) &&
        !_same_set(mine[name], file, shared[now], shared_file) &&
        return String(name)
    return now
end

function _same_set(e1, f1, e2, f2)
    return _entry_model(e1, f1) == _entry_model(e2, f2) &&
           get(e1, "kernels", Dict()) == get(e2, "kernels", Dict()) &&
           e1["parameters"] == e2["parameters"]
end

"""
    bank_add!(cfg; name, from = "", note = "", replace = false)

Save a parameter set in the bank of `cfg` ([`bank_file`](@ref)) under
`name`: the set `from` = "label:number" of sets_by_regime.yaml (as
`simulate_space.set`), or else the parameters of `cfg`. Stores the model
file, kernels, every parameter, the label from the dispersion relation now
(and the screen's label when `from` is given) and `note`. A set already in
the bank under another name is refused. Returns the entry.
"""
function bank_add!(cfg::AbstractDict; name, from="", note="", replace=false)
    isempty(name) && error("Give the set a name: make bank MODE=add NAME=…")
    occursin(r"^[A-Za-z0-9_.-]+$", name) ||
        error("Bank names may use letters, digits, '_', '-' and '.', got \"$name\"")
    file = bank_file(cfg)
    bank = load_bank(file)
    haskey(bank, name) &&
        !replace &&
        error("\"$name\" is already in $file (bank.replace=true to overwrite)")
    shared = shared_bank_file(cfg)
    haskey(load_bank(shared), name) &&
        !haskey(bank, name) &&
        !replace &&
        error("\"$name\" is a shared example in $shared; choose another name")
    m, p = cfg["_model"], model_params(cfg)
    source, screen = "parameters of $(basename(cfg["_source"]))", ""
    if !isempty(from)
        vals, screen, num, sfile = pick_regime_set(cfg, from)
        for (nm, v) in vals
            p = set_param(p, nm, v)
        end
        source = "$screen:$num of $sfile"
    end
    params = Dict(String(k) => Float64(getproperty(p, k)) for k in user_parameters(m))
    model_path = resolve_model_path(cfg["model"], dirname(cfg["_source"]))
    kern = Dict(k => v for (k, v) in _section(cfg, "field") if startswith(k, "kernel"))
    probe = Dict{String,Any}("model" => model_path, "parameters" => params)
    if !isempty(kern)
        probe["kernels"] = kern
    end
    for (other, (e, f)) in _all_bank_entries(cfg)
        other == name && continue
        _same_set(e, f, probe, "/") && error("This set is already in $f as \"$other\"")
    end
    level = is_spatial(m) ? "space" : "point"
    label = regime(level_from_config(cfg, level), p).label
    entry = Dict{String,Any}(
        "model" => relpath(model_path, dirname(file)),
        "label" => label,
        "note" => String(note),
        "added" => Libc.strftime("%Y-%m-%d", time()),
        "source" => source,
        "parameters" => params,
        "runs" => Any[],
    )
    if !isempty(screen)
        entry["screen_label"] = screen
    end
    if !isempty(kern)
        entry["kernels"] = kern
    end
    bank[name] = entry
    save_bank(file, bank)
    println("Saved \"$name\" ($label) in $file")
    return entry
end

"""
    bank_entry(cfg, name)

The bank entry `name`: from your bank ([`bank_file`](@ref)) or else the
shared one ([`shared_bank_file`](@ref)). An old name of a renamed set works
too ([`current_set_name`](@ref)). Returns `(entry, file)`.
"""
function bank_entry(cfg::AbstractDict, name)
    name = current_set_name(cfg, name)
    for file in (bank_file(cfg), shared_bank_file(cfg))
        bank = load_bank(file)
        haskey(bank, name) && return bank[name], file
    end
    names = sort(collect(keys(_all_bank_entries(cfg))))
    return error(
        if isempty(names)
            "No bank sets for this settings file (make bank MODE=add NAME=… first)"
        else
            "No \"$name\" in $(bank_file(cfg)) or $(shared_bank_file(cfg)). Sets: $(join(names, ", "))"
        end,
    )
end

"""
    use_bank_entry!(cfg, name)

Load bank set `name` into `cfg`: its model, kernels and every parameter
(parameter overrides such as `SET="kappa=2.0"` still apply on top). Returns `(entry, file)`.
"""
function use_bank_entry!(cfg::AbstractDict, name)
    entry, file = bank_entry(cfg, name)
    now = current_set_name(cfg, name)
    now == name || println("The set \"$name\" is now called \"$now\"")
    cfg["model"] = _entry_model(entry, file)
    f = get!(cfg, "field", Dict{String,Any}())
    for k in collect(keys(f))
        startswith(k, "kernel") && delete!(f, k)
    end
    merge!(f, get(entry, "kernels", Dict()))
    cfg["parameters"] = Dict{String,Any}(entry["parameters"])
    # parameter overrides from the command line still apply on top of the set
    for ov in cfg["_overrides"]
        key, val = strip.(split(ov, '='; limit=2))
        occursin('.', key) && !startswith(key, "parameters.") && continue
        key == "model" && continue
        cfg["parameters"][replace(key, "parameters." => "")] = _parse_value(val)
    end
    _load_model!(cfg)
    return entry, file
end

"""
    bank_record_run!(cfg, name, run)

Append `run` (a Dict: what a simulation of bank set `name` did) to its
`runs` in your bank. A shared example is first copied into your bank, so
the shared file is never written. Runs recorded under an old name of the set
([`current_set_name`](@ref)) move to the new one.
"""
function bank_record_run!(cfg::AbstractDict, name, run)
    file = bank_file(cfg)
    bank = load_bank(file)
    now = current_set_name(cfg, name)
    earlier = Any[]
    for old in filter(n -> n != now && current_set_name(cfg, n) == now, collect(keys(bank)))
        append!(earlier, get(pop!(bank, old), "runs", Any[]))
    end
    name = now
    if !haskey(bank, name)
        entry, from = bank_entry(cfg, name)
        bank[name] = _rebase_entry(entry, from, file)
        delete!(bank[name], "old_names")
    end
    # a new list: an empty one read from TOML can have a type that nothing can be added to
    # (Julia 1.11)
    bank[name]["runs"] = Any[earlier; get(bank[name], "runs", Any[]); run]
    save_bank(file, bank)
    return file
end

"""
    list_bank(cfg; io = stdout)

Print the sets of both banks: name, label, model, the last simulation and
the note; shared examples are marked.
"""
function list_bank(cfg::AbstractDict; io=stdout)
    entries = _all_bank_entries(cfg)
    mine, shared = bank_file(cfg), shared_bank_file(cfg)
    if isempty(entries)
        println(io, "No bank sets yet (make bank MODE=add NAME=…). Yours go in $mine")
        return entries
    end
    println(
        io,
        "$(length(entries)) set(s): yours in $(isfile(mine) ? mine : something(_old_own_bank(mine), mine))",
        isfile(shared) ? ", examples in $shared" : "",
    )
    for name in sort(collect(keys(entries)))
        e, f = entries[name]
        runs = get(e, "runs", Any[])
        last = if isempty(runs)
            "not simulated"
        else
            "last run: $(runs[end]["end_state"]) (n_x = $(runs[end]["n_x"]), t_end = $(runs[end]["t_end"]))"
        end
        println(
            io,
            "  ",
            rpad(name, 24),
            rpad(get(e, "label", ""), 22),
            rpad(basename(e["model"]), 26),
            f == shared ? "[example] " : "",
            last,
        )
        isempty(get(e, "note", "")) || println(io, "  ", " "^24, e["note"])
    end
    return entries
end

"""
    bank_import!(cfg, file)

Copy every set in the bank `file` (e.g. an old bank.toml with your own
entries) into your bank, with its runs. Sets already there, or identical to
a shared example, are skipped. Returns the names copied.
"""
function bank_import!(cfg::AbstractDict, file)
    isfile(file) || error("No bank file $file")
    mine = bank_file(cfg)
    bank = load_bank(mine)
    shared_file = shared_bank_file(cfg)
    shared = load_bank(shared_file)
    copied = String[]
    for (name, e) in sort(collect(load_bank(file)))
        now = _name_in_bank(shared, name)
        if haskey(shared, now) &&
            _same_set(e, file, shared[now], shared_file) &&
            isempty(get(e, "runs", Any[]))
            continue                                 # the unchanged shipped example
        end
        if haskey(bank, name)
            println("  skipped \"$name\": already in $mine")
            continue
        end
        bank[name] = _rebase_entry(e, file, mine)
        push!(copied, name)
    end
    save_bank(mine, bank)
    println(
        "Copied $(length(copied)) set(s) into $mine",
        isempty(copied) ? "" : ": $(join(copied, ", "))",
    )
    return copied
end

"`make bank` (list)."
run_bank_list(cfg::AbstractDict) = list_bank(cfg)

"""
`make bank MODE=add`: [`bank_add!`](@ref) with `bank.name`, `bank.from`, `bank.note`,
`bank.replace`.
"""
function run_bank_add(cfg::AbstractDict)
    bc = _section(cfg, "bank")
    return bank_add!(
        cfg;
        name=string(get(bc, "name", "")),
        from=string(get(bc, "from", "")),
        note=string(get(bc, "note", "")),
        replace=Bool(get(bc, "replace", false)),
    )
end

"`make bank MODE=import FILE=…`: [`bank_import!`](@ref) of `bank.import`."
function run_bank_import(cfg::AbstractDict)
    f = String(get(_section(cfg, "bank"), "import", ""))
    isempty(f) && error(
        "Give the bank file to copy from: make bank MODE=import FILE=path/to/bank.yaml"
    )
    return bank_import!(cfg, isabspath(f) ? f : abspath(f))
end
