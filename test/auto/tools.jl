# tools.jl
# What the checks (test/auto/*/check.jl) are written with: read the numbers saved from
# AUTO-07p, run Forca, and compare two numbers.

using Forca, Printf, Test

# --------------------------------------------------------------------------
# AUTO

"""
    auto_reference(folder)

The labelled points AUTO found, from `reference.toml` in `folder` (written by
`make auto-reference`), in AUTO's order: a dictionary for each, with `"type"` (`"HB"` a Hopf
point, `"LP"` a fold, `"LPC"` a fold of cycles, ...: the list is in save_reference.jl),
`"branch"` (its number) and one number for every column, by the names in the `.auto` script,
such as `"I"`, `"V"` or `"MAX V"`.
"""
auto_reference(folder) = Forca.TOML.parsefile(joinpath(folder, "reference.toml"))["points"]

"The points of one `type` (such as `\"HB\"`), in AUTO's order; of one `branch` if given."
function auto_points(points, type; branch=nothing)
    return filter(
        q -> q["type"] == type && (isnothing(branch) || q["branch"] == branch), points
    )
end

# --------------------------------------------------------------------------
# Forca

"""
    run_forca(params, overrides...)

What `forca continue PARAMS` finds, as a dictionary ([`results_dict`](@ref)), for the
parameter file examples/params/PARAMS.toml. `overrides` change settings, such as
`"continuation.dsmax=0.5"`.
"""
function run_forca(params, overrides...)
    file = joinpath(Forca.EXAMPLES_DIR, "params", params * ".toml")
    cfg = load_config(file; overrides=collect(String, overrides), results_root=mktempdir())
    return results_dict(redirect_stdout(() -> run_continuation(cfg), devnull))
end

"The points of one `type` (such as `\"hopf\"`), in order of the parameter."
function forca_points(forca, type)
    found = filter(q -> q["type"] == type, collect(values(forca["points"])))
    return sort(found; by=q -> q["param"])
end

"""
    value_at(branch, key, param)

`branch[key]` at the parameter value `param`, on the straight line between the two points
around it. For a value that the branch passes once.
"""
function value_at(branch, key, param)
    p, y = branch["param"], branch[key]
    i = only(findall(i -> (p[i] - param) * (p[i + 1] - param) <= 0, 1:(length(p) - 1)))
    s = (param - p[i]) / (p[i + 1] - p[i])
    return (1 - s) * y[i] + s * y[i + 1]
end

# --------------------------------------------------------------------------
# Comparison

"""
    compare(what, forca, auto; rtol, known=false)

Print both numbers and their relative difference, and test that it is at most `rtol`.
`known=true` marks a fault of Forca that is known and not fixed yet: the test then counts as
broken instead of failing, and the table says KNOWN. Take it away once the fault is fixed.
"""
function compare(what, forca, auto; rtol, known=false)
    difference = abs(forca - auto) / max(abs(auto), eps())
    ok = difference <= rtol
    @printf(
        "%-28s %16.9g %16.9g %12.1e %10.0e  %s\n",
        what,
        forca,
        auto,
        difference,
        rtol,
        if ok
            "ok"
        elseif known
            "KNOWN"
        else
            "DIFFERENT"
        end
    )
    if known && !ok
        @test_broken difference <= rtol
    else
        @test difference <= rtol
    end
    return nothing
end

"The header of the table that `compare` prints."
function print_header(name)
    println("\n", name)
    @printf("%-28s %16s %16s %12s %10s\n", "", "Forca", "AUTO-07p", "difference", "allowed")
    return nothing
end
