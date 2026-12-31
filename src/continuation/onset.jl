# onset.jl
# From one parameter set to the exact bifurcations around it (make onset):
# the set's steady state is followed as one parameter moves, and each value
# where a mode's growth rate crosses zero is solved for, with the critical
# wavenumber found on the continuous k axis instead of the k grid.
#
# locate_events (events.jl) scans a whole range for every state's events on
# the k grid; this starts from a known set and is accurate to ~10 digits.

const ONSET_KEYS = ("set", "vary", "range", "ranges", "n_steps", "which_state", "show")

"""
    Onset

One bifurcation reached from a parameter set by moving parameter `name`
from `from` to `param`: the critical mode's `type` (as in [`Probe`](@ref),
or `:fold` where the followed steady state disappears), its frequency `ω`
and wavenumber `k`, the steady `state` there, `unstable_above` (the mode
grows for larger values of the parameter), `others` (types of the modes
that are still unstable there; empty = the state is stable on the other
side, so this is the edge of the stable region) and `tail`, the growth rate
at the largest k (close to 0 = the instability hardly selects a wavelength).
"""
struct Onset
    name::String
    from::Float64
    param::Float64
    type::Symbol
    ω::Float64
    k::Float64
    unstable_above::Bool
    others::Vector{Symbol}
    tail::Float64
    state::Vector{Float64}
end

# k-axis of a level: the point model has only k = 0
_level_ks(L::Level) = isnothing(L.field) ? [0.0] : L.field.ks
function _leading(L::Level, u, p, k)
    return if isnothing(L.field)
        ComplexF64(leading_eigenvalue(u, L.model, p))
    else
        ComplexF64(dispersion(u, L.model, p, FieldSettings([k]))[1])
    end
end

# Wavenumbers for a level that finds the peaks of the growth rate between them: closest
# where k is small
function _few_wavenumbers(L::Level, n)
    (isnothing(L.field) || length(L.field.ks) <= n) && return L
    top = L.field.ks[end]
    return field_level(
        L.model,
        FieldSettings([top * (i / (n - 1))^2 for i in 0:(n - 1)]);
        settings=L.settings,
    )
end

# Maximum of f on [a, b] by golden-section search: returns the best x.
function _golden_max(f, a, b; tol=1e-9)
    r = (sqrt(5) - 1) / 2
    x1, x2 = b - r * (b - a), a + r * (b - a)
    f1, f2 = f(x1), f(x2)
    while b - a > tol * (1 + abs(a))
        if f1 >= f2
            b, x2, f2 = x2, x1, f1
            x1 = b - r * (b - a)
            f1 = f(x1)
        else
            a, x1, f1 = x1, x2, f2
            x2 = a + r * (b - a)
            f2 = f(x2)
        end
    end
    return f1 >= f2 ? x1 : x2
end

"""
    mode_peaks(level, u, p; continuous_k = true, only = nothing, sign_only = false)

The peak growth of each kind of mode at the steady state `u`, positive or
negative: a Dict from mode type (see [`Probe`](@ref)) to the `Probe` of the
highest local maximum of Re λ(k) of that type. With `continuous_k` a
maximum inside the k range is refined between grid points: `only` those of one mode type
if given, and with `sign_only` just those that could turn out positive while negative on the
grid.
"""
function mode_peaks(L::Level, u, p; continuous_k=true, only=nothing, sign_only=false)
    ks = _level_ks(L)
    λs = isnothing(L.field) ? [_leading(L, u, p, 0.0)] : dispersion(u, L.model, p, L.field)
    g = real.(λs)
    n = length(g)
    peaks = Dict{Symbol,Probe}()
    for i in 1:n
        (i == 1 || g[i] >= g[i - 1]) && (i == n || g[i] >= g[i + 1]) || continue
        k, λ = ks[i], λs[i]
        # a smooth peak rises above its highest grid point by less than the drops to the two
        # next to it
        clear =
            sign_only &&
            (g[i] > 0 || g[i] + 2max(g[i] - g[i - (i > 1)], g[i] - g[i + (i < n)]) < 0)
        if continuous_k &&
            1 < i < n &&
            !clear &&
            (isnothing(only) || only == _mode_type(ks, i, λ))
            kr = _golden_max(x -> real(_leading(L, u, p, x)), ks[i - 1], ks[i + 1])
            λr = _leading(L, u, p, kr)
            if real(λr) > real(λ)
                k, λ = kr, λr
            end
        end
        t = _mode_type(ks, i, λ)
        if (!haskey(peaks, t) || peaks[t].growth < real(λ))
            peaks[t] = Probe(real(λ), t, abs(imag(λ)), k)
        end
    end
    # a bulk oscillation from which Re λ rises to a static peak is another branch than that
    # peak (see unstable_modes)
    if n > 1 && g[2] > g[1] && ks[1] == 0 && _is_complex(λs[1])
        i = findfirst(i -> i == n || g[i] >= g[i + 1], 2:n) + 1
        if _mode_type(ks, i, λs[i]) == :turing
            peaks[:hopf] = Probe(g[1], :hopf, abs(imag(λs[1])), 0.0)
        end
    end
    return peaks
end

# Newton from a nearby state, plus one undamped step to push the residual to
# rounding level. Returns nothing if it fails or lands on a different state.
function _follow_state(L::Level, p, u)
    m = L.model
    w, ok = newton(m, p, u; max_iter=L.settings.max_iter, tol=L.settings.tol)
    ok && _is_admissible(m, w) && _state_distance(u, w) < 0.05 || return nothing
    δ = try
        jacobian(w, m, p) \ rhs(w, m, p)
    catch
        return w
    end
    w2 = w .- δ
    return all(isfinite, w2) && norm(rhs(w2, m, p)) <= norm(rhs(w, m, p)) ? w2 : w
end

# Solve for the zero of the growth of mode `type` between v = a (state ua)
# and b, by false position (Illinois variant), or bisection where one side has
# no peak of this type. Returns the Probe, value and state there, or nothing if
# the growth does not pass through zero (the peak merged with another one or
# changed type instead).
function _solve_onset(L::Level, p, name, type, a, b, ua; continuous_k)
    peak(v, u) =
        get(mode_peaks(L, u, set_param(p, name, v); continuous_k, only=type), type, nothing)
    growth(pr) = isnothing(pr) ? NaN : pr.growth
    u = ua
    ga = growth(peak(a, ua))
    ub = _follow_state(L, set_param(p, name, b), ua)
    isnothing(ub) && return nothing
    gb = growth(peak(b, ub))
    up = ga > 0              # NaN counts as not growing
    best, moved = nothing, 0
    for i in 1:80
        # false position, with a bisection every fourth step as a safeguard
        x = if (isnan(ga) || isnan(gb) || i % 4 == 0)
            (a + b) / 2
        else
            (a * gb - b * ga) / (gb - ga)
        end
        w = _follow_state(L, set_param(p, name, x), u)
        isnothing(w) && return nothing
        pr = peak(x, w)
        g = growth(pr)
        if !isnan(g) && (isnothing(best) || abs(g) < abs(best.probe.growth))
            best = (; probe=pr, v=x, u=w)
        end
        abs(g) <= 1e-14 && break
        if (g > 0) == up
            a, ga, u = x, g, w
            if moved == 1
                gb /= 2
            end
            moved = 1
        else
            b, gb = x, g
            if moved == -1
                ga /= 2
            end
            moved = -1
        end
        abs(b - a) <= 1e-13 * (1 + abs(a)) && break
    end
    return isnothing(best) || abs(best.probe.growth) > 1e-9 ? nothing : best
end

function _onset_at(L::Level, p, name, v0, v, u, type, ω, k, unstable_above)
    pv = set_param(p, name, v)
    ks = _level_ks(L)
    λs =
        isnothing(L.field) ? [_leading(L, u, pv, 0.0)] : dispersion(u, L.model, pv, L.field)
    others = unique([md.type for md in unstable_modes(ks, λs) if md.growth > 1e-7])
    return Onset(String(name), v0, v, type, ω, k, unstable_above, others, real(λs[end]), u)
end

"""
    OnsetWalk()

What [`find_onsets`](@ref) saw on its way, if given as `walk`: the mode types that
grow at the starting value (`growing`); every `change`, a value where a
type starts or stops growing, as `(type, value, grows above it)`, also where a
growing mode only turns into one of another type, which is no bifurcation; and the
ends `lo` and `hi` of the stretch where the steady state was followed.
"""
mutable struct OnsetWalk
    growing::Set{Symbol}
    changes::Vector{Tuple{Symbol,Float64,Bool}}
    lo::Float64
    hi::Float64
end
OnsetWalk() = OnsetWalk(Set{Symbol}(), Tuple{Symbol,Float64,Bool}[], NaN, NaN)

# Where between v = a (state u) and b mode `type` starts or stops being there, by bisection
function _type_change(L::Level, p, name, type, a, b, u; continuous_k)
    grows(v, w) = (
        q=get(
            mode_peaks(L, w, set_param(p, name, v); continuous_k, sign_only=true),
            type,
            nothing,
        );
        !isnothing(q) && q.growth > 0
    )
    before = grows(a, u)
    for _ in 1:8
        x = (a + b) / 2
        w = _follow_state(L, set_param(p, name, x), u)
        isnothing(w) && break
        grows(x, w) == before ? ((a, u) = (x, w)) : (b = x)
    end
    return (a + b) / 2
end

# Every mode type that starts or stops growing between two neighbouring points (value,
# state, peaks) of a branch: its exact onset goes to `out`, and all changes to `changes`
# (see OnsetWalk) unless that is nothing
function _crossings!(
    out, changes, L::Level, p, name, v0, (v, w, peaks), (vn, wn, pn); continuous_k
)
    for t in union(keys(peaks), keys(pn))
        before, after = (haskey(q, t) && q[t].growth > 0 for q in (peaks, pn))
        before == after && continue
        s = _solve_onset(L, p, name, t, v, vn, w; continuous_k)
        above = after == (vn > v)
        isnothing(changes) || push!(
            changes, (
                t,
                if isnothing(s)
                    _type_change(L, p, name, t, v, vn, w; continuous_k)
                else
                    s.v
                end,
                above,
            )
        )
        isnothing(s) ||
            push!(out, _onset_at(L, p, name, v0, s.v, s.u, t, s.probe.ω, s.probe.k, above))
    end
end

# A name or several, from "a,b" or a list
function _names(v)
    return if v isa AbstractVector
        String.(v)
    else
        String.(filter(!isempty, strip.(split(string(v), ','))))
    end
end

"""
    find_onsets(level, p, name, u, range; n_steps = 100, continuous_k = true, walk = OnsetWalk())

Follow the steady state `u` of parameter set `p` as parameter `name` moves
from its value in `p` down and up to the ends of `range`, and solve for
every bifurcation on the way: each zero of the peak growth rate of a bulk
(k = 0), Turing, Turing–Hopf or short-wave mode, and the fold where the
state disappears, if it does. The walk takes steps of 1/`n_steps` of the
range, so a mode that gains and loses stability within one step is missed.
Returns [`Onset`](@ref)s, nearest to the starting value first.

`continuous_k = false` keeps to the wavenumbers of the level (for a ring or
domain of given length, which only has those modes). `walk` is filled in
([`OnsetWalk`](@ref)).
"""
function find_onsets(
    L::Level, p, name, u, range; n_steps=100, continuous_k=true, walk=OnsetWalk()
)
    lo, hi = minmax(range...)
    v0 = Float64(getproperty(p, Symbol(name)))
    lo <= v0 <= hi || error("$name = $v0 is outside its range [$lo, $hi]")
    h0 = (hi - lo) / n_steps
    out = Onset[]
    for (dir, stop) in ((1, hi), (-1, lo))
        v, w, h = v0, u, h0
        peaks = mode_peaks(L, w, p; continuous_k, sign_only=true)
        if dir == 1
            walk.growing = Set(t for (t, q) in peaks if q.growth > 0)
        end
        while dir * (stop - v) > 0
            vn = dir * (stop - v) <= h ? stop : v + dir * h
            wn = _follow_state(L, set_param(p, name, vn), w)
            if isnothing(wn)
                h /= 2
                h > 1e-13 * (1 + abs(v)) && continue
                # no neighbouring state however small the step: a fold if an eigenvalue
                # vanishes
                pv = set_param(p, name, v)
                if minimum(abs, eigvals(jacobian(w, L.model, pv))) < 1e-3
                    filter!(
                        o -> !(o.type == :real && abs(o.param - v) < 1e-6 * (1 + abs(v))),
                        out,
                    )
                    push!(out, _onset_at(L, p, name, v0, v, w, :fold, 0.0, 0.0, dir < 0))
                else
                    @warn "Lost the steady state at $name = $v (not a fold: a variable reached the edge of its allowed values?)"
                end
                break
            end
            pn = mode_peaks(L, wn, set_param(p, name, vn); continuous_k, sign_only=true)
            _crossings!(
                out, walk.changes, L, p, name, v0, (v, w, peaks), (vn, wn, pn); continuous_k
            )
            v, w, peaks = vn, wn, pn
            h = min(2h, h0)
        end
        dir == 1 ? (walk.hi = v) : (walk.lo = v)
    end
    return sort!(out; by=o -> abs(o.param - v0))
end

# --------------------------------------------------------------------------
# make onset

# A section of the config, with unknown settings refused
function _checked_section(cfg, name, known)
    sec = _section(cfg, name)
    bad = setdiff(keys(sec), known)
    isempty(bad) || error(
        "Unknown [$name] setting(s): $(join(sort(collect(bad)), ", ")). Known: $(join(known, ", "))",
    )
    return sec
end
onset_settings(cfg) = _checked_section(cfg, "onset", ONSET_KEYS)

"""
    use_set!(cfg, spec)

Put parameter set `spec` into `cfg`: "bank:name"
([`use_bank_entry!`](@ref)) or "label:number" of sets_by_regime.toml
([`pick_regime_set`](@ref)). Parameter overrides from the command line apply
on top. Returns a description of where the set came from.
"""
function use_set!(cfg, spec)
    if startswith(spec, "bank:")
        _, file = use_bank_entry!(cfg, spec[6:end])
        return "bank set \"$(spec[6:end])\" of $file"
    end
    vals, label, num, file = pick_regime_set(cfg, spec)
    merge!(cfg["parameters"], vals)
    apply_overrides!(cfg, _parameter_overrides(cfg); record=false)
    return "$label:$num of $file"
end

"""
    load_set(cfg, section)

The parameter set named by `set` in `section` of `cfg` ([`use_set!`](@ref);
default: the file's own `[parameters]`) and the steady state to follow from
it: the least unstable one, which gives the set its label, or number
`which_state` of the section. Returns `(model, parameters, level, state)`.
"""
function load_set(cfg, section)
    sec = _section(cfg, section)
    spec = string(get(sec, "set", ""))
    isempty(spec) || println("Set: ", use_set!(cfg, spec))
    m, p = cfg["_model"], model_params(cfg)
    L = level_from_config(
        cfg, !isempty(m.inputs) || !isempty(m.diffusion) ? "field" : "mass"
    )
    states = level_states(L, p)
    isempty(states) && error("This set has no steady state")
    probes = [level_probe(L, u, p) for u in states]
    which = Int(get(sec, "which_state", argmin([pr.growth for pr in probes])))
    1 <= which <= length(states) || error(
        "$section.which_state = $which, but the set has $(length(states)) steady state(s)",
    )
    pr = probes[which]
    println(
        "Following steady state $which of $(length(states)): ",
        pr.growth > 0 ? "unstable" : "stable",
        @sprintf(", growth %.4g (%s, k = %.4g, ω = %.4g)", pr.growth, pr.type, pr.k, pr.ω),
    )
    return m, p, L, states[which]
end

# Range each varied parameter is moved over: onset.range, else [onset.ranges], else
# [sample.ranges], else continuation.range1/range2, else ± 50 % of its value.
# Always contains the current value.
function _onset_range(cfg, name, v0; section="onset")
    cont = _section(cfg, "continuation")
    r = get(_section(cfg, section), "range", nothing)
    for sec in (
        _section(_section(cfg, "onset"), "ranges"),
        _section(_section(cfg, "sample"), "ranges"),
    )
        if isnothing(r) && haskey(sec, name)
            r = sec[name]
        end
    end
    for i in 1:2
        if isnothing(r) && get(cont, "param$i", "") == name && haskey(cont, "range$i")
            r = cont["range$i"]
        end
    end
    if isnothing(r)
        r = v0 == 0 ? (-1.0, 1.0) : minmax(0.5v0, 1.5v0)
    end
    return (min(Float64(r[1]), v0), max(Float64(r[2]), v0))
end

function _print_onsets(onsets, widths; show=20)
    @printf(
        "  %-10s %13s %18s %9s  %-12s %9s %9s  %-15s %s\n",
        "parameter",
        "set's value",
        "bifurcation at",
        "change",
        "type",
        "k_c",
        "ω_c",
        "unstable side",
        "also unstable there"
    )
    for o in first(onsets, show)
        @printf(
            "  %-10s %13.6g %18.10g %8.2f%%  %-12s %9.5g %9.5g  %-15s %s\n",
            o.name,
            o.from,
            o.param,
            100abs(o.param - o.from) / widths[o.name],
            o.type,
            o.k,
            o.ω,
            if o.type == :fold
                (o.unstable_above ? "no state below" : "no state above")
            else
                (o.unstable_above ? "above" : "below")
            end,
            isempty(o.others) ? "-" : join(o.others, ", ")
        )
    end
    return length(onsets) > show &&
           println("  … and $(length(onsets) - show) more in onsets.csv")
end

"""
    run_onset(cfg)

`make onset`: the exact bifurcations around one parameter set. `[onset]
set` is "label:number" of sets_by_regime.toml or "bank:name" (default: the
file's own `[parameters]`), and `vary` the parameter to move, a list, or
"all" (every parameter in `[onset.ranges]` or `[sample.ranges]`; the
default). Each is moved alone over its range (`range = [lo, hi]`, else `[onset.ranges]`,
`[sample.ranges]`, the continuation range, or ±50 % of its value) with
[`find_onsets`](@ref); the results are listed by how small a change reaches them, as a share
of the range. Of several steady states the least unstable one is followed (the one that
gives the set its label) unless `which_state` gives its number.

Saves onsets.csv and, for the nearest bifurcation of each parameter,
onset_<parameter>.toml: a complete parameter file sitting at the bifurcation.
In results/<name>/onset/. Returns the [`Onset`](@ref)s.
"""
function run_onset(cfg)
    oc = onset_settings(cfg)
    m, p, L, u = load_set(cfg, "onset")
    # a ring of given length or a PDE domain has only its own modes
    continuous_k =
        isnothing(m.space) &&
        Float64(get(_section(cfg, "field"), "domain_length", 0.0)) <= 0

    vary = get(oc, "vary", "all")
    names = if vary == "all"
        rs = merge(
            Dict{String,Any}(_section(_section(cfg, "sample"), "ranges")),
            _section(oc, "ranges"),
        )
        if isempty(rs)
            String[_section(cfg, "continuation")["param1"]]
        else
            sort(collect(keys(rs)))
        end
    else
        _names(vary)
    end
    for nm in names
        is_parameter(m, nm) ||
            error("onset.vary: '$nm' is not a parameter of model \"$(m.name)\"")
        isfinite(getproperty(p, Symbol(nm))) ||
            error("onset.vary: $nm is infinite in this set")
    end

    ranges = Dict(
        nm => _onset_range(cfg, nm, Float64(getproperty(p, Symbol(nm)))) for nm in names
    )
    widths = Dict(nm => r[2] - r[1] for (nm, r) in ranges)
    found = Vector{Vector{Onset}}(undef, length(names))
    n_steps = Int(get(oc, "n_steps", 100))
    Threads.@threads :dynamic for i in eachindex(names)
        found[i] = find_onsets(L, p, names[i], u, ranges[names[i]]; n_steps, continuous_k)
    end
    onsets = sort!(reduce(vcat, found); by=o -> abs(o.param - o.from) / widths[o.name])

    println()
    if isempty(onsets)
        println(
            "No bifurcation when moving ",
            join(names, ", "),
            " alone over ",
            join(("$nm [$(ranges[nm][1]), $(ranges[nm][2])]" for nm in names), ", "),
        )
    else
        println(
            "Bifurcations reached by moving one parameter, smallest change first (change = share of its range):",
        )
        _print_onsets(onsets, widths; show=Int(get(oc, "show", 20)))
        none = names[isempty.(found)]
        isempty(none) || println("  none within range for: ", join(none, ", "))
    end

    dir = results_dir(cfg, "onset")
    open(joinpath(dir, "onsets.csv"), "w") do io
        println(
            io,
            "parameter,set_value,onset,change,change_share_of_range,type,k_c,omega_c,unstable_side,other_unstable_modes,growth_at_k_max,",
            join(variable_names(m), ","),
        )
        for o in onsets
            println(
                io,
                o.name,
                ",",
                @sprintf(
                    "%.15g,%.15g,%.10g,%.6g",
                    o.from,
                    o.param,
                    o.param - o.from,
                    abs(o.param - o.from) / widths[o.name]
                ),
                ",",
                o.type,
                ",",
                @sprintf("%.8g,%.8g", o.k, o.ω),
                ",",
                o.unstable_above ? "above" : "below",
                ",",
                join(o.others, "+"),
                ",",
                @sprintf("%.6g", o.tail),
                ",",
                join((@sprintf("%.12g", x) for x in o.state), ","),
            )
        end
    end
    # a parameter file at each parameter's nearest bifurcation, without the set it came from
    plain = Dict{String,Any}(k => v for (k, v) in cfg if k != "onset")
    for os in found
        isempty(os) || write_param_file(
            plain,
            joinpath(dir, "onset_$(os[1].name).toml");
            values=Dict(os[1].name => os[1].param),
        )
    end
    println("Saved results in ", dir)
    return onsets
end
