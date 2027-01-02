# branches.jl
# Everything that branches off along one parameter, found, named and followed
# (forca continue all | pattern | cycle | wave):
#
#   1. every branch of steady states (continuation.jl), with the growth rate of
#      every kind of mode along it (onset.jl), so the bifurcations are exact;
#   2. a name for each bifurcation: T1, H1, F1, …
#   3. from each static Turing onset the pattern (patterns/), from each bulk Hopf
#      the limit cycle; from a Turing–Hopf onset the travelling wave (waves/), with continue wave only;
#      anything else is listed but not followed.

"""
The letter of each kind of bifurcation in its name; the number counts them in order of the
parameter.
"""
const POINT_LETTERS = Dict(
    :turing => "T",
    :hopf => "H",
    :turing_hopf => "TH",
    :fold => "F",
    :real => "B",
    :short_wave => "SW",
    :local => "L",
)

"""
    SteadyBranch

A branch of steady states in order along it: parameter `values`, `states`, the largest
`growths` of any mode there, and the [`Onset`](@ref)s on it.
"""
struct SteadyBranch
    values::Vector{Float64}
    states::Vector{Vector{Float64}}
    growths::Vector{Float64}
    onsets::Vector{Onset}
    source::Any                 # the BifurcationKit branch
end

"""
    NamedPoint

A bifurcation with its `name` (such as `T1`), the number of the steady `branch` it is on,
and the `onset`.
"""
struct NamedPoint
    name::String
    branch::Int
    onset::Onset
end

# The steps of a branch to look at: at most 1/n of the range apart and close enough for
# Newton to go from one to the next, in stretches along which the parameter goes one way
# (they end at the folds)
function _stretches(values, states, width; n=50)
    out, i = Vector{Int}[], 1
    while i < length(values)
        dir = sign(values[i + 1] - values[i])
        j = i + 1
        while j < length(values) && sign(values[j + 1] - values[j]) == dir
            j += 1
        end
        kept = [i]
        for l in (i + 1):j
            far(l) =
                abs(values[l] - values[kept[end]]) > width / n ||
                _state_distance(states[kept[end]], states[l]) > 0.03
            l == j ? push!(kept, l) : (far(l + 1) && push!(kept, l))
        end
        dir == 0 || push!(out, kept)
        i = j
    end
    return out
end

# Points added by Newton where neighbouring ones are further than `step` apart
# (BifurcationKit takes long steps on a straight branch), or where the state changes too
# much between them: `_solve_onset` cannot follow it across a gap of 0.05
function _fill_in(m, p::Parameters, name, values, states, step)
    vs, us = Float64[], Vector{Float64}[]
    for i in eachindex(values)
        if i > 1
            n = ceil(
                Int,
                max(
                    abs(values[i] - values[i - 1]) / step,
                    _state_distance(states[i - 1], states[i]) / 0.02,
                ),
            )
            for t in (1:(n - 1)) ./ n
                v = (1 - t) * values[i - 1] + t * values[i]
                u, ok = newton(
                    m, set_param(p, name, v), (1 - t) .* states[i - 1] .+ t .* states[i]
                )
                gap = _state_distance(states[i - 1], states[i])
                if ok && _state_distance(u, states[i]) <= 2gap + 1e-6
                    push!(vs, v)
                    push!(us, u)
                end
            end
        end
        push!(vs, values[i])
        push!(us, states[i])
    end
    return vs, us
end

"""
    steady_branches(level, p, name, range; settings, steady, continuous_k = true)

Every branch of steady states of `level`'s model over `range` of parameter `name`
([`equilibrium_branches`](@ref)), with the exact values where a mode of any
wavenumber starts or stops growing. Returns [`SteadyBranch`](@ref)es.
"""
function steady_branches(
    L::Level,
    p::Parameters,
    name,
    range;
    settings=ContinuationSettings(),
    steady=L.settings,
    continuous_k=true,
)
    m, (lo, hi) = L.model, minmax(range...)
    v0 = clamp(Float64(getproperty(p, Symbol(name))), lo, hi)
    at(v) = set_param(p, name, v)
    return map(equilibrium_branches(m, p, name, (lo, hi); settings, steady)) do br
        sols = filter(s -> lo <= s.p <= hi && _is_admissible(m, s.x), br.sol)
        values, states = _fill_in(
            m,
            p,
            name,
            Float64[s.p for s in sols],
            [Vector{Float64}(s.x) for s in sols],
            (hi - lo) / 50,
        )
        kept, growths, onsets = Int[], Float64[], Onset[]
        for stretch in _stretches(values, states, hi - lo)
            peaks = Vector{Dict{Symbol,Vector{Probe}}}(undef, length(stretch))
            Threads.@threads :dynamic for i in eachindex(stretch)
                peaks[i] = ranked_peaks(
                    L,
                    states[stretch[i]],
                    at(values[stretch[i]]);
                    continuous_k,
                    sign_only=true,
                )
            end
            append!(kept, stretch)
            append!(
                growths,
                [maximum(q[1].growth for q in Base.values(pk); init=-Inf) for pk in peaks],
            )
            for i in 1:(length(stretch) - 1)
                a, b = stretch[i], stretch[i + 1]
                _crossings!(
                    onsets,
                    nothing,
                    L,
                    p,
                    name,
                    v0,
                    (values[a], states[a], peaks[i]),
                    (values[b], states[b], peaks[i + 1]);
                    continuous_k,
                )
            end
        end
        for sp in br.specialpoint
            sp.type == :fold && lo < sp.param < hi || continue
            # the branch lies below its fold
            top = count(<(sp.param), values) > count(>(sp.param), values)
            push!(
                onsets,
                _onset_at(
                    L, p, name, v0, sp.param, Vector{Float64}(sp.x), :fold, 0.0, 0.0, !top
                ),
            )
        end
        return SteadyBranch(values[kept], states[kept], growths, onsets, br)
    end
end

"""
    named_points(branches)

The bifurcations of all [`SteadyBranch`](@ref)es as [`NamedPoint`](@ref)s: letters for the
kind (T: static Turing, H: bulk Hopf, TH: Turing–Hopf, F: fold, B: branch point, SW: short
waves) and a number in order of the parameter.
"""
function named_points(branches)
    points = sort(
        [(b, o) for (b, br) in enumerate(branches) for o in br.onsets];
        by=q -> (q[2].param, q[1]),
    )
    counts = Dict{Symbol,Int}()
    return [
        begin
            counts[o.type] = get(counts, o.type, 0) + 1
            NamedPoint(string(POINT_LETTERS[o.type], counts[o.type]), b, o)
        end for (b, o) in points
    ]
end

# --------------------------------------------------------------------------
# Limit cycles

"""
    bulk_model(m, p)

Neural field `m` for states that are the same at every point: an ordinary model without
inputs whose extra variables hold the conduction delays, so its Hopf points are those of the
field at k = 0. Without finite conduction speeds it is the point model `m` itself.
"""
function bulk_model(m::Model, p::Parameters)
    isempty(m.inputs) && return m
    moving(q) = Tuple(
        (getproperty(q, inp.scale), input_speed(inp, q), shape_parameters(inp, q)) for
        inp in m.inputs
    )
    parts(q) = [
        if tf isa Number
            tf
        else
            realize(tf)
        end for tf in input_transfers(m, q, 0.0; directions=1)
    ]
    kept = Ref((moving(p), parts(p)))
    # the parameters seen last, to save even the comparison of their values
    seen = Ref{Any}((p, kept[][2]))
    # only made again when a scale, a speed or a parameter of a kernel is the parameter that
    # moves
    function current(q)
        q === seen[][1] && return seen[][2]
        found = _current(q)
        seen[] = (q, found)
        return found
    end
    function _current(q)
        key = moving(q)
        # dual numbers: the derivative with respect to that parameter
        key isa typeof(kept[][1]) || return parts(q)
        now = kept[]
        now[1] == key && return now[2]
        made = parts(q)
        # the kernel of a formula can need another number of states for another shape
        map(length ∘ last, made) == map(length ∘ last, now[2]) || error(
            "Limit cycles cannot be followed here: a kernel given as a formula changes its shape too much while its conduction speed is finite. Use c = inf, or vary another parameter",
        )
        kept[] = (key, made)
        return kept[][2]
    end
    sizes = [tf isa Number ? 0 : length(tf[2]) for tf in parts(p)]
    all(iszero, sizes) && return m
    n, ni = n_variables(m), length(sizes)
    own = [(n + sum(sizes[1:(j - 1)]; init=0) + 1):(n + sum(sizes[1:j])) for j in 1:ni]
    N = n + sum(sizes)
    inputs(x, s, tfs) =
        [tfs[j] isa Number ? tfs[j] * s[j] : dot(tfs[j][3], view(x, own[j])) for j in 1:ni]
    function rhs!(dx, x, q)
        tfs, u = current(q), x[1:n]
        s = m.source_oop(u, q)
        du = similar(dx, n)
        m.local_rhs_iip(du, u, inputs(x, s, tfs), q)
        dx[1:n] .= du
        for j in 1:ni
            if !(tfs[j] isa Number)
                dx[own[j]] .= tfs[j][1] * x[own[j]] .+ tfs[j][2] .* s[j]
            end
        end
        return dx
    end
    function jac(x, q)
        tfs, u = current(q), x[1:n]
        ψ = inputs(x, m.source_oop(u, q), tfs)
        B, S = m.input_jac_oop(u, ψ, q), m.source_jac_oop(u, q)
        J = zeros(eltype(x), N, N)
        J[1:n, 1:n] .= m.local_jac_oop(u, ψ, q)
        for j in 1:ni
            if tfs[j] isa Number
                J[1:n, 1:n] .+= tfs[j] .* B[:, j] .* permutedims(S[j, :])
            else
                A, b, c = tfs[j]
                J[own[j], own[j]] .= A
                J[own[j], 1:n] .= b .* permutedims(S[j, :])
                J[1:n, own[j]] .= B[:, j] .* permutedims(c)
            end
        end
        return J
    end
    extra = [
        StateVariable(Symbol("delay_", i), (-1.0, 1.0), false, false) for i in 1:(N - n)
    ]
    return Model(
        m.name,
        m.description,
        m.file,
        [m.variables; extra],
        m.parameter_names,
        m.defaults,
        FieldInput[],
        Dict{Symbol,String}(),
        Dict{Symbol,KernelFormula}(),
        false,
        Quantity[],
        recorded_variables(m),
        m.equations,
        (x, q) -> rhs!(similar(x), x, q),
        rhs!,
        jac,
        _no_inputs,
        _no_inputs,
        _no_inputs,
        _no_inputs,
        _no_inputs,
        _no_inputs,
        q -> zeros(N, N),
        q -> zeros(N, 2N),
        false,
        (false, false),
        nothing,
        nothing,
    )
end

# The steady state u of m as one of its bulk model
function _bulk_state(m::Model, p::Parameters, u::AbstractVector)
    s = m.source_oop(u, p)
    x = copy(u)
    for (j, tf) in enumerate(input_transfers(m, p, 0.0; directions=1))
        tf isa Number && continue
        A, b, _ = realize(tf)
        append!(x, -(A \ (b .* s[j])))
    end
    return x
end

"""
    follow_cycle(level, p, name, range, point, branch; settings, folds = [])

The limit cycles that start at the bulk Hopf `point` ([`NamedPoint`](@ref)) of a
[`SteadyBranch`](@ref), the same at every place in space, conduction delays included
([`bulk_model`](@ref)): a [`CycleBranch`](@ref). Their stability is for perturbations that
are the same everywhere too. `folds` are the folds of the steady states, `(value, state)`,
where the cycles may end in a SNIC ([`cycle_end`](@ref)).
"""
function follow_cycle(
    L::Level,
    p::Parameters,
    name,
    range,
    point::NamedPoint,
    branch::SteadyBranch;
    settings=ContinuationSettings(),
    folds=[],
)
    m, o = L.model, point.onset
    if has_delays(m)
        isempty(m.inputs) || error("a field with delays x(t - tau): not supported")
        hopfs = filter(sp -> sp.type == :hopf, branch.source.specialpoint)
        isempty(hopfs) && error("no Hopf point there without space")
        sp = argmin(sp -> abs(sp.param - o.param), hopfs)
        s = dde_orbit_sweep(m, p, branch.source, sp, Symbol(name), range)
        isempty(s.values) && error("no stable limit cycle in a simulation near it")
        return s
    end
    b = bulk_model(m, p)
    n = n_variables(b)
    # a short piece of the steady branch across the Hopf point, for BifurcationKit to start
    # from
    d = 0.01 * (range[2] - range[1])
    start = o.param - d / 2
    q = set_param(p, name, start)
    u, ok = newton(m, q, o.state)
    ok || error("no steady state next to the Hopf point")
    short = opts_eq(
        (o.param - d, o.param + d),
        ContinuationSettings(; ds=d / 20, dsmax=d / 5, max_steps=200),
        n,
    )
    br = continuation(
        bifurcation_problem(
            b, b === m || n == n_variables(m) ? u : _bulk_state(m, q, u), q, name
        ),
        PALC(),
        short;
        normC=norminf,
    )
    hopfs = [j for (j, sp) in pairs(br.specialpoint) if sp.type == :hopf]
    isempty(hopfs) && error("BifurcationKit does not find the Hopf point")
    j = argmin(j -> abs(br.specialpoint[j].param - o.param), hopfs)
    return cycles_from_hopf(b, p, name, br, j, range; settings, folds)
end

# --------------------------------------------------------------------------
# Following what was found

"""
What became of a [`NamedPoint`](@ref): the pattern or cycle that starts there (or
`nothing`), and `note`, why there is none.
"""
struct Followed
    point::NamedPoint
    pattern::Union{Nothing,PatternBranch}
    cycle::Union{Nothing,CycleBranch}
    note::String
end

const NOT_FOLLOWED = Dict(
    :turing_hopf => "travelling waves: forca continue wave",
    :short_wave => "short waves: not followed",
    :local => "not followed",
    :fold => "the steady state turns round here",
    :real => "another steady state crosses here",
)

"""
    BranchMap

All that [`continue_all`](@ref) found along parameter `name`: the steady `branches`, and
every bifurcation with what was `followed`. `set` is the parameter's value in the set, and
`line` the [`ParameterLine`](@ref) if a second parameter moves with it (then `set` is the
point of the line nearest the set, on it if `set_on_line`), or `nothing`. `waves` holds the
travelling waves that were followed ([`WaveBranch`](@ref)), each with the name of the point
it starts from, or `"set"`. `searched` holds the limit cycles found by simulation, named C1,
C2, …, and `search` what was tried ([`CycleSearch`](@ref)), or `nothing`. `params` are the
parameter values of the set.
"""
struct BranchMap
    model::Model
    name::String
    range::Tuple{Float64,Float64}
    set::Float64
    branches::Vector{SteadyBranch}
    followed::Vector{Followed}
    line::Union{Nothing,ParameterLine}
    set_on_line::Bool
    waves::Vector{Pair{String,WaveBranch}}
    searched::Vector{Pair{String,CycleBranch}}
    search::Union{Nothing,CycleSearch}
    params::Parameters                 # the parameter values of the set
end

# Every branch of limit cycles that was followed, by name
function named_cycles(found::BranchMap)
    from_hopf = [f.point.name => f.cycle for f in found.followed if !isnothing(f.cycle)]
    return named_cycles([from_hopf; found.searched])
end

"""
    continue_all(level, p, name, range; kinds = (:turing, :hopf), from = String[], choose = identity,
                 continuous_k = true, settings, max_steps_pattern = 400, n_harmonics = 16, set_on_line = true,
                 search_at = Float64[], search_starts = 6, search_time = 2000.0,
                 search_from = nothing)

Find every bifurcation of the steady states over `range` of parameter `name`, name it
([`named_points`](@ref)) and follow the static pattern or limit cycle that starts there, for
the `kinds` asked for and, if given, only for the names in `from`. `choose` picks among
those that are left. With [`LinkedParameters`](@ref) `p` a second parameter moves with
`name`. Returns a [`BranchMap`](@ref).

At each of the values `search_at` of the parameter, limit cycles that are on no branch found
so far are looked for by simulation, from `search_starts` states for `search_time` time units
each, and followed ([`search_cycles`](@ref)). The state `search_from`, if given, is one of
those that the runs start from.
"""
function continue_all(
    L::Level,
    p::Parameters,
    name,
    range;
    kinds=(:turing, :hopf),
    from=String[],
    choose=identity,
    continuous_k=true,
    settings=ContinuationSettings(),
    max_steps_pattern=400,
    n_harmonics=16,
    set_on_line=true,
    search_at=Float64[],
    search_starts=6,
    search_time=2000.0,
    search_from=nothing,
)
    m = L.model
    lo, hi = Float64.(minmax(range...))
    if continuous_k
        L = _few_wavenumbers(L, 64)
    end
    branches = steady_branches(L, p, name, (lo, hi); settings, continuous_k)
    points = named_points(branches)
    listed() =
        if isempty(points)
            "nothing was found"
        else
            "found: " * join((q.name for q in points), ", ")
        end
    for f in from
        i = findfirst(q -> q.name == f, points)
        isnothing(i) && error("There is no $f along $name from $lo to $hi ($(listed()))")
        points[i].onset.type in kinds || error(
            "$f cannot be followed here: " * get(
                NOT_FOLLOWED,
                points[i].onset.type,
                "a $(TYPE_NAMES[points[i].onset.type])",
            ),
        )
    end
    wanted = choose(
        filter(q -> q.onset.type in kinds && (isempty(from) || q.name in from), points)
    )
    result = Dict{String,Followed}()

    # patterns, all from one branch together: one can end where another starts
    for (b, br) in enumerate(branches)
        ours = filter(q -> q.branch == b && q.onset.type == :turing, wanted)
        isempty(ours) && continue
        if isempty(m.inputs) || has_delays(m)
            foreach(
                q ->
                    result[q.name] = Followed(
                        q,
                        nothing,
                        nothing,
                        "patterns of this kind of model are not followed",
                    ),
                ours,
            )
            continue
        end
        # the uniform state is stable on one side
        edges = [o.param for o in br.onsets if isempty(o.others)]
        for (q, f) in zip(
            ours,
            follow_patterns(
                m,
                p,
                name,
                [q.onset for q in ours],
                (lo, hi);
                edges,
                n_harmonics,
                max_steps=max_steps_pattern,
            ),
        )
            note = f.note
            if !isnothing(f.branch)
                pattern_stability!(
                    f.branch,
                    L,
                    field_dimension(m) == 2 ? without_delays(m, p) : p;
                    n_points=30,
                )
                _uniform_growth!(f.branch, branches)
            elseif !isnan(f.ends_at)
                note =
                    "the other end of the pattern from " *
                    ours[findfirst(r -> r.onset.param == f.ends_at, ours)].name
            end
            result[q.name] = Followed(q, f.branch, nothing, note)
        end
    end
    folds = [(o.param, o.state) for br in branches for o in br.onsets if o.type == :fold]
    for q in filter(q -> q.onset.type == :hopf, wanted)
        cycle, note = try
            follow_cycle(L, p, name, (lo, hi), q, branches[q.branch]; settings, folds), ""
        catch err
            err isa InterruptException && rethrow()
            nothing,
            "the limit cycle could not be followed: " * first(sprint(showerror, err), 100)
        end
        result[q.name] = Followed(q, nothing, cycle, note)
    end
    searched, search = Pair{String,CycleBranch}[], nothing
    if !isempty(search_at)
        others, search = search_cycles(
            bulk_model(m, p),
            p,
            name,
            (lo, hi),
            [f.cycle for f in values(result) if !isnothing(f.cycle)];
            values=search_at,
            n_starts=search_starts,
            starts=(q, n, seed) -> _bulk_starts(m, q, n, seed, search_from),
            t_end=search_time,
            settings,
            folds,
        )
        searched = ["C$i" => c for (i, c) in enumerate(others)]
    end
    rest(q) = Followed(
        q, nothing, nothing, get(NOT_FOLLOWED, q.onset.type, "not followed in this run")
    )
    followed = [get(() -> rest(q), result, q.name) for q in points]
    v0 = Float64(getproperty(p, Symbol(name)))
    return BranchMap(
        m,
        String(name),
        (lo, hi),
        v0,
        branches,
        followed,
        p isa LinkedParameters ? getfield(p, :line) : nothing,
        set_on_line,
        Pair{String,WaveBranch}[],
        searched,
        search,
        p,
    )
end

# `n` states spread over the ranges of the variables, as states of the bulk model of `m`; the
# first of them is `own`, if given
function _bulk_starts(m::Model, p::Parameters, n, seed, own)
    states = collect.(eachrow(_starting_points(m, n, seed)))
    if !isnothing(own)
        states[1] = own
    end
    return isempty(m.inputs) ? states : [_bulk_state(m, p, u) for u in states]
end

# Whether a uniform state is stable at each point of a pattern's branch, whichever steady
# branch it is on (the one that the pattern starts from can end at a fold): the smallest
# growth of the steady branches there. The branch's edges become the values where that
# changes sign.
function _uniform_growth!(br::PatternBranch, branches)
    # (value, growth), with the exact onsets, where the growth is zero
    lines = map(branches) do b
        out = Tuple{Float64,Float64}[]
        for i in eachindex(b.values)
            if i > 1 && b.growths[i - 1] * b.growths[i] < 0
                x, y = minmax(b.values[i - 1], b.values[i])
                between = [
                    o.param for o in b.onsets if x <= o.param <= y && o.type != :fold
                ]
                isempty(between) ||
                    push!(out, (between[argmin(abs.(between .- b.values[i - 1]))], 0.0))
            end
            push!(out, (b.values[i], b.growths[i]))
        end
        return out
    end
    function growth(x)
        found = [
            y1 + (x2 == x1 ? 0.0 : (x - x1) / (x2 - x1)) * (y2 - y1) for l in lines for
            ((x1, y1), (x2, y2)) in zip(l[1:(end - 1)], l[2:end]) if
            min(x1, x2) <= x <= max(x1, x2)
        ]
        return isempty(found) ? NaN : minimum(found)
    end
    for q in br.points
        g = growth(q.param)
        if !isnan(g)
            q.uniform_growth = g
        end
    end
    ends = sort(unique(o.param for b in branches for o in b.onsets))
    values = [b.values for b in branches]
    d = 1e-6 * (maximum(maximum, values) - minimum(minimum, values))
    filter!(e -> (growth(e - d) < 0) != (growth(e + d) < 0), ends)
    append!(empty!(br.edges), ends)
    return br
end

# --------------------------------------------------------------------------
# Output

# branch point with stable pattern nearest to the parameter value v
function _stable_pattern_near(br::PatternBranch, v)
    c = filter(q -> q.growth < 0, br.points)
    return isempty(c) ? nothing : c[argmin([abs(q.param - v) for q in c])]
end

function _describe_pattern(io::IO, br::PatternBranch, m::Model, v0)
    r = variable_index(m, m.record[1])
    nm = br.name
    @printf(
        io, "  Static pattern with wavenumber k = %.6g (wavelength %.4g). ", br.k, 2π / br.k
    )
    println(
        io,
        if br.subcritical
            "Subcritical: small patterns are unstable, so it appears with a jump."
        else
            "Supercritical: it grows gradually from zero."
        end,
    )
    for f in br.folds
        @printf(io, "  Fold (two patterns meet and vanish) at %s = %.10g\n", nm, f)
    end
    ranges = bistable_ranges(br)
    isempty(ranges) && println(
        io,
        if isempty(br.warning)
            "  No hysteresis: no stable static pattern where the uniform state is stable."
        else
            "  No hysteresis found, but see the warning."
        end,
    )
    for (lo, hi) in ranges
        @printf(
            io,
            "  Hysteresis: the uniform state and the pattern are both stable for %s from %.8g to %.8g.\n",
            nm,
            lo,
            hi
        )
    end
    !isempty(ranges) &&
        field_dimension(m) == 1 &&
        println(
            io,
            "  (Stable to perturbations of the pattern's own period. Longer ones, which can change the number of stripes, are tested by continue pattern.)",
        )
    q = _stable_pattern_near(br, v0)
    if isnothing(q)
        println(
            io,
            if isempty(br.warning)
                "  No stable static pattern on this branch."
            else
                "  No stable static pattern found on this branch, but see the warning."
            end,
        )
    else
        @printf(
            io,
            "  Stable pattern nearest the set (%s = %.6g, set %.6g): %s from %.5g to %.5g; uniform state at the onset: %.5g.\n",
            nm,
            q.param,
            v0,
            m.record[1],
            extrema(q.U[:, r])...,
            br.uniform[r]
        )
        bend = maximum(
            filter(!isnan, [x.bending for x in br.points if x.growth < 0]); init=0.0
        )
        bend > 0 && @printf(
            io,
            "  Stripes also bend slowly in places, by a factor e in %.2g time units or more; not counted as unstable.\n",
            1 / bend
        )
    end
    return println(
        io,
        "  Followed until: ",
        br.ended,
        br.ended == SHRANK ? @sprintf(" at %s = %.6g", nm, br.points[end].param) : "",
        ".",
    )
end

# What may be missing from a branch of limit cycles because of where it stopped, or ""
function _cycle_warning(c::CycleBranch, name, range)
    # found by simulation: only stable ones, as far as they go
    (c.closed || all(iszero, c.multiplier)) && return ""
    # to nothing, at another Hopf point
    at_end = c.shrank ? "" : _end_warning(c, lastindex(c.values), name, range)
    isnan(c.found_at) && return at_end
    # a branch that was entered at a simulated cycle has another end
    at_start = c.shrank_back ? "" : _end_warning(c, 1, name, range)
    return join(filter(!isempty, [at_start, at_end]), " Also, ")
end

# The same for its end at cycle number `i`, the first or the last
function _end_warning(c::CycleBranch, i, name, (lo, hi))
    infinite(e) = e.type in (:snic, :homoclinic) && e.low == c.low[i, :]
    any(infinite, c.events) && return ""
    at, near = c.values[i], 0.01 * (hi - lo)
    value = @sprintf("%s = %.6g", name, at)
    if min(at - lo, hi - at) <= near
        is_stable(c)[i] && return ""
        return "the limit cycle was still unstable at the edge of the range, $value. It may turn round and become stable outside: try a wider --range."
    end
    swing = c.high[:, 1] .- c.low[:, 1]
    swing[i] < 0.05 * maximum(swing) && return ""      # it shrank back to a steady state
    shortest = isnan(c.found_at) ? c.period[1] : minimum(c.period)
    return "the limit cycle was followed only to $value, inside the range, so more of the branch may be missing. " *
           (
        if c.period[i] > 3 * shortest
            "Its period grew to $(round(c.period[i], sigdigits = 3)), so it may end there, but it fits neither a SNIC nor a homoclinic orbit."
        else
            "Raise --max-steps-po."
        end
    )
end

"""
    branch_warnings(found::BranchMap)

What [`continue_all`](@ref) may have missed, one sentence or two each: branches that stopped
before they turned round, at the edge of the range, at the step limit or because the solver
stopped converging, and patterns that could not be started. Also folds of cycles where the
size of the cycle is uncertain, and cycles that need a finer mesh.
"""
function branch_warnings(found::BranchMap)
    out = String[]
    for f in found.followed
        nm = f.point.name
        isnothing(f.pattern) ||
            isempty(f.pattern.warning) ||
            push!(out, "$nm: " * f.pattern.warning)
        startswith(f.note, NOT_STARTED) && push!(out, "$nm: " * f.note)
    end
    for q in named_cycles(found)
        w = _cycle_warning(q.cycle, found.name, found.range)
        # after a period doubling the cycles are most often still unstable at the edge
        doubles = !isempty(q.parent) || !isempty(q.cycle.doubled)
        isempty(w) ||
            (doubles && startswith(w, "the limit cycle was still unstable")) ||
            push!(out, "$(q.name): " * w)
        q.cycle.coarse &&
            push!(out, "$(q.name): " * chopprefix(_describe_mesh(q.cycle), "warning: "))
        for (i, e) in enumerate(q.cycle.events)
            e.type in (:fold, :homoclinic) && haskey(q.cycle.notes, i) || continue
            push!(out, "$(q.points[i]): " * chopprefix(q.cycle.notes[i], "warning: "))
        end
    end
    for (nm, w) in found.waves
        isempty(w.warning) || push!(out, "$nm: " * w.warning)
    end
    isnothing(found.search) || append!(out, found.search.notes)
    return out
end

function _describe_cycle(io::IO, q, m::Model, name)
    c = q.cycle
    i = argmax(c.high[:, 1] .- c.low[:, 1])
    if isnan(c.found_at)
        @printf(
            io,
            "  Limit cycles for %s from %.6g to %.6g, period %.4g at the %s and %.4g at the end of the branch.\n",
            name,
            extrema(c.values)...,
            c.period[1],
            isempty(q.parent) ? "Hopf point" : "period doubling",
            c.period[end]
        )
    else
        @printf(
            io,
            "  Limit cycles for %s from %.6g to %.6g, period from %.4g to %.4g.\n",
            name,
            extrema(c.values)...,
            extrema(c.period)...
        )
        println(
            io,
            if c.closed
                "  An isola: the branch is closed, it comes back to where it began."
            else
                "  Followed both ways from the simulated cycle. The branch does not close."
            end,
        )
    end
    @printf(
        io,
        "  Largest swing of %s: from %.5g to %.5g, at %s = %.6g.\n",
        m.record[1],
        c.low[i, 1],
        c.high[i, 1],
        name,
        c.values[i]
    )
    if c.refined > 0 && !c.coarse
        println(io, "  ", uppercasefirst(_describe_mesh(c)), ".")
    end
    for a in c.abrupt
        println(io, "  ", uppercasefirst(describe_abrupt(a, c, name, m.record)), ".")
    end
    s = is_stable(c)
    println(
        io,
        if all(s)
            "  Stable"
        elseif any(s)
            "  Stable on part of the branch"
        else
            "  Unstable"
        end,
        if isempty(m.inputs)
            "."
        else
            ", for changes that are the same at every point in space; others are not tested."
        end,
    )
    for (i, e) in enumerate(c.events)
        why = if e.type == :snic
            ": the cycles end on the saddle-node of the steady state there, and their period grows like 1/√distance."
        elseif e.type == :homoclinic
            ": the cycles end on a saddle, and their period grows like −log(distance)." *
            (haskey(c.notes, i) ? " " * uppercasefirst(c.notes[i]) : "")
        elseif e.type == :pd
            " ($(q.points[i]))" * (haskey(c.notes, i) ? ": " * c.notes[i] : "")
        elseif haskey(c.notes, i)
            ": " * c.notes[i]
        else
            ""
        end
        @printf(
            io,
            "  %s at %s = %.6g%s\n",
            uppercasefirst(PO_LABELS[e.type]),
            name,
            e.value,
            why
        )
    end
end

function describe_branches(io::IO, found::BranchMap)
    m = found.model
    where_ = if isempty(m.inputs)
        ""
    elseif field_dimension(m) == 2
        " in 2D"
    else
        " in 1D"
    end
    @printf(
        io,
        "Found along %s from %.6g to %.6g%s, on %d branch%s of steady states:\n",
        found.name,
        found.range...,
        where_,
        length(found.branches),
        length(found.branches) == 1 ? "" : "es"
    )
    l = found.line
    if !isnothing(l)
        lo, hi = found.range
        println(
            io,
            "Along a line: ",
            l.names[2],
            " moves with ",
            l.names[1],
            @sprintf(", from %.6g to %.6g.", second_value(l, lo), second_value(l, hi)),
            if found.set_on_line
                ""
            else
                @sprintf(
                    " The set is not on it; the nearest point is %s = %.6g, %s.",
                    found.name,
                    found.set,
                    _second_text(l, found.set)
                )
            end,
        )
    end
    isempty(found.followed) && println(io, "  no bifurcation")
    for f in found.followed
        o = f.point.onset
        @printf(io, "  %-4s %14.8g  %-32s", f.point.name, o.param, TYPE_NAMES[o.type])
        isnothing(l) || print(io, " ", _second_text(l, o.param))
        o.k > 0 && @printf(io, " k = %.4g", o.k)
        o.ω > 0 && @printf(io, " ω = %.4g", o.ω)
        println(
            io,
            if isnothing(f.pattern) &&
                isnothing(f.cycle) &&
                !any(w -> w.first == f.point.name, found.waves)
                "  ($(f.note))"
            else
                ""
            end,
        )
    end
    if !isempty(m.inputs) &&
        isempty(found.waves) &&
        !any(f -> f.point.onset.type == :turing, found.followed)
        println(
            io,
            "  No Turing point here, so no pattern was followed. A stable pattern can still exist beside a stable uniform state;",
            "\n  forca continue two-par shows where (region Bistability).",
        )
    end
    for f in found.followed
        isnothing(f.pattern) && continue
        println(io, "\nFrom ", f.point.name, ":")
        _describe_pattern(io, f.pattern, m, found.set)
    end
    for q in named_cycles(found)
        on = isempty(q.parent) ? "" : ", on the cycles from $(q.parent)"
        if isnan(q.cycle.found_at)
            println(io, "\nFrom ", q.name, on, ":")
        else
            @printf(
                io,
                "\n%s, found by simulation at %s = %.6g:\n",
                q.name,
                found.name,
                q.cycle.found_at
            )
        end
        _describe_cycle(io, q, m, found.name)
    end
    for (nm, w) in found.waves
        println(io, "\nFrom ", nm == "set" ? "the wave at the set" : nm, ":")
        _describe_wave(io, w, m, found.set, found.range)
    end
    isnothing(found.search) || _describe_search(io, found)
    return _print_warnings(io, branch_warnings(found))
end

# What the search by simulation did and found
function _describe_search(io::IO, found::BranchMap)
    s = found.search::CycleSearch
    ends = [
        "$(s.cycle) ended on a limit cycle",
        "$(s.steady) on a steady state",
        "$(s.unsettled) on neither (chaos, a torus, or a slow approach)",
        "$(s.lost) ran away",
    ]
    shown = [true, true, s.unsettled > 0, s.lost > 0]
    println(
        io,
        "\nSearched for other limit cycles by simulation at ",
        found.name,
        " = ",
        join((@sprintf("%.6g", v) for v in s.values), ", "),
        ", $(s.n_starts) run$(s.n_starts == 1 ? "" : "s") each: ",
        join(ends[shown], ", "),
        ".",
    )
    names = join(first.(found.searched), ", ")
    println(
        io,
        "  ",
        isempty(names) ? "None found" : "Found $names",
        " apart from the cycles that were followed already.",
        " There can be more: a run finds only stable cycles, and only those its start leads to.",
    )
    return nothing
end

"The lines `Warning: …` that end a summary; the browser app shows them above the diagram."
function _print_warnings(io::IO, warnings)
    isempty(warnings) || println(io)
    return foreach(w -> println(io, "Warning: ", w), warnings)
end

function save_branches(found::BranchMap, dir)
    m, name, rec = found.model, found.name, found.model.record
    line = found.line
    idx = [variable_index(m, r) for r in rec]
    open(joinpath(dir, "points.csv"), "w") do io
        println(
            io,
            "point,type,branch,$name,k,omega,unstable_side,followed,",
            join(variable_names(m), ","),
            isnothing(found.line) ? "" : ",$(found.line.names[2])",
        )
        for f in found.followed
            o = f.point.onset
            @printf(
                io,
                "%s,%s,%d,%.12g,%.8g,%.8g,%s,%s,",
                f.point.name,
                o.type,
                f.point.branch,
                o.param,
                o.k,
                o.ω,
                o.unstable_above ? "above" : "below",
                if !isnothing(f.pattern)
                    "pattern"
                elseif !isnothing(f.cycle)
                    "cycle"
                elseif any(w -> w.first == f.point.name, found.waves)
                    "wave"
                else
                    "no"
                end
            )
            println(
                io,
                join((@sprintf("%.12g", x) for x in o.state), ","),
                if isnothing(line)
                    ""
                else
                    @sprintf(",%.12g", second_value(line, o.param))
                end,
            )
        end
    end
    if !isnothing(found.line)
        open(joinpath(dir, "line.csv"), "w") do io
            println(io, join(found.line.names, ","))
            return foreach(q -> println(io, join(q, ",")), (found.line.from, found.line.to))
        end
    end
    open(joinpath(dir, "steady.csv"), "w") do io
        println(io, "branch,$name,", join(rec, ","), ",growth")
        for (b, br) in enumerate(found.branches),
            (v, u, g) in zip(br.values, br.states, br.growths)

            println(io, b, ",", v, ",", join((u[i] for i in idx), ","), ",", g)
        end
    end
    # folds of cycles, SNICs, ...
    open(joinpath(dir, "limit_cycle_points.csv"), "w") do io
        println(io, "from,type,$name,", join(("$(r)_min,$(r)_max" for r in rec), ","))
        for q in named_cycles(found), e in q.cycle.events
            println(
                io,
                q.name,
                ",",
                e.type,
                ",",
                e.value,
                ",",
                join((x for (l, h) in zip(e.low, e.high) for x in (l, h)), ","),
            )
        end
    end
    for f in found.followed
        isnothing(f.pattern) || _save_pattern(m, f.pattern, found.set, dir, f.point.name)
    end
    for q in named_cycles(found)
        open(joinpath(dir, "cycle_$(q.name).csv"), "w") do io
            println(
                io,
                "$name,",
                join(("$(r)_min,$(r)_max" for r in rec), ","),
                ",period,largest_multiplier,stable",
            )
            c, stable = q.cycle, is_stable(q.cycle)
            for i in eachindex(c.values)
                println(
                    io,
                    c.values[i],
                    ",",
                    join((x[i, j] for j in eachindex(rec) for x in (c.low, c.high)), ","),
                    ",",
                    c.period[i],
                    ",",
                    c.multiplier[i],
                    ",",
                    stable[i],
                )
            end
        end
    end
end

# The half-wave of a pattern and its mirror image: x and the variables (point × variable)
# over one wavelength
function _whole_wavelength(br::PatternBranch, q::PatternPoint)
    g = HalfWave(br.k, size(q.U, 1) - 1)
    return [g.x; 2π / br.k .- g.x[g.H:-1:1]], [q.U; q.U[g.H:-1:1, :]]
end

"""
Whether each pattern of a branch is stable. The growth rate is known at some of the points;
the others take the nearest.
"""
function pattern_is_stable(br::PatternBranch)
    known = findall(q -> !isnan(q.growth), br.points)
    isempty(known) && return fill(false, length(br.points))
    return [
        br.points[known[argmin(abs.(known .- i))]].growth < 0 || q.param in br.folds for
        (i, q) in enumerate(br.points)
    ]
end

# The branch, and one whole wavelength of the stable pattern nearest the set
function _save_pattern(m::Model, br::PatternBranch, v0, dir, point)
    r = variable_index(m, m.record[1])
    open(joinpath(dir, "pattern_$point.csv"), "w") do io
        println(
            io,
            "$(br.name),$(m.record[1])_min,$(m.record[1])_max,amplitude,pattern_growth,bending_growth,uniform_growth,fold",
        )
        for q in br.points
            @printf(
                io,
                "%.12g,%.8g,%.8g,%.8g,%.6g,%.6g,%.6g,%s\n",
                q.param,
                extrema(q.U[:, r])...,
                _amplitude(q.U, r),
                q.growth,
                q.bending,
                q.uniform_growth,
                q.param in br.folds
            )
        end
    end
    near = _stable_pattern_near(br, v0)
    isnothing(near) && return nothing
    xs, U = _whole_wavelength(br, near)
    open(joinpath(dir, "profile_$point.csv"), "w") do io
        println(io, "x,", join(variable_names(m), ","))
        for (x, row) in zip(xs, eachrow(U))
            println(
                io, @sprintf("%.8g", x), ",", join((@sprintf("%.10g", w) for w in row), ",")
            )
        end
    end
end

# --------------------------------------------------------------------------
# forca continue pattern | cycle | all | wave

# The stable patterns nearest the set and in the middle of every bistable range, against
# perturbations that fit n of their wavelengths
function _test_wavelengths(m::Model, p::Parameters, br::PatternBranch, v0, n)
    sheet = field_dimension(m) == 2
    if sheet
        p = without_delays(m, p)
    end
    lines = String[]
    for q in unique(
        filter(
            !isnothing,
            [
                _stable_pattern_near(br, v) for
                v in vcat(v0, [(lo + hi) / 2 for (lo, hi) in bistable_ranges(br)])
            ],
        ),
    )
        pq = set_param(p, br.name, q.param)
        if sheet
            g = _stripe_growth(m, pq, br.k, q.U; n_wavelengths=n)
            growth, bends = g.breaking, g.bending > 0
        else
            growth = maximum(pattern_growths(m, pq, br.k, q.U; n_wavelengths=n))
            bends = false
        end
        push!(
            lines,
            @sprintf(
                "  At %s = %.6g on a %s of %d wavelengths: %s (largest growth %.3g).",
                br.name,
                q.param,
                sheet ? "square" : "ring",
                n,
                if growth < 0
                    "stable" * (bends ? " apart from slow bending" : "")
                elseif sheet
                    "unstable"
                else
                    "unstable, the number of stripes would change"
                end,
                growth
            ),
        )
    end
    return lines
end

"""
    run_continue(cfg, what)

`make continue MODE=all | pattern | cycle | wave` (`what` is `:all`, `:pattern`, `:cycle` or
`:wave`): find and name every bifurcation along one parameter, and follow the static
patterns and limit cycles that start there ([`continue_all`](@ref)). From the
`continuation` section: `set` is "label:number" or "bank:name" as in [`run_onset`](@ref)
(default: the file's own `parameters`), `vary` the parameter (default `param1`) and
`range` its range (default `range1` for `param1`, else as in `run_onset`). `from` gives the
names to continue from, such as `T1` or `H1,H2`. With `line = [a1, b1, a2, b2]` and `vary =
"a,b"` two parameters move together along the straight line between those points
([`ParameterLine`](@ref)); everything is then a function of `a`, and line.csv has the two
ends.

`pattern` follows one static pattern, from the Turing onset nearest the set unless `from`
says otherwise, and tests it on a ring (1D) or square (2D) of `n_wavelengths` (6) wavelengths; `k`
gives it another wavenumber than the critical one. `cycle` follows the limit cycle of every
bulk Hopf point, and at each period doubling those of twice the period
([`cycles_from_doubling`](@ref)). `wave` follows one travelling wave on a ring, from the Turing–Hopf onset
nearest the set unless `from` says otherwise, or, where there is none in the range or with
`from = "set"`, from a wave simulated at the set ([`follow_waves!`](@ref)); `k` and
`n_wavelengths` are as for `pattern`. In a PDE model `k` is 2π divided by the length of the
domain unless given.

`cycle` and `all` can also look for limit cycles that start at no Hopf point, such as an
isola, by simulation: with `search_cycles = n` at n values spread over the range, from
`search_starts` (6) states at each, and with `from = "set"` at the value of the set, where the
`initial` state of `simulate` is one of the starts if it gives one. A run takes `t_end` of
`simulate` to settle. Those on no other branch are named C1, C2, …
([`search_cycles`](@ref)).

Saves summary.txt, results.json (everything in one file, [`save_results`](@ref)),
points.csv, steady.csv, a pattern_<name>.csv, profile_<name>.csv, cycle_<name>.csv or
wave_<name>.csv for everything followed, and diagram.png and .pdf in
results/<name>/continue-<what>/. Returns the [`BranchMap`](@ref). Except for `wave`, a PDE
model goes to [`run_space_continuation`](@ref), which follows its patterns.
"""
function run_continue(cfg::AbstractDict, what::Symbol)
    if !isnothing(cfg["_model"].space) && what != :wave
        haskey(_section(cfg, "continuation"), "line") &&
            error("--line does not work with PDE models yet")
        Int(get(_section(cfg, "continuation"), "search_cycles", 0)) > 0 &&
            error("--search-cycles does not work with PDE models yet")
        return run_space_continuation(cfg)
    end
    e = _section(cfg, "continuation")
    m, p, L, u = load_set(cfg, "continuation")
    if !isnothing(m.space) && !haskey(e, "k")
        # one wave on the domain
        e = merge(e, Dict("k" => 2π / domain_length(m, p)))
    end
    line, on_line = continuation_line(cfg), true
    if isnothing(line)
        name, range = continuation_parameter(cfg, p)
    else
        haskey(e, "range") && error("The line gives the range: leave out --range")
        name, range = String(line.names[1]), minmax(line.from[1], line.to[1])
        at, on_line = _nearest_on_line(
            line, map(nm -> Float64(getproperty(p, nm)), line.names)
        )
        p = set_param(LinkedParameters(p, line), name, at)
        println(
            "Along the line from ",
            join(
                (@sprintf("%s = %.6g", nm, x) for (nm, x) in zip(line.names, line.from)),
                ", ",
            ),
            " to ",
            join(
                (@sprintf("%s = %.6g", nm, x) for (nm, x) in zip(line.names, line.to)), ", "
            ),
            on_line ? "" : " (the set is not on it)",
        )
    end
    isnothing(name) && error(
        "Which parameter? Give --vary NAME (continuation.vary), or param1 in continuation",
    )
    what == :pattern &&
        isempty(m.inputs) &&
        error("make continue MODE=pattern needs a neural field model (field.inputs)")
    what == :wave && _check_wave_model(m)
    from = _names(get(e, "from", String[]))
    v0 = Float64(getproperty(p, Symbol(name)))
    continuous_k = Float64(get(_section(cfg, "field"), "domain_length", 0.0)) <= 0
    # the onset of this wavenumber instead
    if what in (:pattern, :wave) && haskey(e, "k")
        Float64(e["k"]) > 0 || error("continuation.k must be positive")
        L, continuous_k = field_level(
            m, FieldSettings([Float64(e["k"])]); settings=L.settings
        ),
        false
    end
    nearest(points) =
        if isempty(points)
            points
        else
            [
                argmin(
                    q -> (_state_distance(q.onset.state, u) > 1, abs(q.onset.param - v0)),
                    points,
                ),
            ]
        end
    field_dimension(m) == 2 &&
        any(inp -> isfinite(input_speed(inp, p)), m.inputs) &&
        what != :cycle &&
        println(
            "In 2D, patterns are followed without conduction delays: these do not change static patterns.",
        )
    if what == :wave
        found = continue_all(
            L,
            p,
            name,
            range;
            kinds=(),
            continuous_k,
            settings=continuation_settings(cfg),
            set_on_line=on_line,
        )
        tests = follow_waves!(found, L, p, u, e; from)
        return _save_continue(cfg, found, what, tests, p)
    end
    at_set = what in (:cycle, :all) && "set" in from
    if at_set
        from = filter(!=("set"), from)
    end
    searches = what in (:cycle, :all) ? _search_options(cfg, m, p, v0, range, at_set) : (;)
    found = continue_all(
        L,
        p,
        name,
        range;
        kinds=if what == :pattern
            (:turing,)
        elseif what == :cycle
            (:hopf,)
        else
            (:turing, :hopf)
        end,
        from,
        choose=if at_set && isempty(from)
            empty                        # only the cycles simulated at the set
        elseif what == :pattern && isempty(from)
            nearest
        else
            identity
        end,
        continuous_k,
        settings=continuation_settings(cfg),
        max_steps_pattern=Int(get(e, "max_steps_pattern", 400)),
        n_harmonics=Int(get(e, "n_harmonics", 16)),
        set_on_line=on_line,
        searches...,
    )
    tests = String[]
    if what == :pattern
        any(f -> f.point.onset.type == :turing, found.followed) || error(
            "No static Turing onset when moving $name over $range (found: $(join((f.point.name for f in found.followed), ", ")))",
        )
        for f in found.followed
            isnothing(f.pattern) || append!(
                tests,
                _test_wavelengths(m, p, f.pattern, v0, Int(get(e, "n_wavelengths", 6))),
            )
        end
    end
    return _save_continue(cfg, found, what, tests, p)
end

# The options of `continue_all` for the search for limit cycles by simulation: `at_set` at the
# value `v0` of the set, and at `search_cycles` values spread over the range
function _search_options(cfg::AbstractDict, m::Model, p::Parameters, v0, range, at_set)
    e, simulated = _section(cfg, "continuation"), _section(cfg, "simulate")
    lo, hi = Float64.(minmax(range...))
    n = Int(get(e, "search_cycles", 0))
    search_at = [lo + (i - 0.5) / n * (hi - lo) for i in 1:n]
    if at_set
        lo <= v0 <= hi ||
            error("The value of the set, $v0, is outside the range $lo to $hi")
        pushfirst!(search_at, v0)
    end
    isempty(search_at) && return (;)
    has_delays(m) && error(
        "Limit cycles cannot be looked for by simulation in a model with delays x(t - tau) yet (search_cycles, from = \"set\")",
    )
    given = at_set && initial_setting(simulated) != "steady_state"
    return (;
        search_at,
        search_starts=max(1, Int(get(e, "search_starts", 6))),
        search_time=Float64(get(simulated, "t_end", 2000.0)),
        search_from=given ? initial_state(m, p, simulated) : nothing,
    )
end

function _save_continue(cfg::AbstractDict, found::BranchMap, what, tests, p::Parameters)
    look = (; found, colors=diagram_colors(cfg))
    dir = results_dir(cfg, "continue-$what")
    describe(io) = (describe_branches(io, found); foreach(t -> println(io, t), tests))
    println()
    describe(stdout)
    open(describe, joinpath(dir, "summary.txt"), "w")
    save_branches(found, dir)
    foreach(w -> _save_wave(found.model, p, w.second, found.set, dir, w.first), found.waves)
    foreach(
        ext -> save_plot(:branches, look, joinpath(dir, "diagram.$ext")), ("png", "pdf")
    )
    _save_results_file(found, dir)
    return found
end
