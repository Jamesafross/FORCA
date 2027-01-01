# output.jl
# What forca continue wave prints and saves.

"""
    wave_is_stable(br::WaveBranch)

Which waves of a branch are stable, after [`wave_stability!`](@ref). A point takes the
answer of the nearest one between the same folds whose growth rate is clearly not zero
(above 1e-3 or below -1e-3), since close to an onset or a fold the sign is not reliable. A
fold is the edge of a stable stretch, and so is a place where a smooth disturbance starts to
grow (`br.changes`).
"""
function wave_is_stable(br::WaveBranch)
    pts = br.points
    out = falses(length(pts))
    at_fold = [q.param in br.folds for q in pts]
    # which stretch between folds and changes of stability a point is on
    ends = Int.(at_fold)
    for c in br.changes
        c.kind == :growth || continue
        between = filter(1:(length(pts) - 1)) do i
            lo, hi = minmax(pts[i].param, pts[i + 1].param)
            return lo <= c.param <= hi
        end
        if !isempty(between)
            ends[argmin(i -> abs(pts[i].speed - c.speed), between) + 1] += 1
        end
    end
    piece = cumsum(ends)
    known = [i for (i, q) in enumerate(pts) if !isnan(q.growth) && !at_fold[i]]
    clear = filter(i -> abs(pts[i].growth) >= 1e-3, known)
    for i in eachindex(pts)
        at_fold[i] && continue
        for c in (
            filter(j -> piece[j] == piece[i], clear),
            filter(j -> piece[j] == piece[i], known),
            known,
        )
            isempty(c) && continue
            out[i] = pts[i].lock <= 0 && pts[c[argmin(abs.(c .- i))]].growth < 1e-3
            break
        end
    end
    for i in findall(at_fold)
        out[i] = any(l -> 1 <= l <= length(pts) && out[l], (i - 1, i + 1))
    end
    return out
end

# The wave of a branch nearest to the parameter value v, a stable one if there is any there
function _wave_near(br::WaveBranch, v)
    isempty(br.points) && return nothing
    st = wave_is_stable(br)
    pick(c) = c[argmin([abs(br.points[i].param - v) for i in c])]
    good = findall(st)
    return br.points[isempty(good) ? pick(eachindex(br.points)) : pick(good)]
end

# Smallest and largest value of core variable a over the wave, also between its points
_wave_extrema(q::WavePoint, a) = extrema(_resample(q.U[:, a:a], max(400, size(q.U, 1))))

function _describe_wave(io::IO, br::WaveBranch, m::Model, v0, range)
    nm, r = br.name, findfirst(==(variable_index(m, m.record[1])), br.split.core)
    @printf(
        io,
        "  Travelling wave with wavenumber k = %.6g (wavelength %.4g). ",
        br.k,
        2π / br.k
    )
    println(
        io,
        if isnan(br.onset)
            "Followed both ways from the wave at the set."
        elseif br.subcritical
            "Subcritical: small waves are unstable, so it appears with a jump."
        else
            "Supercritical: it grows gradually from zero."
        end,
    )
    for f in br.folds
        q = br.points[findfirst(q -> q.param == f, br.points)]
        @printf(
            io,
            "  Fold (two waves meet and vanish) at %s = %.10g, speed %.5g\n",
            nm,
            f,
            q.speed
        )
    end
    st = wave_is_stable(br)
    for stretch in _stretches(st)
        i, j = extrema(stretch)
        i < j || continue
        # up to the change of stability next to it, if there is one
        edge(l, n) =
            if 1 <= n <= length(st)
                _change_between(br, br.points[l].param, br.points[n].param)
            else
                br.points[l].param
            end
        @printf(
            io,
            "  Stable for %s from %.6g to %.6g, speed %.4g to %.4g (tested on a ring of one wavelength).\n",
            nm,
            clamp.(minmax(edge(i, i - 1), edge(j, j + 1)), range...)...,
            extrema(q.speed for q in br.points[i:j])...
        )
    end
    any(st) || println(io, "  No stable wave on this branch.")
    foreach(c -> _describe_wave_change(io, br, c), br.changes)
    q = _wave_near(br, v0)
    if !isnothing(q)
        @printf(
            io,
            "  %s nearest the set (%s = %.6g, set %.6g): speed %.6g, period at a point %.5g, %s from %.5g to %.5g.\n",
            any(st) ? "Stable wave" : "Wave",
            nm,
            q.param,
            v0,
            q.speed,
            2π / br.k / q.speed,
            m.record[1],
            _wave_extrema(q, r)...
        )
        isfinite(q.lock) && @printf(
            io, "  There neighbouring points fall into step at rate %.4g.\n", -q.lock
        )
    end
    return println(
        io,
        "  Followed until: ",
        br.ended,
        br.ended == WAVE_SHRANK ? @sprintf(" at %s = %.6g", nm, br.points[end].param) : "",
        ".",
    )
end
# The runs of `true` in `st`, as ranges
function _stretches(st)
    starts = [i for i in eachindex(st) if st[i] && (i == 1 || !st[i - 1])]
    ends = [i for i in eachindex(st) if st[i] && (i == length(st) || !st[i + 1])]
    return [i:j for (i, j) in zip(starts, ends)]
end

function _describe_wave_change(io::IO, br::WaveBranch, c::WaveChange)
    if c.kind == :unlock
        @printf(
            io,
            "  Neighbouring points unlock (%s) at %s = %.6g, speed %.5g: beyond it they no longer fall into step, and the smooth wave is unstable.\n",
            join(br.variables, ", "),
            br.name,
            c.param,
            c.speed
        )
        return nothing
    end
    how = if isnan(c.ω)
        ""
    elseif c.ω < 1e-6
        " (it does not oscillate)"
    else
        @sprintf(" (it oscillates with ω = %.4g in the moving frame)", c.ω)
    end
    @printf(
        io,
        "  A smooth disturbance starts to grow at %s = %.6g, speed %.5g%s.\n",
        br.name,
        c.param,
        c.speed,
        how
    )
    return nothing
end

# the change of stability or fold between two parameter values, else the first of them
function _change_between(br::WaveBranch, a, b)
    lo, hi = minmax(a, b)
    at = [[c.param for c in br.changes]; br.folds]
    i = findfirst(x -> lo - 1e-9 <= x <= hi + 1e-9, at)
    return isnothing(i) ? a : at[i]
end

# The branch, and one wavelength of the wave nearest the set
function _save_wave(m::Model, p::Parameters, br::WaveBranch, v0, dir, point)
    rec = [
        (r, findfirst(==(variable_index(m, r)), br.split.core)) for
        r in recorded_variables(m)
    ]
    filter!(x -> !isnothing(x[2]), rec)
    write_csv(
        joinpath(dir, "wave_$point.csv"),
        [
            "$(br.name),speed"
            ["$(r)_min,$(r)_max" for (r, _) in rec]
            "wave_growth,local_growth,stable,fold,harmonics"
        ],
        (
            [
                sig(q.param, 12)
                sig(q.speed, 10)
                [join(sig.(_wave_extrema(q, a), 8), ",") for (_, a) in rec]
                sig(q.growth, 6)
                sig(isfinite(q.lock) ? q.lock : NaN, 6)
                stable
                q.param in br.folds
                size(q.U, 1) ÷ 2
            ] for (q, stable) in zip(br.points, wave_is_stable(br))
        ),
    )
    write_csv(
        joinpath(dir, "wave_changes_$point.csv"),
        ["kind", br.name, "speed", "omega"],
        ((c.kind, sig(c.param, 10), sig(c.speed, 8), sig(c.ω, 6)) for c in br.changes),
    )
    q = _wave_near(br, v0)
    isnothing(q) && return nothing
    U = wave_profile(m, p, br, q)
    return write_csv(
        joinpath(dir, "wave_profile_$point.csv"),
        ["x"; variable_names(m)],
        ([sig((i - 1) * 2π / br.k / size(U, 1), 8); sig.(U[i, :], 10)] for i in axes(U, 1)),
    )
end

"""
    ring_growths(m, p, br::WaveBranch, q; n_wavelengths = 6)

Growth rates of wave `q` of a branch on a ring that holds `n_wavelengths` of it, one for
each perturbation wavenumber jk/`n_wavelengths`.
"""
function ring_growths(
    m::Model, p::Parameters, br::WaveBranch, q::WavePoint; n_wavelengths=6
)
    pq, g = set_param(p, br.name, q.param), WaveGrid(br.k, size(q.U, 1) ÷ 2)
    lock = isnan(q.lock) ? local_growth(m, pq, g, br.split, q.U, q.speed)[1] : q.lock
    L = _coarse_linear(m, p, br, q.U, q.speed, q.param)
    # j and n - j are each other's mirror images
    return [
        wave_growth(L, lock; q=j * br.k / n_wavelengths).growth for
        j in 0:(n_wavelengths ÷ 2)
    ]
end

"""
    ripple_growths(m, p, br::WaveBranch, q, ring; n_wavelengths = 6, n_ripples = 12)

For wave `q` of a branch of a PDE as straight crests on a sheet: `(ripples, growths)`, the
largest growth rate of disturbances that vary along the crests with each wavenumber in
`ripples`, up to twice that of the wave. Across the crests they fit `n_wavelengths` of it;
`ring` is what [`ring_growths`](@ref) gives for those, without ripples.
"""
function ripple_growths(
    m::Model,
    p::Parameters,
    br::WaveBranch,
    q::WavePoint,
    ring;
    n_wavelengths=6,
    n_ripples=12,
)
    ripples = collect(1:n_ripples) .* (2br.k / n_ripples)
    D = unique(Float64.(diffusion_coefficients(m, set_param(p, br.name, q.param))))
    # equal diffusion of every variable takes the same D ripple² off every growth rate
    length(D) == 1 && return ripples, max(maximum(ring), 0.0) .- D[1] .* ripples .^ 2
    L = _coarse_linear(m, p, br, q.U, q.speed, q.param)
    across = [j * br.k / n_wavelengths for j in 0:(n_wavelengths ÷ 2)]
    growths = map(ripples) do ripple
        return maximum(real(wave_eigenvalues(L; q=a, ripple)[1]) for a in across)
    end
    return ripples, growths
end

"""
    follow_waves!(found, level, p, u, settings; from = String[])

Follow travelling waves along the parameter of the [`BranchMap`](@ref) `found` and add them
to `found.waves`, with their stability: from the Turing–Hopf points named in `from`, by
default the one nearest the set. With `from = ["set"]`, or if the range has no such point,
the wave is simulated at the set from its steady state `u` ([`simulated_wave`](@ref)) and
followed both ways. `settings`: `k`, `n_wavelengths`, `n_harmonics`, `max_harmonics` and
`max_steps_pattern` of `[continuation]`. Returns lines that say whether the wave nearest the
set is stable on a ring of `n_wavelengths` wavelengths and, in a PDE, as straight crests on
a sheet ([`ripple_growths`](@ref)).
"""
function follow_waves!(found, L::Level, p::Parameters, u::AbstractVector, e; from=String[])
    m, name, (lo, hi) = found.model, found.name, found.range
    options = (;
        scale=0.15 * (hi - lo),
        n_harmonics=Int(get(e, "n_harmonics", 16)),
        max_harmonics=Int(get(e, "max_harmonics", 200)),
        max_steps=Int(get(e, "max_steps_pattern", 400)),
    )
    points = [f.point for f in found.followed if f.point.onset.type == :turing_hopf]
    for nm in setdiff(from, ["set"], [q.name for q in points])
        error(
            "$nm is not a Turing–Hopf point along $name from $lo to $hi (found: $(join((f.point.name for f in found.followed), ", ")))",
        )
    end
    chosen = if !isempty(from)
        filter(q -> q.name in from, points)
    elseif isempty(points)
        points
    else
        function distance(q)
            return (_state_distance(q.onset.state, u) > 1, abs(q.onset.param - found.set))
        end
        [argmin(distance, points)]
    end
    for q in chosen
        o = q.onset
        println(
            "Following the wave from $(q.name), $name = $(round(o.param, sigdigits = 6))"
        )
        wave = follow_wave(
            m, p, name, o.param, o.k, o.ω, o.state, (lo, hi); o.unstable_above, options...
        )
        push!(found.waves, q.name => wave)
    end
    if "set" in from || isempty(chosen)
        isempty(from) && println(
            "No Turing–Hopf point along $name, so the wave is looked for at the set itself",
        )
        k = Float64(_wavenumber_at_set(L, u, p, e))
        U, speed = simulated_wave(m, p, u, k)
        wave = follow_wave(m, p, name, k, U, speed, (lo, hi); options...)
        push!(found.waves, "set" => wave)
    end
    n_wavelengths, lines = Int(get(e, "n_wavelengths", 6)), String[]
    for (label, wave) in found.waves
        _add_waves_at!(wave, m, p, found.set)
        println("Working out the stability of $(length(wave.points)) waves")
        wave_stability!(wave, m, p; at=[found.set])
        append!(lines, _stability_at_set(label, wave, m, p, found.set, n_wavelengths))
    end
    return lines
end

# The wavenumber of the wave to start with at the set: the setting `k`, else that of the
# fastest growing Turing–Hopf mode
function _wavenumber_at_set(L::Level, u::AbstractVector, p::Parameters, e)
    k = get(e, "k", nothing)
    isnothing(k) || return k
    peak = get(mode_peaks(L, u, p), :turing_hopf, nothing)
    isnothing(peak) && error(
        "The set has no wave mode to start from: give the wavenumber of the wave with --k",
    )
    return peak.k
end

# Lines that say whether the wave nearest the set is stable on a larger ring and, in a PDE,
# on a sheet
function _stability_at_set(
    label, wave::WaveBranch, m::Model, p::Parameters, set, n_wavelengths
)
    q = _wave_near(wave, set)
    isnothing(q) && return String[]
    ring = ring_growths(m, p, wave, q; n_wavelengths)
    growth = maximum(ring)
    verdict = if growth < 1e-3
        "stable"
    elseif q.lock > 0
        "unstable, neighbouring points do not lock"
    else
        "unstable, the waves would rearrange"
    end
    on_ring = @sprintf(
        "  %s: at %s = %.6g on a ring of %d wavelengths: %s (largest growth %.3g).",
        label,
        wave.name,
        q.param,
        n_wavelengths,
        verdict,
        growth
    )
    isempty(m.inputs) || return [on_ring]
    ripples, rates = ripple_growths(m, p, wave, q, ring; n_wavelengths)
    i = argmax(rates)
    on_sheet = if rates[i] < max(growth, 1e-3)
        "  On a sheet, as straight crests: ripples along the crests make nothing grow faster."
    else
        @sprintf(
            "  On a sheet, as straight crests: unstable to ripples along the crests, fastest at a wavelength of %.4g (growth %.3g).",
            2π / ripples[i],
            rates[i]
        )
    end
    return [on_ring, on_sheet]
end
