# sheet_dynamics.jl
# What a run on the sheet ended in: which waves it holds, whether it is still changing, and
# the name of what it does (steady, Turing, travelling, irregular, ...).

"""
    measured_growth(res::SheetRun)

Growth rate of the target wavenumber (all directions together). After an
`"eigenvector"` start it is fitted from t = 0 until the mode has grown or
shrunk 20-fold; after another start, from three times its smallest value
before its peak to 5 % of the peak (NaN if it never grows that much).
"""
function measured_growth(res::SheetRun)
    amp, t = res.trace.mode, res.trace.t
    if res.kind == "eigenvector"
        a, b = 1,
        something(findfirst(x -> !(amp[1] / 20 < x < 20amp[1]), amp), length(amp) + 1) - 1
    else
        # only before the peak: a moving pattern can later pass through smaller values
        peak = argmax(amp)
        i0, top = argmin(view(amp, 1:peak)), 0.05 * amp[peak]
        a = findfirst(i -> i >= i0 && amp[i] > 3amp[i0], eachindex(amp))
        b = findfirst(i -> i >= i0 && amp[i] > top, eachindex(amp))
    end
    (isnothing(a) || isnothing(b) || b - a < 10) && return NaN
    x, ly = t[a:b], log.(amp[a:b])
    x̄, l̄ = _mean(x), _mean(ly)
    return sum((x .- x̄) .* (ly .- l̄)) / sum((x .- x̄) .^ 2)
end

"""
    wave_directions(g::SheetGrid, field)

Plane waves in a field on the sheet: a vector of `(kx, ky, power)` with
kx ≥ 0, without the mean and the Nyquist modes.
"""
function wave_directions(g::SheetGrid, field)
    C = reshape(to_fourier!(zeros(g.N), Float64.(field), g.transforms), g.n, g.n)
    out = NTuple{3,Float64}[]
    δ, jmax = 2π / g.L, g.n ÷ 2 - 1
    for a in 0:jmax, b in 0:jmax
        a == b == 0 && continue
        (ca, sa), (cb, sb) = mode_columns(g.axis, a), mode_columns(g.axis, b)
        cc, ss = C[ca, cb], (sa == 0 || sb == 0) ? 0.0 : C[sa, sb]
        cs, sc = sb == 0 ? 0.0 : C[ca, sb], sa == 0 ? 0.0 : C[sa, cb]
        if a == 0 || b == 0
            push!(out, (a * δ, b * δ, (cc^2 + cs^2 + sc^2) / 2))
        else
            push!(out, (a * δ, b * δ, ((cc - ss)^2 + (cs + sc)^2) / 8))
            push!(out, (a * δ, -b * δ, ((cc + ss)^2 + (cs - sc)^2) / 8))
        end
    end
    return out
end

"""
    still_developing(t, sizes, λ)

Whether a run from an unstable state (predicted eigenvalue `λ`) has not
settled yet: over the times `t` the size of the activity changes, on
average, by more than 10 % in total and at more than a quarter of the
predicted growth rate.
"""
function still_developing(t, sizes, λ)
    (real(λ) > 0 && length(t) >= 4 && all(>(0), sizes)) || return false
    s, x = log.(sizes), t .- _mean(t)
    rate = sum(x .* s) / sum(abs2, x)
    return abs(rate) * (t[end] - t[1]) > 0.1 && abs(rate) > 0.25 * real(λ)
end

"""
Run length that usually lets a mode with eigenvalue `λ` grow out of small noise and
saturate.
"""
suggested_t_end(λ) = 15 / real(λ)

"""
    burst_statistics(t, x)

Bursts in the time series `x(t)`: groups of pulses separated by quiet
phases. A pulse is an upward crossing of the level a quarter of the way from
the smallest to the largest value; a quiet phase is a wait between pulses
more than three times the usual (lower quartile) one. Returns
`(; period, pulses, wait)`, the time from burst to burst, the pulses in each
and the usual wait between pulses, or `nothing` if fewer than two bursts start inside the
series.
"""
function burst_statistics(t, x)
    low, high = extrema(x)
    level = low + 0.25 * (high - low)
    pulses = [i for i in 2:length(x) if x[i - 1] < level <= x[i]]
    length(pulses) < 4 && return nothing
    waits = diff(t[pulses])
    usual = sort(waits)[cld(length(waits), 4)]
    starts = findall(>(3usual), waits) .+ 1        # first pulse after each quiet phase
    length(starts) < 2 && return nothing
    n = length(starts) - 1
    (starts[end] - starts[1]) / n < 2 && return nothing     # single pulses, not bursts
    return (;
        period=(t[pulses[starts[end]]] - t[pulses[starts[1]]]) / n,
        pulses=(starts[end] - starts[1]) / n,
        wait=usual,
    )
end

"""
    synchrony(frames)

How far all points of a field move in step over the given frames: the
variance of the spatial mean in time over the average variance of a single
point. 1: identical everywhere; near 0: unrelated phases, or a travelling
wave. NaN if nothing changes in time.
"""
function synchrony(frames)
    function variance(X)
        M = sum(X) ./ length(X)
        return sum(x -> (x .- M) .^ 2, X) ./ length(X)
    end
    single = _mean(variance(frames))
    return single > 0 ? variance(_mean.(frames)) / single : NaN
end

"Frames averaged over a sliding stretch of `width` time units (equally spaced times `t`)."
function smooth_frames(t, frames, width)
    h = max(1, round(Int, width / (t[2] - t[1]) / 2))
    2h + 1 < length(frames) || return frames
    return [
        sum(view(frames, (i - h):(i + h))) ./ (2h + 1) for i in (h + 1):(length(frames) - h)
    ]
end

"""
    classify_dynamics(res::SheetRun; window = Inf, variable = nothing, tol = 1e-4)

The same labels as on the ring (`steady`, `hopf`, `turing`, `turing_hopf`,
`irregular`, `diverged`), from the frames in the last `window` time units,
which should leave out the starting noise. One more label, `developing`,
means the run is too short to say: the starting state is unstable and the
activity is still growing or shrinking at a good part of the predicted rate
([`still_developing`](@ref)). And `bursting`: most points fire groups of
pulses separated by quiet phases ([`burst_statistics`](@ref)); `burst_period`
and `burst_pulses` describe them. The frames have to cover at least two or
three bursts for this. `sync` (0 to 1) says how far the whole sheet moves in
step ([`synchrony`](@ref)); `burst_sync` is the same with the single pulses
smoothed out, so it compares the bursts only: rings or fronts of pulses
inside bursts that come everywhere at once give a small `sync` and a large
`burst_sync`.
A pattern moves if its shape changes and most points cross their own time
average at least three times; one that only rearranges slowly is still
`turing`. `k_dom` is the wavenumber |k| holding the most power, `irregular`
means less than half of the power lies within 30 % of it, and
`stripes` (0 to 1) says how far the waves share one direction.
"""
function classify_dynamics(res::SheetRun; window=Inf, variable=nothing, tol=1e-4)
    g, sol, r = res.g, res.sol, record_slot(res, variable)
    idx = [i for i in 2:length(sol.t) if sol.t[i] >= sol.t[end] - window]
    failed = (;
        label="diverged",
        detail="solver stopped at t = $(res.trace.t[end])",
        k_dom=NaN,
        omega=NaN,
        pattern_amp=NaN,
        bulk_amp=NaN,
        mean=NaN,
        stripes=NaN,
        sync=NaN,
        burst_period=NaN,
        burst_pulses=NaN,
        burst_sync=NaN,
    )
    (sol.retcode == :Success && length(idx) >= 4) || return failed
    t, frames = sol.t[idx], [Float64.(view(sol.u[i], :, r)) for i in idx]
    μ = _mean.(frames)
    P = [f .- m for (f, m) in zip(frames, μ)]
    thr = tol * (1 + abs(_mean(μ)))
    spread = [maximum(f) - minimum(f) for f in P]
    pattern_amp, bulk_amp = maximum(spread), maximum(μ) - minimum(μ)
    drifting = bulk_amp > thr && isnan(oscillation_frequency(t, μ))
    has_bulk = bulk_amp > max(thr, 0.01pattern_amp) && !drifting
    has_pattern = pattern_amp > max(thr, has_bulk ? 0.2bulk_amp : 0.0)
    decaying, growing = trend_over_thirds(spread, μ, thr)

    changing = has_bulk || has_pattern
    sync = changing ? synchrony(frames) : NaN
    points = 1:max(1, g.N ÷ 200):g.N
    bursts = burst_summary(t, frames, changing ? points : (1:0))
    pattern = has_pattern ? pattern_motion(g, t, P, points) : NO_PATTERN
    omega = if bursts.bursting
        2π / bursts.period
    elseif has_bulk
        oscillation_frequency(t, μ)
    else
        pattern.omega
    end
    # deviation from the starting state: pattern and mean together
    u0 = isempty(res.u) ? _mean(μ) : res.u[variable_index(res.model, res.model.record[r])]
    developing =
        !bursts.bursting && still_developing(t, [norm(f .- u0) for f in frames], res.λ)

    label, detail = name_sheet_dynamics(
        pattern,
        bursts;
        has_pattern,
        has_bulk,
        developing,
        decaying,
        sync,
        at_start=abs(μ[end] - u0) < 1e-3 * (1 + abs(μ[end])),
        λ=res.λ,
    )
    if growing && !developing && !bursts.bursting
        detail *= "; still growing: raise t_end"
    end
    if drifting && !bursts.bursting
        detail *= "; mean still drifting: raise t_end"
    end
    if has_pattern && 0 < pattern.k_dom < 1.5 * 2π / g.L && res.k > 1.5 * 2π / g.L
        detail *= "; as large as the sheet: raise n_wavelengths to see its own size"
    end
    return (;
        label,
        detail,
        pattern.k_dom,
        omega,
        pattern_amp,
        bulk_amp,
        mean=_mean(μ),
        pattern.stripes,
        sync,
        burst_period=bursts.period,
        burst_pulses=bursts.pulses,
        burst_sync=bursts.sync,
    )
end

# The middle one of the sorted values
_middle(x) = sort(x)[(end + 1) ÷ 2]

"""
Whether most of the `points` of a sheet fire in bursts ([`burst_statistics`](@ref)), with the
`period`, the `pulses` in each and how far the bursts keep in step (`sync`; NaN if they do
not burst).
"""
function burst_summary(t, frames, points)
    bursts = filter(
        !isnothing, [burst_statistics(t, [f[x] for f in frames]) for x in points]
    )
    length(bursts) > length(points) / 2 ||
        return (; bursting=false, period=NaN, pulses=NaN, sync=NaN)
    wait = _middle([b.wait for b in bursts])
    smoothed = smooth_frames(t, [f[points] for f in frames], 2wait)
    return (;
        bursting=true,
        period=_middle([b.period for b in bursts]),
        pulses=_middle([b.pulses for b in bursts]),
        sync=synchrony(smoothed),
    )
end

# What pattern_motion returns, for a sheet without a pattern
const NO_PATTERN = (;
    k_dom=0.0, stripes=NaN, share=1.0, moving=false, rearranging=false, omega=NaN
)

"""
    pattern_motion(g, t, P, points)

The wavelength and motion of the patterns `P` (frames without their mean) at times `t`: the
strongest wavenumber `k_dom`, the `share` of the power near it, how far its waves have one
direction (`stripes`), whether the pattern is `moving`, at the frequency `omega`, or only
`rearranging` slowly. `points` are the grid points where oscillations are looked for.
"""
function pattern_motion(g::SheetGrid, t, P, points)
    # wavenumber and direction, averaged over up to 20 frames
    picks = unique(round.(Int, range(1, length(P); length=20)))
    waves = [wave_directions(g, P[i]) for i in picks]
    power = _mean([[w[3] for w in ws] for ws in waves])
    kx, ky = [w[1] for w in waves[1]], [w[2] for w in waves[1]]
    k, δ = hypot.(kx, ky), 2π / g.L
    shell_power = zeros(round(Int, maximum(k) / δ) + 1)
    for i in eachindex(k)
        shell_power[round(Int, k[i] / δ) + 1] += power[i]
    end
    k_dom = δ * (argmax(shell_power) - 1)
    near = findall(x -> abs(x - k_dom) <= max(0.3k_dom, 1.01δ), k)
    share = sum(power[near]) / sum(power)
    # opposite directions are the same wave, hence twice the angle
    stripes = _mean([
        abs(sum(w[i][3] * cis(2atan(ky[i], kx[i])) for i in near)) /
        sum(w[i][3] for i in near) for w in waves
    ])
    # does it move? Growth or decay of a fixed shape does not count
    shapes = [f ./ norm(f) for f in P]
    reshaping = maximum(norm(s .- shapes[end]) for s in shapes) > 0.05
    frequencies = filter(
        !isnan, [oscillation_frequency(t, [f[x] for f in shapes]) for x in points]
    )
    oscillating = length(frequencies) > length(points) / 2
    moving = reshaping && oscillating
    return (;
        k_dom,
        stripes,
        share,
        moving,
        rearranging=reshaping && !oscillating,
        omega=moving ? _middle(frequencies) : NaN,
    )
end

"""
The label of a sheet run and a few words about it, from [`pattern_motion`](@ref),
[`burst_summary`](@ref) and what [`classify_dynamics`](@ref) measured.
"""
function name_sheet_dynamics(
    pattern, bursts; has_pattern, has_bulk, developing, decaying, sync, at_start, λ
)
    look = if isnan(pattern.stripes)
        ""
    elseif pattern.stripes > 0.7
        "stripes"
    else
        "no single direction"
    end
    in_step(s) =
        if s > 0.8
            "the whole sheet nearly in step"
        elseif s > 0.3
            "the sheet partly in step"
        else
            "different places at different times"
        end
    if bursts.bursting
        waves_inside = bursts.sync > 0.8 && sync < 0.8
        detail = @sprintf(
            "a burst every %.3g time units with about %.0f pulses, then quiet; %s%s",
            bursts.period,
            bursts.pulses,
            in_step(bursts.sync),
            waves_inside ? ", but the pulses inside a burst pass over it as waves" : ""
        )
        return "bursting", detail
    elseif developing
        t_wanted = suggested_t_end(λ)
        return "developing",
        @sprintf("not settled yet: raise t_end to about %.2g or more", t_wanted)
    elseif !has_pattern && !has_bulk
        return "steady", at_start ? "starting state" : "other homogeneous state"
    elseif decaying
        return "steady", "still decaying: raise t_end"
    elseif !has_pattern
        return "hopf", "bulk oscillation"
    elseif !pattern.moving && !has_bulk
        slowly = pattern.rearranging ? ", still rearranging slowly" : ""
        return "turing", "stationary pattern, " * look * slowly
    elseif pattern.moving && pattern.share < 0.5
        return "irregular", "no dominant wavelength"
    else
        kind = pattern.moving ? "waves, " : "pattern with bulk oscillation, "
        together = pattern.moving && sync > 0.3 ? "; " * in_step(sync) : ""
        return "turing_hopf", kind * look * together
    end
end

"""
    unresolved_power(res::SheetRun; window = Inf)

Share of the pattern's power above half the largest wavenumber of the grid
(large: raise n_x), over up to 20 frames of the last `window` time units.
"""
function unresolved_power(res::SheetRun; window=Inf)
    idx = findall(>=(res.sol.t[end] - window), res.sol.t)
    kcut = π * res.g.n / res.g.L / 2
    total = fine = 0.0
    for i in unique(round.(Int, range(idx[1], idx[end]; length=20)))
        w = wave_directions(res.g, view(res.sol.u[i], :, 1))
        total += sum(x[3] for x in w)
        fine += sum((x[3] for x in w if max(abs(x[1]), abs(x[2])) > kcut); init=0.0)
    end
    return total == 0 ? 0.0 : fine / total
end
