# ring_dynamics.jl
# What a run on the ring ended in: steady, oscillating, a pattern, a wave, irregular.

"""
    DYNAMICS_COLORS

Plot colour of each simulated outcome (shared with the regime plots).
"""
const DYNAMICS_COLORS = Dict(
    "steady" => :gray,
    "hopf" => :red,
    "turing" => :blue,
    "turing_hopf" => :purple,
    "irregular" => :green,
    "diverged" => :black,
    "no_steady_state" => :orange,
    "error" => :brown,
)

_mean(x) = sum(x) / length(x)

"""
    oscillation_frequency(t, s)

Angular frequency of the signal `s(t)` from its mean crossings; NaN if it
crosses its mean fewer than three times.
"""
function oscillation_frequency(t, s)
    μ = _mean(s)
    tc = Float64[]
    for i in 2:length(s)
        a, b = s[i - 1] - μ, s[i] - μ
        if a < 0 <= b || a >= 0 > b
            push!(tc, t[i - 1] + (t[i] - t[i - 1]) * a / (a - b))
        end
    end
    length(tc) < 3 && return NaN
    return π * (length(tc) - 1) / (tc[end] - tc[1])
end

"""
    classify_dynamics(res; window = Inf, variable = nothing, tol = 1e-4)

What a field simulation from [`simulate_space`](@ref) is doing over its
last `window` time units, from one variable (default: the model's first
`record` variable). Writing u(x, t) = μ(t) + P(x, t), with μ the spatial
mean:

- the pattern is the largest spread max P − min P over the window;
- the bulk oscillation is max μ − min μ over the window;
- the pattern moves if its dominant ring mode drifts in phase (by more
  than 0.3 rad over the window, mod π) or its amplitude oscillates, or, for
  a pattern with no dominant mode, if its shape P(·, t)/‖P(·, t)‖ changes;
  growth or decay of a fixed shape does not count.

Amounts below `tol × (1 + |mean of u|)` count as zero; a spatial mean
that changes without oscillating is a run still settling, not a bulk
oscillation; a pattern under 20 % of a bulk oscillation is reported as a
weak modulation of the bulk oscillation. The label is
`"steady"` (no pattern, no bulk oscillation), `"hopf"` (bulk oscillation
only), `"turing"` (a pattern that does not move), `"turing_hopf"` (a
pattern that moves, or a pattern with a bulk oscillation), `"irregular"`
(a moving pattern whose dominant wavelength, with its two neighbours, holds
less than half of the pattern's power) or `"diverged"`.
A run whose
size shrinks by 30 % from each third of the window to the next is still
decaying towards the steady state and is labelled `"steady"`.

Returns a NamedTuple: `label`, `detail` (e.g. "travelling wave", "standing
wave", "still growing: raise t_end", "other homogeneous state"), `k_dom`
(dominant wavenumber of the pattern), `omega` (angular frequency, NaN if
not oscillating), `pattern_amp`, `bulk_amp`, `mean`.
"""
function classify_dynamics(res; window=Inf, variable=nothing, tol=1e-4)
    m, g, N = res.model, res.g, res.g.N
    r = variable_index(m, isnothing(variable) ? m.record[1] : variable)
    sol = res.sol
    t = sol.t
    failed = (;
        label="diverged",
        detail="solver stopped at t = $(isempty(t) ? 0.0 : t[end])",
        k_dom=NaN,
        omega=NaN,
        pattern_amp=NaN,
        bulk_amp=NaN,
        mean=NaN,
    )
    (string(sol.retcode) == "Success" && length(t) >= 4) || return failed
    idx = findall(>=(t[end] - window), t)
    if length(idx) < 4
        idx = max(1, length(t) - 3):length(t)
    end
    tw = t[idx]
    X = reduce(hcat, [collect(_grid_field(res, sol.u[i], r)) for i in idx])   # N × nt
    all(isfinite, X) || return failed
    μ = vec(sum(X; dims=1)) ./ N
    P = X .- μ'
    thr = tol * (1 + abs(_mean(μ)))

    spread = [maximum(c) - minimum(c) for c in eachcol(P)]
    pattern_amp = maximum(spread)
    bulk_amp = maximum(μ) - minimum(μ)
    # the bulk oscillates only if the spatial mean crosses its own mean (a
    # monotone drift is a run still settling); a pattern counts only above
    # 20 % of a bulk oscillation, and a bulk oscillation above 1 % of the pattern
    drifting = bulk_amp > thr && isnan(oscillation_frequency(tw, μ))
    has_bulk = bulk_amp > max(thr, 0.01pattern_amp) && !drifting
    has_pattern = pattern_amp > max(thr, has_bulk ? 0.2bulk_amp : 0.0)
    weak_pattern = !has_pattern && pattern_amp > max(thr, 0.01bulk_amp)

    wave = ring_wave(g, tw, P)
    k_dom = has_pattern && wave.mode > 0 ? 2π * wave.mode / g.L : 0.0
    moving = pattern_amp > thr && wave.moving
    decaying, growing = trend_over_thirds(spread, μ, thr)

    # frequency: of the spatial mean, else of the dominant mode's cos part
    omega = if has_bulk
        oscillation_frequency(tw, μ)
    elseif has_pattern && moving && wave.mode > 0
        oscillation_frequency(tw, wave.cosine)
    else
        NaN
    end

    at_start = abs(μ[end] - res.u[r]) < max(thr, 1e-3 * abs(res.u[r]))
    label, detail = name_ring_dynamics(
        wave; has_pattern, weak_pattern, has_bulk, moving, decaying, at_start
    )
    if growing
        detail *= "; still growing: raise t_end"
    end
    if drifting && label == "steady"
        detail = "mean still drifting: raise t_end"
    elseif drifting && occursin("raise t_end", detail)
        detail *= "; mean still drifting"
    elseif drifting
        detail *= "; mean still drifting: raise t_end"
    end
    if has_pattern && label != "steady" && wave.mode >= N ÷ 2 - 2
        detail *= "; grid-scale pattern: raise n_x"
    end
    return (; label, detail, k_dom, omega, pattern_amp, bulk_amp, mean=_mean(μ))
end

"""
    trend_over_thirds(spread, μ, thr)

Whether a run is still `(decaying, growing)`: the size of the activity (the largest `spread`
over space plus the range of the spatial mean `μ`) falls, or rises, by 30–40 % from each
third of the time window to the next. A run smaller than `thr` does not count as growing.
"""
function trend_over_thirds(spread, μ, thr)
    h = length(μ) ÷ 3
    size_in(window) = maximum(spread[window]) + maximum(μ[window]) - minimum(μ[window])
    first_third = size_in(1:h)
    second_third = size_in((h + 1):2h)
    last_third = size_in((2h + 1):length(μ))
    decaying = last_third < 0.7second_third && second_third < 0.7first_third
    growing =
        last_third > 1.4second_third && second_third > 1.4first_third && first_third > thr
    return decaying, growing
end

"""
    ring_wave(g, t, P)

The dominant mode of the pattern `P` on a ring (points × times `t`, without its mean) and
how it moves: the number of the `mode` (0: none), the `share` of the power in it and its two
neighbours, its `cosine` part and `amplitude` over time, the total `drift` of its phase,
whether the `amplitude_oscillates`, and whether the pattern is `moving`.
"""
function ring_wave(g::RingGrid, t, P)
    C = g.T * P
    modes = 1:(g.N ÷ 2 - 1)
    amplitude_of(j, c) = hypot(C[mode_columns(g, j)[1], c], C[mode_columns(g, j)[2], c])
    power = [_mean([amplitude_of(j, c)^2 for c in axes(C, 2)]) for j in modes]
    mode = isempty(modes) ? 0 : modes[argmax(power)]
    share = if isempty(modes)
        1.0
    else
        sum(power[max(1, mode - 1):min(end, mode + 1)]) / max(sum(power), floatmin())
    end

    # Growth or decay of a fixed shape is not motion. Of the dominant mode: its amplitude,
    # its phase, and the drift of the phase mod π (a standing wave flips sign but does not
    # drift)
    cos_row, sin_row = mode > 0 ? mode_columns(g, mode) : (1, 1)
    amplitude = mode > 0 ? [amplitude_of(mode, c) for c in axes(C, 2)] : zeros(length(t))
    phase = [atan(C[sin_row, c], C[cos_row, c]) for c in axes(C, 2)]
    drift = if mode > 0
        sum(abs(rem(phase[i] - phase[i - 1], π, RoundNearest)) for i in 2:length(phase))
    else
        0.0
    end
    amplitude_oscillates =
        mode > 0 &&
        (maximum(amplitude) - minimum(amplitude)) > 0.1 * maximum(amplitude) &&
        !isnan(oscillation_frequency(t, amplitude))

    # of the whole pattern, for one with no dominant mode: does P(·, t)/‖P(·, t)‖ change?
    norms = [sqrt(sum(abs2, c)) for c in eachcol(P)]
    large = findall(>(0.1 * maximum(norms)), norms)
    shape(c) = view(P, :, c) ./ norms[c]
    reshaping =
        maximum(norms) > 0 &&
        maximum(c -> sqrt(sum(abs2, shape(c) .- shape(large[end]))), large) > 0.05
    return (;
        mode,
        share,
        cosine=C[cos_row, :],
        amplitude,
        drift,
        amplitude_oscillates,
        moving=drift > 0.3 || amplitude_oscillates || (share < 0.5 && reshaping),
    )
end

"""
The label of a ring run and a few words about it, from [`ring_wave`](@ref) and what
[`classify_dynamics`](@ref) measured.
"""
function name_ring_dynamics(
    wave; has_pattern, weak_pattern, has_bulk, moving, decaying, at_start
)
    if !has_pattern && !has_bulk
        return "steady", at_start ? "starting state" : "other homogeneous state"
    elseif decaying
        return "steady", "still decaying: raise t_end"
    elseif !has_pattern
        modulation = weak_pattern ? " with a weak spatial modulation" : ""
        return "hopf", "bulk oscillation" * modulation
    elseif !moving && !has_bulk
        return "turing", "stationary pattern"
    elseif moving && wave.share < 0.5
        return "irregular", "no dominant wavelength: incoherent or spatio-temporal chaos"
    elseif !moving
        return "turing_hopf", "pattern with bulk oscillation"
    end
    a = wave.amplitude
    constant_size = (maximum(a) - minimum(a)) < 0.1 * _mean(a)
    motion = if constant_size && wave.drift > π
        "travelling wave"
    elseif wave.amplitude_oscillates && wave.drift < π / 2
        "standing wave"
    else
        "mixed waves"
    end
    return "turing_hopf", motion
end
