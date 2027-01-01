# modes.jl
# Every mode of a steady state over the wavenumbers, not only the fastest one. The
# dispersion curve (dispersion, field.jl) is the largest growth rate at each k, so a mode
# below it never shows there: a Turing mode under a faster local oscillation, say. Here the
# eigenvalues are followed from one wavenumber to the next, so that each mode has a curve,
# and peaks, of its own.

"""
    spectra(level, u, p, ks)

The rightmost eigenvalues at each wavenumber of `ks`, one of each complex pair (Im λ ≥ 0),
the one with the largest real part first. All of them without discrete delays; with
delays, or in 2D with conduction delays, those that grow and the next few.

With advection the eigenvalues at e^{ikx} are no pairs: λ and its conjugate are then waves
that run opposite ways. All are kept as they are, with the sign of Im λ
([`runs_one_way`](@ref)).
"""
function spectra(L::Level, u::AbstractVector, p::Parameters, ks::AbstractVector)
    λs = if isnothing(L.field)
        J = has_delays(L.model) ? nothing : jacobian(u, L.model, p)
        [isnothing(J) ? stability_eigen(u, L.model, p)[1] : eigvals(J)]
    else
        dispersion_spectra(u, L.model, p, FieldSettings(ks))
    end
    runs_one_way(L) && return [sort(ComplexF64.(λ); by=real, rev=true) for λ in λs]
    return [_upper_half(λ) for λ in λs]
end

"Is a wave to the right different from one to the left, as it is with advection?"
runs_one_way(L::Level) = !isnothing(L.field) && has_advection(L.model)

function _upper_half(λs)
    # a real eigenvalue may carry a rounding error in its imaginary part
    kept = [
        complex(real(λ), _is_complex(λ) ? imag(λ) : 0.0) for
        λ in λs if imag(λ) >= 0 || !_is_complex(λ)
    ]
    return sort!(kept; by=real, rev=true)
end

# Which eigenvalue of `b` (at kb) continues each one of `a` (at ka); 0 where that is not
# clear. `slopes` are the rates of change with k at ka (NaN: unknown). A real eigenvalue is
# never continued by a complex one: where two real ones become a pair, both curves end. With
# `one_way` (runs_one_way) there are no pairs, and Im λ passes through 0 like any other value.
function _continue_modes(a, slopes, b, h; one_way=false)
    guess = [isnan(s) ? λ : λ + h * s for (λ, s) in zip(a, slopes)]
    function distance(i, j)
        alike = one_way || _is_complex(a[i]) == _is_complex(b[j])
        return alike ? abs(guess[i] - b[j]) : Inf
    end
    D = [distance(i, j) for i in eachindex(a), j in eachindex(b)]
    next = zeros(Int, length(a))
    (isempty(a) || isempty(b)) && return next
    for i in eachindex(a)
        j = argmin(@view D[i, :])
        d = D[i, j]
        isfinite(d) || continue
        # each must be by far the nearest to the other
        rival = min(
            minimum((D[i, l] for l in eachindex(b) if l != j); init=Inf),
            minimum((D[l, j] for l in eachindex(a) if l != i); init=Inf),
        )
        if d <= 0.3 * rival && d <= 0.5 * (1 + abs(a[i]))
            next[i] = j
        end
    end
    return next
end

# The same with wavenumbers in between, from `at(k)`, where a growing mode is not clear
function _link_modes(at, ka, a, slopes, kb, b; depth=5, one_way=false)
    h = kb - ka
    next = _continue_modes(a, slopes, b, h; one_way)
    unclear = any(i -> next[i] == 0 && real(a[i]) > 0, eachindex(a))
    if unclear && depth > 0 && !isnothing(at)
        km = (ka + kb) / 2
        m = at(km)
        first_half, s = _link_modes(at, ka, a, slopes, km, m; depth=depth - 1, one_way)
        second_half, s = _link_modes(at, km, m, s, kb, b; depth=depth - 1, one_way)
        next = [i == 0 ? 0 : second_half[i] for i in first_half]
        return next, s
    end
    s = fill(ComplexF64(NaN), length(b))
    for (i, j) in pairs(next)
        if j > 0
            s[j] = (b[j] - a[i]) / h
        end
    end
    return next, s
end

"""
    mode_curves(ks, λs; at = nothing, one_way = false)

The curves λ(k) of the separate modes in the [`spectra`](@ref) `λs`: vectors with a value for
each of `ks`, NaN where the mode is not followed. A curve ends where two real eigenvalues
become a complex pair, or where it is not clear which eigenvalue continues it, even at the
wavenumbers in between that `at(k)` gives. `one_way`: see [`runs_one_way`](@ref).
"""
function mode_curves(ks::AbstractVector, λs; at=nothing, one_way=false)
    n = length(ks)
    curves = Vector{ComplexF64}[]
    blank() = fill(ComplexF64(NaN), n)
    owner = Int[]                       # the curve of each eigenvalue at the last k
    slopes = ComplexF64[]
    for i in 1:n
        own = zeros(Int, length(λs[i]))
        if i > 1
            next, slopes = _link_modes(
                at, ks[i - 1], λs[i - 1], slopes, ks[i], λs[i]; one_way
            )
            for (a, b) in pairs(next)
                if b > 0
                    own[b] = owner[a]
                end
            end
        else
            slopes = fill(ComplexF64(NaN), length(λs[i]))
        end
        for j in eachindex(own)
            if own[j] == 0
                push!(curves, blank())
                own[j] = length(curves)
            end
            curves[own[j]][i] = λs[i][j]
        end
        owner = own
    end
    return curves
end

# Indices of the peaks of g (NaN: no value; a curve that ends inside the range has no peak at
# its end). Ripples of rounding size are one peak: the first value if the curve is as high
# there, else the last, else the highest.
function _peak_indices(g; tol=1e-9)
    n = length(g)
    higher(i, j) = !(1 <= j <= n) || g[i] >= g[j]       # false for NaN
    found = [i for i in 1:n if !isnan(g[i]) && higher(i, i - 1) && higher(i, i + 1)]
    out = Int[]
    for i in found
        if !isempty(out)
            j = out[end]
            same = tol * (1 + abs(g[i]))
            dip = minimum(@view g[j:i])
            if min(g[i], g[j]) - dip <= same         # false for NaN
                if (i == n && g[i] >= g[j] - same && j != 1) || g[i] > g[j] + same
                    out[end] = i
                end
                continue
            end
        end
        push!(out, i)
    end
    return out
end

# The peaks of one of the mode_curves. The mode at k = 0 counts as one also where a complex
# pair grows faster away from k = 0 and its curve ends before it has a peak, as it does where
# the pair becomes two real eigenvalues: those have peaks of their own, so nothing else would
# show the bulk oscillation.
function _curve_peaks(curve, ks::AbstractVector)
    peaks = _peak_indices(real.(curve))
    if isempty(peaks) && ks[1] == 0 && !isnan(curve[1]) && _is_complex(curve[1])
        any(isnan, curve) && return [1]
    end
    return peaks
end

# The eigenvalue of a mode at k = x between the points of its curve next to index i: the one
# nearest to the parabola through them
function _on_curve(at, ks::AbstractVector, curve, i)
    a, b, c = ks[i - 1], ks[i], ks[i + 1]
    fa, fb, fc = curve[i - 1], curve[i], curve[i + 1]
    return function (x)
        guess =
            fa * (x - b) * (x - c) / ((a - b) * (a - c)) +
            fb * (x - a) * (x - c) / ((b - a) * (b - c)) +
            fc * (x - a) * (x - b) / ((c - a) * (c - b))
        λ = at(x)
        return λ[argmin(abs.(λ .- guess))]
    end
end

"""
    ranked_peaks(level, u, p; continuous_k = true, only = nothing, sign_only = false)

All peaks of the growth rates of the separate modes at the steady state `u`: a Dict from
mode type (see [`Probe`](@ref)) to its peaks as `Probe`s, the highest first. The keywords are
those of [`mode_peaks`](@ref), which gives the highest of each type only.
"""
function ranked_peaks(
    L::Level,
    u::AbstractVector,
    p::Parameters;
    continuous_k=true,
    only=nothing,
    sign_only=false,
)
    ks = _level_ks(L)
    λs = spectra(L, u, p, ks)
    at(k) = spectra(L, u, p, [k])[1]
    n = length(ks)
    out = Dict{Symbol,Vector{Probe}}()
    function add!(pr)
        same = get!(out, pr.type, Probe[])
        # the fastest curve is made of parts of the others: their peaks come twice
        return any(
            q ->
                abs(q.growth - pr.growth) < 1e-7 * (1 + abs(pr.growth)) &&
                abs(q.ω - pr.ω) < 1e-5 * (1 + pr.ω),
            same,
        ) || push!(same, pr)
    end
    fastest = first.(λs)
    peaks_of_fastest = _peak_indices(real.(fastest))
    function add_peaks!(curve, lead)
        g = real.(curve)
        for i in (lead ? peaks_of_fastest : _curve_peaks(curve, ks))
            !lead && i in peaks_of_fastest && curve[i] == fastest[i] && continue
            k, λ = ks[i], curve[i]
            inside =
                continuous_k &&
                1 < i < n &&
                (isnothing(only) || only == _mode_type(ks, i, λ))
            # a smooth peak rises above its highest grid point by less than the drops to
            # the two next to it
            low = g[i] + 2max(g[i] - g[max(i - 1, 1)], g[i] - g[min(i + 1, n)]) < 0
            clear = low && (sign_only || !lead) || sign_only && g[i] > 0
            if inside && !clear
                f = lead ? x -> at(x)[1] : _on_curve(at, ks, curve, i)
                kr = _golden_max(x -> real(f(x)), ks[i - 1], ks[i + 1])
                λr = f(kr)
                if real(λr) > real(λ)
                    k, λ = kr, λr
                end
            end
            add!(Probe(real(λ), _mode_type(ks, i, λ), abs(imag(λ)), k))
        end
    end
    add_peaks!(fastest, true)
    n_modes = maximum(length, λs)
    if n_modes > 1
        for curve in mode_curves(ks, λs; at, one_way=runs_one_way(L))
            add_peaks!(curve, false)
        end
    end
    foreach(v -> sort!(v; by=q -> q.growth, rev=true), values(out))
    return out
end

"""
    unstable_modes(level, u, p)

Every mode that grows at the steady state `u`, also those below a faster one: the peaks of
the curve of each mode ([`mode_curves`](@ref)) as [`Probe`](@ref)s. A mode that grows as fast at
short waves ([`is_flat`](@ref), [`is_unselective`](@ref)) gives one `:local` probe.
"""
function unstable_modes(L::Level, u::AbstractVector, p::Parameters)
    ks = _level_ks(L)
    λs = spectra(L, u, p, ks)
    return unstable_modes(ks, λs; at=k -> spectra(L, u, p, [k])[1], one_way=runs_one_way(L))
end

function unstable_modes(
    ks::AbstractVector, λs::AbstractVector{<:AbstractVector}; at=nothing, one_way=false
)
    fastest = first.(λs)
    out = unstable_modes(ks, fastest)
    isempty(out) && return out
    is_local = out[1].type == :local
    hidden = Probe[]
    for curve in mode_curves(ks, λs; at, one_way)
        g = real.(curve)
        any(>(0), g) || continue
        if !any(isnan, g) && (is_flat(curve) || is_unselective(curve))
            i = argmax(g)
            push!(hidden, Probe(g[i], :local, abs(imag(curve[i])), ks[i]))
        else
            for i in _curve_peaks(curve, ks)
                # the end of the fastest curve, which is called local already
                is_local && i == length(ks) && curve[i] == fastest[i] && continue
                g[i] > 0 && push!(
                    hidden,
                    Probe(g[i], _mode_type(ks, i, curve[i]), abs(imag(curve[i])), ks[i]),
                )
            end
        end
    end
    # a mode of its own that is local says more than the label of the fastest curve, which
    # may join a pattern's peak to the end of a local mode
    any(q -> q.type == :local, hidden) && filter!(q -> q.type != :local, out)
    for q in hidden
        any(
            r -> r.type == q.type && abs(r.growth - q.growth) < 1e-9 * (1 + q.growth), out
        ) || push!(out, q)
    end
    return out
end
