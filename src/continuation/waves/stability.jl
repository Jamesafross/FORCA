# stability.jl
# Growth rates of disturbances of a travelling wave (an Evans function), and a direct
# simulation of one wave to compare with.

"""
    local_growth(L::WaveLinear)

`(growth, variables)`: growth rate of a small difference at a single point while its inputs
stay those of the wave. Two neighbouring points feel almost the same inputs, so below 0 they
fall into step (they are locked to the wave), and above 0 they drift apart: the wave stops
being smooth, whatever the other growth rates say. It is the Floquet exponent of the local
equations driven by the wave that passes, and the growth rate of perturbations of very short
wavelength. `variables` names the core variables of that difference. In a PDE neighbours
feel each other through diffusion, not through inputs, so there is no such rate: `(-Inf,
[])`.
"""
function local_growth(
    m::Model, p::Parameters, g::WaveGrid, sp::WaveSplit, Uc::AbstractMatrix, s; n_steps=2048
)
    isempty(m.inputs) && return -Inf, Symbol[]
    U, P = _wave_fields(m, p, g, sp, Uc, s)
    # twice as many points as steps: the middles of the steps
    fine(X) = (
        c=FFTW.rfft(X, 1);
        d=zeros(ComplexF64, n_steps + 1, size(X, 2));
        d[1:size(c, 1), :].=c .* (2n_steps / size(X, 1));
        FFTW.irfft(d, 2n_steps, 1)
    )
    n_steps > 2g.H || return local_growth(m, p, g, sp, Uc, s; n_steps=4g.H)
    Uf, Pf = fine(U), fine(P)
    keep = if all(iszero, m.local_jac_oop(Uf[1, :], Pf[1, :], p)[sp.linear, sp.core])
        sp.core
    else
        (1:n_variables(m))
    end
    # a point sees the wave pass from its front to its back: ξ = -st
    J(i) = (
        x=mod(-i, 2n_steps) + 1;
        Matrix{Float64}(m.local_jac_oop(Uf[x, :], Pf[x, :], p)[keep, keep])
    )
    T = 2π / g.k / s
    h, X = T / n_steps, Matrix{Float64}(I, length(keep), length(keep))
    A = J(0)
    for i in 1:n_steps
        B, C = J(2i - 1), J(2i)
        k1 = A * X
        k2 = B * (X .+ h / 2 .* k1)
        k3 = B * (X .+ h / 2 .* k2)
        k4 = C * (X .+ h .* k3)
        X .+= h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
        A = C
    end
    E = eigen(X)
    i = argmax(abs.(E.values))
    v = abs.(E.vectors[:, i])
    return log(abs(E.values[i])) / T,
    [m.variables[keep[j]].name for j in eachindex(keep) if v[j] > 1e-6 * maximum(v)]
end

# D(μ) = det M(μ, q) / det M₀(μ, q), M₀ without the inputs. Its zeros are the growth rates μ
# of perturbations; it has no poles right of the local growth rate, and goes to 1 far up and
# down, because the inputs do not follow fast changes.
struct WaveEvans{P}
    L::WaveLinear{P}
    q::Float64
    # eigenvalues of M₀ where M₀(μ) = M₀(0) - μ
    alone::Union{Nothing,Vector{ComplexF64}}
end
function WaveEvans(L::WaveLinear, q)
    n = length(L.sp.core) * n_points(L.g)
    zero_u, zero_ψ = zeros(n_variables(L.m)), zeros(max(length(L.m.inputs), 1))
    simple = all(iszero, L.m.local_jac_oop(zero_u, zero_ψ, L.p)[L.sp.linear, L.sp.core])
    simple || return WaveEvans(L, Float64(q), nothing)
    M₀ = if q == 0
        _core_matrix!(zeros(n, n), L; coupled=false)
    else
        _core_matrix!(zeros(ComplexF64, n, n), L; q, coupled=false)
    end
    return WaveEvans(L, Float64(q), ComplexF64.(eigvals!(M₀)))
end
function (D::WaveEvans)(μ)
    n = length(D.L.sp.core) * n_points(D.L.g)
    A = _core_matrix!(zeros(ComplexF64, n, n), D.L; μ, q=D.q)
    a, pa = _log_det!(A)
    b, pb = if isnothing(D.alone)
        _log_det!(_core_matrix!(A, D.L; μ, q=D.q, coupled=false))
    else
        (sum(ν -> log(abs(ν - μ)), D.alone), prod(ν -> (ν - μ) / abs(ν - μ), D.alone))
    end
    return exp(a - b) * pa / pb
end
function _log_det!(A)
    F = lu!(A; check=false)
    d, phase = 0.0, complex(1.0)
    for i in axes(A, 1)
        z = F.factors[i, i]
        d += log(abs(z))
        phase *= z / abs(z)
        if F.ipiv[i] != i
            phase = -phase
        end
    end
    return d, phase
end
function _threaded(f, xs)
    out = Vector{ComplexF64}(undef, length(xs))
    blas = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    Threads.@threads :dynamic for i in eachindex(xs)
        out[i] = f(xs[i])
    end
    BLAS.set_num_threads(blas)
    return out
end

"""
    wave_growth(L::WaveLinear, lock; q = 0, δ = 1e-3)

`(growth, ω, unstable)` of the perturbations e^{μt + iqξ} w(ξ) of a wave, w of its own
period: the largest growth rate Re μ found, sliding excluded, with its frequency in the
moving frame, and the number of growth rates above `δ`. `lock` is the wave's
[`local_growth`](@ref); where it is positive that is the answer.

The number is how often D(μ), the determinant of the linearised equations divided by that
without inputs, winds round 0 as μ goes along the line Re μ = δ, which finds them all if the
line is followed closely enough. It is followed in steps, halved where D turns quickly, and
out to where D is close to 1; a warning says if either could not be reached. A growth rate
that is counted but not found is given as `δ`, a lower bound, with ω = NaN. The conduction
delays are exact in D, as in the wave itself.

In a PDE the growth rates are simply the eigenvalues of the linearised equations
([`wave_eigenvalues`](@ref)).
"""
function wave_growth(L::WaveLinear, lock; q=0.0, δ=1e-3)
    if isempty(L.m.inputs)
        μ = wave_eigenvalues(L; q)
        q == 0 && deleteat!(μ, argmin(abs.(μ)))        # sliding
        return (; growth=real(μ[1]), ω=abs(imag(μ[1])), unstable=count(z -> real(z) > δ, μ))
    end
    lock > 0 && return (; growth=lock, ω=NaN, unstable=typemax(Int))
    D = WaveEvans(L, q)
    step = L.s * L.g.k / 4
    line(w) = _threaded(x -> D(complex(δ, x)), w)
    # out to where the inputs no longer follow; the line for q = 0 is its own mirror image
    top = 12step
    ws, ds = Float64[], ComplexF64[]
    side(range) = (append!(ws, range); append!(ds, line(range)))
    side(collect(0.0:step:top))
    while top < 400step && maximum(abs.(ds[(end - 7):end] .- 1)) > 0.05
        side(collect((top + step):step:(top + 16step)))
        top += 16step
    end
    if q != 0
        below = collect((-top):step:(-step))
        ds = [line(below); ds]
        ws = [below; ws]
    end
    far = maximum(abs.(ds[(end - 7):end] .- 1))
    # more points where D turns quickly
    too_wide() = [
        i for i in 1:(length(ws) - 1) if
        abs(angle(ds[i + 1] / ds[i])) > 0.7 || !(1 / 3 < abs(ds[i + 1] / ds[i]) < 3)
    ]
    for _ in 1:20
        wide = too_wide()
        isempty(wide) && break
        mid = [(ws[i] + ws[i + 1]) / 2 for i in wide]
        ws, ds = [ws; mid], [ds; line(mid)]
        order = sortperm(ws)
        ws, ds = ws[order], ds[order]
    end
    turn = sum(angle(ds[i + 1] / ds[i]) for i in 1:(length(ws) - 1)) * (q == 0 ? 2 : 1)
    unstable = round(Int, -turn / 2π)
    if !isempty(too_wide()) || far > 0.5
        @warn "The number of growing perturbations of a wave ($unstable, at q = $q) is not certain: the line on which they are counted could not be followed closely enough" maxlog =
            3
    end
    # the zeros themselves: Newton from the smallest |D| on the line, each one found divided
    # out
    found = q == 0 ? ComplexF64[0] : ComplexF64[]
    low = [
        i for i in eachindex(ws) if (i == 1 || abs(ds[i]) <= abs(ds[i - 1])) &&
            (i == length(ws) || abs(ds[i]) <= abs(ds[i + 1]))
    ]
    starts = [complex(δ, ws[i]) for i in first(sort(low; by=i -> abs(ds[i])), 6)]
    unstable > 0 && append!(
        starts,
        [
            complex(a, w) for a in (0.03, 0.1, 0.3) for
            w in ws[first(sort(low; by=i -> abs(ds[i])), 3)]
        ],
    )
    for μ in starts
        count(z -> real(z) > δ, found) >= unstable > 0 && break
        z = _evans_zero(D, μ, found, step)
        isnothing(z) && continue
        push!(found, z)
        q == 0 && abs(imag(z)) > 1e-7 && push!(found, conj(z))
    end
    q == 0 && popfirst!(found)
    filter!(z -> real(z) > lock, found)
    best = isempty(found) ? complex(lock, NaN) : argmax(real, found)
    # counted, but not found
    if unstable > 0 && real(best) <= δ
        best = complex(δ, NaN)
    end
    return (; growth=real(best), ω=abs(imag(best)), unstable)
end

"""
    wave_eigenvalues(L::WaveLinear; q = 0, ripple = 0)

Growth rates μ of the perturbations e^{μt + iqξ + i ripple y} w(ξ) of a wave of a PDE,
fastest first: all of them, for the grid of `L`. With `ripple` > 0 they also vary along the
crests, in the second direction y in 2D, where the wave is a row of straight crests:
each variable then loses D ripple² to diffusion along y (D is a matrix with
cross-diffusion). Sliding, μ = 0, is one of those
with q = ripple = 0.
"""
function wave_eigenvalues(L::WaveLinear; q=0.0, ripple=0.0)
    isempty(L.m.inputs) ||
        error("wave_eigenvalues is for PDE models; for a neural field see wave_growth")
    N = n_points(L.g)
    n = N * length(L.sp.core)
    M = if q == 0
        _core_matrix!(zeros(n, n), L)
    else
        _core_matrix!(zeros(ComplexF64, n, n), L; q)
    end
    D = diffusion_matrix(L.m, L.p)[L.sp.core, L.sp.core]
    for j in axes(D, 2), i in axes(D, 1), x in 1:N
        M[(i - 1) * N + x, (j - 1) * N + x] -= D[i, j] * ripple^2
    end
    return sort!(ComplexF64.(eigvals!(M)); by=real, rev=true)
end

function _evans_zero(D, μ, found, step)
    f(z) = D(z) / prod(z - y for y in found; init=complex(1.0))
    h = 1e-5
    for _ in 1:15
        a, b = _threaded(f, [μ + h, μ - h])
        d = (a + b) / 2 / ((a - b) / 2h)
        isfinite(d) || return nothing
        if abs(d) > step
            d *= step / abs(d)
        end
        μ -= d
        abs(d) < 1e-7 && return any(y -> abs(y - μ) < 1e-6, found) ? nothing : μ
    end
    return nothing
end

# Harmonics that the growth rates of a wave of a PDE need: up to where diffusion damps a
# ripple faster than it can grow at any point. With fewer, short ripples that the true wave
# leaves behind go round the grid for ever and look unstable, however well the wave itself
# is resolved.
function _diffusive_harmonics(m::Model, p::Parameters, br::WaveBranch, U::AbstractMatrix)
    D = filter(>(0), real.(eigvals(Float64.(diffusion_matrix(m, p)))))
    isempty(D) && return 0
    fastest = maximum(
        maximum(real, eigvals(Matrix{Float64}(m.local_jac_oop(u, [0.0], p)))) for
        u in eachrow(U)
    )
    return ceil(Int, sqrt(max(fastest, 0.0) / minimum(D)) / br.k)
end

# The linearised equations at wave `q` of a branch on as few points as its growth rates
# need: those that hold every harmonic above 3e-4 of the largest one. The wave is solved for
# again on them, so that sliding stays exactly neutral.
function _coarse_linear(
    m::Model, p::Parameters, br::WaveBranch, U::AbstractMatrix, speed, value
)
    c = abs.(FFTW.rfft(U, 1))
    H =
        maximum(
            something(findlast(>(3e-4 * maximum(c[2:end, i])), c[2:end, i]), 1) for
            i in axes(U, 2)
        ) + 2
    if isempty(m.inputs)
        H = max(H, _diffusive_harmonics(m, set_param(p, br.name, value), br, U))
    end
    if 2H + 1 < size(U, 1) || isempty(m.inputs)
        s = _branch_wave_at(br, m, p, _resample(U, H), speed, value)
        isnothing(s) || return WaveLinear(
            m, set_param(p, br.name, value), WaveGrid(br.k, H), br.split, s[1], s[2]
        )
    end
    return WaveLinear(
        m, set_param(p, br.name, value), WaveGrid(br.k, size(U, 1) ÷ 2), br.split, U, speed
    )
end

# The stability of the wave (U, speed) at parameter value v: growth, frequency, local growth
# and the variables of the last
function _wave_rates(
    m::Model, p::Parameters, br::WaveBranch, U::AbstractMatrix, speed, v; q=0.0
)
    lock, variables = local_growth(
        m, set_param(p, br.name, v), WaveGrid(br.k, size(U, 1) ÷ 2), br.split, U, speed
    )
    r = wave_growth(_coarse_linear(m, p, br, U, speed, v), lock; q)
    return (; r.growth, r.ω, r.unstable, lock, variables)
end

"""
    wave_stability!(branch, m, p; n_points = 40, at = [])

Work out the stability of the waves on `branch`: the local growth rate
([`local_growth`](@ref)) at every point, the growth rate of perturbations of the wave's own
period ([`wave_growth`](@ref)) at `n_points` spread along it, beside every fold and at the
parameter values `at`, and the places where either changes sign (`branch.changes`).
"""
function wave_stability!(br::WaveBranch, m::Model, p::Parameters; n_points=40, at=Float64[])
    pts = br.points
    isempty(pts) && return br
    lock_of(U, speed, v) = local_growth(
        m, set_param(p, br.name, v), WaveGrid(br.k, size(U, 1) ÷ 2), br.split, U, speed
    )
    locks = Vector{Tuple{Float64,Vector{Symbol}}}(undef, length(pts))
    Threads.@threads :dynamic for i in eachindex(pts)
        locks[i] = lock_of(pts[i].U, pts[i].speed, pts[i].param)
    end
    foreach((q, l) -> q.lock = l[1], pts, locks)
    rec = findfirst(==(variable_index(m, m.record[1])), br.split.core)
    spread(x) = max(maximum(x) - minimum(x), 1e-12)
    vs, as = [q.param for q in pts], [_amplitude(q.U, rec) for q in pts]
    s = cumsum([0.0; hypot.(diff(vs) ./ spread(vs), diff(as) ./ spread(as))])
    idx = [
        argmin(abs.(s .- x)) for
        x in Base.range(0, s[end]; length=min(n_points, length(pts)))
    ]
    append!(
        idx,
        [i for i in eachindex(pts) if any(v -> isapprox(pts[i].param, v; rtol=1e-9), at)],
    )
    for f in br.folds, i in eachindex(pts)
        pts[i].param == f && append!(idx, filter(in(eachindex(pts)), [i - 1, i + 1]))
    end
    for i in sort(unique(idx))
        q = pts[i]
        q.param in br.folds && continue                # the growth rate is 0 there
        q.growth =
            wave_growth(_coarse_linear(m, p, br, q.U, q.speed, q.param), q.lock).growth
    end
    empty!(br.changes)
    empty!(br.variables)
    # where neighbouring points unlock
    for i in 1:(length(pts) - 1)
        (pts[i].lock > 0) == (pts[i + 1].lock > 0) && continue
        a, b = pts[i], pts[i + 1]
        c = _wave_change(m, p, br, a, b, (x...) -> lock_of(x...)[1], a.lock, b.lock)
        push!(br.changes, WaveChange(:unlock, c..., NaN))
        union!(br.variables, locks[pts[i].lock > pts[i + 1].lock ? i : i + 1][2])
    end
    # where a smooth perturbation starts to grow, other than at a fold
    known = [i for i in eachindex(pts) if !isnan(pts[i].growth)]
    for (i, j) in zip(known[1:(end - 1)], known[2:end])
        a, b = pts[i], pts[j]
        (a.growth > 0) == (b.growth > 0) && continue
        any(q -> q.param in br.folds, pts[i:j]) && continue
        max(a.lock, b.lock) > 0 && continue            # already unlocked
        ω = NaN
        # the growth rate at a point between the two; keeps the frequency that goes with it
        function growth_at(U, speed, v)
            r = _wave_rates(m, p, br, U, speed, v)
            if !isnan(r.ω)
                ω = r.ω
            end
            return r.growth
        end
        c = _wave_change(m, p, br, a, b, growth_at, a.growth, b.growth)
        push!(br.changes, WaveChange(:growth, c..., ω))
    end
    return br
end

# (parameter value, speed) between the points a and b of a branch where `rate(U, speed,
# value)` is zero, by false position (Illinois variant); by interpolation where Newton does
# not find the waves in between
function _wave_change(
    m::Model, p::Parameters, br::WaveBranch, a::WavePoint, b::WavePoint, rate, ra, rb
)
    H = max(size(a.U, 1), size(b.U, 1)) ÷ 2
    A, B = _resample(a.U, H), _resample(b.U, H)
    mix(x) = (
        (1 - x) .* A .+ x .* B,
        (1 - x) * a.speed + x * b.speed,
        (1 - x) * a.param + x * b.param,
    )
    lo, hi, moved, best = 0.0, 1.0, 0, nothing
    for _ in 1:20
        x = (lo * rb - hi * ra) / (rb - ra)
        U, speed, v = mix(x)
        s = _branch_wave_at(br, m, p, U, speed, v)
        isnothing(s) && return something(best, (v, speed))
        best = (v, s[2])
        r = rate(s[1], s[2], v)
        (abs(r) < 1e-7 || hi - lo < 1e-7) && break
        if (r > 0) == (ra > 0)
            lo, ra = x, r
            if moved == 1
                rb /= 2
            end
            moved = 1
        else
            hi, rb = x, r
            if moved == -1
                ra /= 2
            end
            moved = -1
        end
    end
    return best
end

"""
    simulated_wave(m, p, u, k; t_end = 600, n_x = 128, amplitude = 0.3)

A travelling wave of wavenumber `k` from a simulation on a ring of one wavelength, started
from the uniform state `u` with its mode of that wavenumber added: `(U, speed)`, running to
the right (with advection: whichever way it goes, `speed` < 0 to the left), for [`follow_wave`](@ref). An error if the end of the run is not a wave of fixed
shape.
"""
function simulated_wave(
    m::Model, p::Parameters, u::AbstractVector, k::Real; t_end=600.0, n_x=128, amplitude=0.3
)
    _check_wave_model(m)
    r = variable_index(m, m.record[1])
    λ, v = field_mode(u, m, p, k)
    sc = Dict{String,Any}(
        "k" => k,
        "domain_length" => 2π / k,
        "n_x" => n_x,
        "perturb" => "eigenvector",
        "amplitude" => amplitude * max(abs(u[r]), 1e-3) / max(abs(v[r]), 1e-3),
        "t_end" => t_end,
        "save_every" => 0.05,
        "save_from" => t_end - 40,
    )
    println("Simulating one wavelength for $t_end time units to find the wave")
    res = simulate_space(m, p, FieldSettings([k]), sc; state=u)
    states = Vector{Float64}[y for y in res.sol.u]
    profile(y::AbstractVector) = reshape(y[1:(n_x * n_variables(m))], n_x, :)
    phase(y::AbstractVector) = angle(FFTW.rfft(profile(y)[:, r])[2])
    # e^{-ikst}: the phase of the first harmonic falls at rate ks
    turns = rem2pi.(diff(phase.(states)), RoundNearest)
    t = res.sol.t
    speed = -sum(turns) / (t[end] - t[1]) / k
    # the same shape at the start and the end of the window, moved on
    shape(y) = (h=FFTW.rfft(profile(y)[:, r]); h .* cis.(-angle(h[2]) .* (0:(n_x ÷ 2))))
    first_, last_ = shape(states[1]), shape(states[end])
    amp = norm(last_[2:end])
    amp > 1e-3 * abs(last_[1]) || error(
        "the wave died out in a simulation at the set: choose values where one runs, or --from a Turing–Hopf point",
    )
    drift = norm(first_[2:end] .- last_[2:end]) / amp
    drift < 0.3 && abs(speed) > 1e-6 || error(
        "a simulation at the set does not settle on one wave of fixed shape (it still changes by $(round(100drift, digits = 1)) % in 40 time units); try weaker gaps or another --k",
    )
    U = profile(states[end])
    # a wave to the left is the mirror image of one to the right, except with advection
    if speed < 0 && !has_advection(m)
        U, speed = reverse(U; dims=1), -speed
    end
    # an odd number of points
    c = FFTW.rfft(U, 1)[1:(n_x ÷ 2), :]
    return FFTW.irfft(c .* ((n_x - 1) / n_x), n_x - 1, 1), speed
end
