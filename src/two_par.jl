# two_par.jl
# forca continue two-par: the onsets of a uniform steady state followed as
# curves in the plane of two parameters, as AUTO follows fold and Hopf curves.
#
#   Turing (static pattern, k > 0), bulk Hopf (k = 0, ω > 0), Turing–Hopf (waves,
#   k > 0, ω > 0) and real (k = 0, ω = 0, a branch point) onsets: the curve where
#   the peak growth rate of that kind of mode is zero, followed with a predictor
#   along its tangent and a corrector across it, in parameters scaled to the box;
#   folds of the uniform state (where it disappears): the curve of F(u, p) = 0
#   with a singular Jacobian, by pseudo-arclength on (u, p) with a bordered test
#   function.
#
# On the curves: where two of them cross (T/H: a Turing–Hopf point, …), where a
# curve ends because its mode changes kind (BT: a Hopf with ω → 0; LS: a Lifshitz
# point, Turing with k → 0; …) or reaches a fold of the uniform state.
#
# Starting points: every onset along the first parameter at the set's value of the
# second (and along the second, and along the first at a few more values of the
# second), found by find_onsets (onset.jl).

const TWO_PAR_LETTERS = Dict(
    :turing => "T",
    :hopf => "H",
    :turing_hopf => "TH",
    :real => "B",
    :fold => "F",
    :pattern_fold => "PF",
)
const LETTER_ORDER = ["T", "TH", "H", "B", "F"]
"Two curves that meet: the name of the codimension-two point."
const CROSSING_NAMES = Dict(
    Set([:turing, :hopf]) => "Turing–Hopf point",
    Set([:turing, :turing_hopf]) => "Turing and wave onsets meet",
    Set([:hopf, :turing_hopf]) => "Hopf and wave onsets meet",
    Set([:fold, :hopf]) => "zero-Hopf (fold meets Hopf)",
    Set([:fold, :turing]) => "fold meets Turing",
    Set([:fold, :turing_hopf]) => "fold meets waves",
    Set([:real, :turing]) => "branch point meets Turing",
    Set([:real, :hopf]) => "branch point meets Hopf",
    Set([:real, :turing_hopf]) => "branch point meets waves",
)

"""
One point of a curve: the two parameter values, the critical wavenumber and frequency, the
uniform state.
"""
struct CurvePoint
    p::NTuple{2,Float64}
    k::Float64
    ω::Float64
    u::Vector{Float64}
end

"""
    OnsetCurve

A curve of onsets in two parameters: its mode `type` (`:turing`, `:hopf`,
`:turing_hopf`, `:real` or `:fold`), its `name` (T1, H1, TH1, B1, F1), its `points`
in order, and how each end stopped (`ends`): "edge" of the box, "closed" (a loop),
"fold" (the uniform state disappears), "BT", "Lifshitz", "becomes Turing",
"becomes Hopf", "lost" or "max_points".
"""
struct OnsetCurve
    type::Symbol
    name::String
    points::Vector{CurvePoint}
    ends::Vector{String}
end

"""
A codimension-two point: short `label`, long `name`, parameters `p`, `k`, `ω`, and the
curves it is on.
"""
struct Codim2Point
    label::String
    name::String
    p::NTuple{2,Float64}
    k::Float64
    ω::Float64
    curves::Vector{String}
end

"""
    TwoParMap

What [`two_parameter_curves`](@ref) found: the parameter `names`, their `ranges`,
the `set` (its two values), the `dimension` of the field (0: as the model is
set, 1: line, 2: sheet), the `curves`, the codimension-two `points` and the
`regions` between the curves: `xs`, `ys` (centres of a grid of cells), `index`
(the region of each cell, row = ys), `names` and `labels` (x, y, name and how to write it:
`:across`, `:turned` or `:arrow`). `warnings` says what may be missing, such as the
bistable region of a pattern that did not turn round. `model` and `params` are those of the
set.
"""
struct TwoParMap
    names::NTuple{2,String}
    ranges::NTuple{2,Tuple{Float64,Float64}}
    set::NTuple{2,Float64}
    dimension::Int
    curves::Vector{OnsetCurve}
    points::Vector{Codim2Point}
    # what grows where, between the curves (see _regions), or nothing
    regions::Any
    warnings::Vector{String}
    model::Model
    # the parameter values of the set
    params::Any
end

# The problem: level, parameter set, the two names and their ranges; X are the parameters
# scaled to [0, 1]
struct _Plane
    L::Level
    p::Any
    names::NTuple{2,String}
    lo::NTuple{2,Float64}
    width::NTuple{2,Float64}
    continuous_k::Bool
end
_unscale(P::_Plane, X) = (P.lo[1] + X[1] * P.width[1], P.lo[2] + X[2] * P.width[2])
_scale(P::_Plane, v) = [(v[1] - P.lo[1]) / P.width[1], (v[2] - P.lo[2]) / P.width[2]]
function _params(P::_Plane, X)
    v = _unscale(P, X)
    return set_param(set_param(P.p, P.names[1], v[1]), P.names[2], v[2])
end
_inside(X; tol=1e-9) = all(x -> -tol <= x <= 1 + tol, X)

# The peak of mode `type` at X, the state followed from `u`: (status, growth, probe, state,
# peaks). `near`, the peak at a point close by, lets it look only near that wavenumber: far
# faster than the whole dispersion curve (mode_peaks), which a sheet makes slow. Peaks of
# the other kinds of mode are added by _with_peaks.
function _peak_at(P::_Plane, type, X, u; near=nothing)
    q = _params(P, X)
    w = _follow_state(P.L, q, u)
    isnothing(w) && return (status=:lost, g=NaN, probe=nothing, u=u, peaks=nothing)
    pr = isnothing(near) ? nothing : _local_peak(P, type, w, q, near)
    if isnothing(pr) || pr === :far
        same = get(
            ranked_peaks(P.L, w, q; continuous_k=P.continuous_k, only=type), type, Probe[]
        )
        # the highest, or the one most like `near`
        unlike(x) = abs(complex(x.growth - near.growth, x.ω - near.ω)) + abs(x.k - near.k)
        pr = if isempty(same)
            nothing
        elseif isnothing(near)
            same[1]
        else
            same[argmin(unlike.(same))]
        end
    end
    (isnothing(pr) || pr === :gone) &&
        return (status=:gone, g=NaN, probe=nothing, u=w, peaks=nothing)
    return (status=:ok, g=pr.growth, probe=pr, u=w, peaks=nothing)
end

# The peak of the mode that is closest to `near` (the Probe of a point close by), also if
# another mode grows faster: a Probe, :gone if the mode there is of another kind now, :far if
# the peak has moved out of the window around its wavenumber or can't be followed
function _local_peak(P::_Plane, type, u, q, near)
    L, k0 = P.L, near.k
    at(k) = spectra(L, u, q, [k])[1]
    closest(λs) =
        isempty(λs) ? nothing : λs[argmin(abs.(λs .- complex(near.growth, near.ω)))]
    if type in (:hopf, :real) || isnothing(L.field)
        λ = closest(filter(z -> (_is_complex(z) ? :hopf : :real) == type, at(0.0)))
        return isnothing(λ) ? :gone : Probe(real(λ), type, abs(imag(λ)), 0.0)
    end
    k0 > 0 || return :far
    wanted(λ) = (_is_complex(λ) ? :turing_hopf : :turing) == type
    start = closest(at(k0))
    wanted(start) || return :gone
    # follow the mode away from k0 to both sides, as far as it is clear
    if P.continuous_k
        ks = collect(Base.range(0.6k0, 1.4k0; length=9))
        middle = 5
        ks[middle] = k0
    else
        all_ks = _level_ks(L)
        ks = filter(x -> 0.6k0 <= x <= 1.4k0, all_ks)
        length(ks) >= 3 || return :far
        middle = argmin(abs.(ks .- k0))
    end
    λs = [at(k) for k in ks]
    curve = fill(ComplexF64(NaN), length(ks))
    curve[middle] = λs[middle][argmin(abs.(λs[middle] .- start))]
    for side in (1, -1)
        slopes = fill(ComplexF64(NaN), length(λs[middle]))
        j = findfirst(==(curve[middle]), λs[middle])
        i = middle
        while 1 <= i + side <= length(ks)
            next, slopes = _link_modes(at, ks[i], λs[i], slopes, ks[i + side], λs[i + side])
            next[j] == 0 && break
            j = next[j]
            i += side
            curve[i] = λs[i][j]
        end
    end
    g = [isnan(λ) ? -Inf : real(λ) for λ in curve]
    j = argmax(g)
    1 < j < length(ks) && isfinite(g[j - 1]) && isfinite(g[j + 1]) || return :far
    P.continuous_k || return if wanted(curve[j])
        Probe(g[j], type, abs(imag(curve[j])), ks[j])
    else
        :gone
    end
    f = _on_curve(at, ks, curve, j)
    k = _golden_max(x -> real(f(x)), ks[j - 1], ks[j + 1])
    λ = f(k)
    return wanted(λ) ? Probe(real(λ), type, abs(imag(λ)), k) : :gone
end

# A point's growth rates of every kind of mode (for the crossings with other curves)
function _with_peaks(P::_Plane, X, r)
    return merge(
        r,
        (;
            peaks=mode_peaks(
                P.L, r.u, _params(P, X); continuous_k=P.continuous_k, sign_only=true
            )
        ),
    )
end

# Solve growth = 0 on the line X0 + s n, from s = 0, by the secant method; `slope` is a
# guess of d growth / ds
function _correct(P::_Plane, type, X0, n, u, slope, smax; near=nothing)
    s0, r0 = 0.0, _peak_at(P, type, X0, u; near)
    r0.status == :ok || return (ok=false, status=r0.status, r=r0)
    abs(r0.g) < 1e-11 && return (ok=true, X=X0, r=r0, slope=slope)
    s1 = isfinite(slope) && slope != 0 ? clamp(-r0.g / slope, -smax, smax) : 0.1smax
    if s1 == 0
        s1 = 0.1smax
    end
    r1 = _peak_at(P, type, X0 .+ s1 .* n, r0.u; near=isnothing(r0.probe) ? near : r0.probe)
    for _ in 1:25
        r1.status == :ok || return (ok=false, status=r1.status, r=r1)
        abs(r1.g) < 1e-11 && break
        r1.g == r0.g && break
        s2 = s1 - r1.g * (s1 - s0) / (r1.g - r0.g)
        abs(s2) > smax && return (ok=false, status=:far, r=r1)
        s0, r0 = s1, r1
        s1 = s2
        r1 = _peak_at(
            P, type, X0 .+ s1 .* n, r0.u; near=isnothing(r0.probe) ? near : r0.probe
        )
        abs(s1 - s0) < 1e-13 && break
    end
    r1.status == :ok && abs(r1.g) < 1e-8 || return (ok=false, status=:no_convergence, r=r1)
    sl = s1 != s0 && r1.g != r0.g ? (r1.g - r0.g) / (s1 - s0) : slope
    return (ok=true, X=X0 .+ s1 .* n, r=r1, slope=sl)
end

# The unit tangent of the curve growth = 0 at X, from the gradient by finite differences
function _tangent(P::_Plane, type, X, u; h=1e-6, near=nothing)
    r = _peak_at(P, type, X, u; near)
    r.status == :ok || return nothing
    grad = map(1:2) do i
        e = zeros(2)
        e[i] = h
        rp, rm = _peak_at(P, type, X .+ e, r.u; near=r.probe),
        _peak_at(P, type, X .- e, r.u; near=r.probe)
        return rp.status == :ok && rm.status == :ok ? (rp.g - rm.g) / 2h : NaN
    end
    all(isfinite, grad) && norm(grad) > 0 || return nothing
    t = [-grad[2], grad[1]]
    return t ./ norm(t), norm(grad)
end

_point(X, P::_Plane, r) = CurvePoint(_unscale(P, X), r.probe.k, r.probe.ω, copy(r.u))

# Other kinds of mode that grow at a point (from its peaks): type => growth
function _others(peaks, type)
    return Dict(
        t => q.growth for
        (t, q) in peaks if t != type && t in (:turing, :hopf, :turing_hopf, :real)
    )
end

# Follow the onset curve of `type` from X0 (state u0) in direction `dir` (±1 along the
# tangent). `near`: the Probe of the mode at X0. Returns the points (scaled), their results, and how it ended.
function _follow_onset(
    P::_Plane, type, X0, u0, dir; step=0.02, max_points=500, start=X0, near=nothing
)
    t = _tangent(P, type, X0, u0; near)
    isnothing(t) && return Vector{Float64}[], Any[], "lost"
    τ, slope = dir .* t[1], t[2]
    Xs, rs = [X0], Any[_with_peaks(P, X0, _peak_at(P, type, X0, u0; near))]
    ds, dsmin = step / 4, 1e-6
    ending = "max_points"
    while length(Xs) < max_points
        X, r = Xs[end], rs[end]
        n = [-τ[2], τ[1]]
        Xp = X .+ ds .* τ
        c = _correct(P, type, Xp, n, r.u, slope, 0.5ds; near=r.probe)
        if !c.ok
            ds /= 2
            if ds < dsmin
                ending = c.status == :lost ? "fold" : _why_gone(type, rs)
                break
            end
            continue
        end
        Xn = c.X
        if !_inside(Xn)
            # where the curve leaves the box: on the segment X → Xn, solve on the edge it
            # crosses
            e = _edge_point(P, type, X, Xn, r.u, r.probe)
            if !isnothing(e)
                push!(Xs, e[1])
                push!(rs, _with_peaks(P, e...))
            end
            ending = "edge"
            break
        end
        τn = (Xn .- X) ./ norm(Xn .- X)
        # turned too sharply: smaller steps
        if dot(τn, τ) < 0.5
            ds /= 2
            if ds < dsmin
                ending = "lost"
                break
            end
            continue
        end
        push!(Xs, Xn)
        push!(rs, _with_peaks(P, Xn, c.r))
        τ, slope = τn, c.slope
        if length(Xs) > 10 && norm(Xn .- start) < 1.5ds
            push!(Xs, copy(start))
            push!(rs, rs[1])
            ending = "closed"
            break
        end
        ds = min(1.5ds, step)
    end
    return Xs, rs, ending
end

# The point on the edge of the box between X (inside) and Y (outside), on the curve
function _edge_point(P::_Plane, type, X, Y, u, near)
    t = 1.0
    for i in 1:2, b in (0.0, 1.0)
        if (Y[i] - b) * (X[i] - b) < 0
            t = min(t, (b - X[i]) / (Y[i] - X[i]))
        end
    end
    Z = X .+ t .* (Y .- X)
    # along the edge: the coordinate that is on the edge stays, the other moves
    i = argmin([min(abs(Z[1]), abs(Z[1] - 1)), min(abs(Z[2]), abs(Z[2] - 1))])
    n = zeros(2)
    n[3 - i] = 1.0
    Z[i] = round(Z[i])
    # shorter where the state changes fast along the edge and is lost
    for reach in (0.05, 0.005, 5e-4)
        c = _correct(P, type, Z, n, u, NaN, reach; near)
        c.ok && _inside(c.X; tol=1e-6) && return clamp.(c.X, 0, 1), c.r
    end
    return nothing
end

# Why a curve could not go on: its mode changed kind (from the trend of k and ω along it)
function _why_gone(type, rs)
    ks = [r.probe.k for r in rs if r.status == :ok]
    ωs = [r.probe.ω for r in rs if r.status == :ok]
    isempty(ks) && return "lost"
    small(v) = v[end] < 0.1 * maximum(v)
    type == :hopf && small(ωs) && return "BT"
    type == :turing && small(ks) && return "Lifshitz"
    type == :turing_hopf && small(ωs) && return "becomes Turing"
    type == :turing_hopf && small(ks) && return "becomes Hopf"
    return "lost"
end

const END_POINTS = Dict(
    "BT" => ("BT", "Bogdanov–Takens (Hopf with ω → 0)"),
    "Lifshitz" => ("LS", "Lifshitz point (Turing with k → 0)"),
    "becomes Turing" => ("TH→T", "waves become static (ω → 0)"),
    "becomes Hopf" => ("TH→H", "waves become uniform (k → 0)"),
)

# Where another kind of mode starts or stops growing between two points of a curve: the
# crossing, by bisection
function _crossing(P::_Plane, type, other, Xa, ra, Xb, rb)
    ga(r) =
        if (r.status == :ok || r.status == :gone) &&
            !isnothing(r.peaks) &&
            haskey(r.peaks, other)
            r.peaks[other].growth
        else
            -Inf
        end
    sa = ga(ra) > 0
    lo, hi, rlo = 0.0, 1.0, ra
    X, r, own = Xa, ra, ra.probe
    for _ in 1:30
        mid = (lo + hi) / 2
        Y = Xa .+ mid .* (Xb .- Xa)
        d = Xb .- Xa
        n = [-d[2], d[1]] ./ norm(d)
        c = if type == :fold
            (ok=true, X=Y, r=rlo)
        else
            _correct(P, type, Y, n, rlo.u, NaN, norm(d); near=rlo.probe)
        end
        c.ok || break
        q = _params(P, c.X)
        pk = mode_peaks(P.L, c.r.u, q; continuous_k=P.continuous_k, only=other)
        g = haskey(pk, other) ? pk[other].growth : -Inf
        X, own = c.X, c.r.probe
        r = (status=:ok, g=c.r.g, probe=get(pk, other, nothing), u=c.r.u, peaks=pk)
        if (g > 0) == sa
            lo, rlo = mid, c.r
        else
            hi = mid
        end
        hi - lo < 1e-7 && break
    end
    # the wavenumber and frequency of both modes: k of the one with a pattern, ω of the one
    # that oscillates
    probes = filter(!isnothing, [own, r.probe])
    return X,
    maximum((q.k for q in probes); init=0.0),
    maximum((q.ω for q in probes); init=0.0)
end

# ---- folds of the uniform state -------------------------------------------

# F(u, p) = 0 and the bordered test function σ(u, p) = 0 (σ = 0 where the Jacobian is
# singular)
function _fold_system(P::_Plane, z, b, c)
    n = length(z) - 2
    u, X = z[1:n], z[(n + 1):(n + 2)]
    q = _params(P, X)
    J = jacobian(u, P.L.model, q)
    M = [J b; c' 0.0]
    s = try
        (M \ vcat(zeros(n), 1.0))[end]
    catch
        NaN
    end
    return vcat(rhs(u, P.L.model, q), s)
end

function _fd_jacobian(f, z; h=1e-7)
    f0 = f(z)
    D = zeros(length(f0), length(z))
    for j in eachindex(z)
        e = zeros(length(z))
        e[j] = h * (1 + abs(z[j]))
        D[:, j] = (f(z .+ e) .- f(z .- e)) ./ (2e[j])
    end
    return D, f0
end

function _border(P::_Plane, z)
    n = length(z) - 2
    F = svd(jacobian(z[1:n], P.L.model, _params(P, z[(n + 1):(n + 2)])))
    return F.V[:, end], F.U[:, end]
end

# Newton on the fold system plus τ ⋅ (z - zp) = 0
function _fold_newton(P::_Plane, zp, τ, b, c; tol=1e-10)
    z = copy(zp)
    for _ in 1:20
        f(w) = vcat(_fold_system(P, w, b, c), dot(τ, w .- zp))
        D, f0 = _fd_jacobian(f, z)
        all(isfinite, f0) || return nothing
        norm(f0) < tol && return z
        δ = try
            D \ f0
        catch
            return nothing
        end
        z = z .- δ
        norm(δ) < 1e-12 * (1 + norm(z)) && return z
    end
    return norm(vcat(_fold_system(P, z, b, c))) < 1e-8 ? z : nothing
end

function _fold_tangent(P::_Plane, z, b, c, old)
    D, _ = _fd_jacobian(w -> _fold_system(P, w, b, c), z)
    t = nullspace(D)[:, end]
    if !(isnothing(old) || dot(t, old) >= 0)
        t = -t
    end
    return t ./ norm(t)
end

# Follow the fold curve through (u0, X0) in direction dir
function _follow_fold(P::_Plane, X0, u0, dir; step=0.02, max_points=500, start=X0)
    n = length(u0)
    z = vcat(u0, X0)
    b, c = _border(P, z)
    # land on the fold: Newton with the second parameter fixed
    z = _fold_newton(P, z, vcat(zeros(n + 1), 1.0), b, c)
    isnothing(z) && return Vector{Float64}[], Vector{Float64}[], "lost"
    τ = dir .* _fold_tangent(P, z, b, c, nothing)
    zs = [z]
    ds = step / 4
    ending = "max_points"
    while length(zs) < max_points
        zn = _fold_newton(P, zs[end] .+ ds .* τ, τ, b, c)
        if isnothing(zn) || norm(zn[(n + 1):end] .- zs[end][(n + 1):end]) > 2step
            ds /= 2
            if ds < 1e-6
                ending = "lost"
                break
            end
            continue
        end
        if !_inside(zn[(n + 1):end])
            X, Y = zs[end][(n + 1):end], zn[(n + 1):end]
            t = 1.0
            for i in 1:2, bd in (0.0, 1.0)
                if (Y[i] - bd) * (X[i] - bd) < 0
                    t = min(t, (bd - X[i]) / (Y[i] - X[i]))
                end
            end
            ze = zs[end] .+ t .* (zn .- zs[end])
            # onto the curve, on the edge: the coordinate that reached it is held there
            i = argmin([min(abs(ze[n + j]), abs(ze[n + j] - 1)) for j in 1:2])
            ze[n + i] = round(ze[n + i])
            e = zeros(n + 2)
            e[n + i] = 1.0
            zf = _fold_newton(P, ze, e, b, c)
            push!(zs, isnothing(zf) ? ze : zf)
            ending = "edge"
            break
        end
        push!(zs, zn)
        b, c = _border(P, zn)
        τ = _fold_tangent(P, zn, b, c, τ)
        if length(zs) > 10 && norm(zn[(n + 1):end] .- start) < 1.5ds
            push!(zs, zs[1])
            ending = "closed"
            break
        end
        ds = min(1.5ds, step)
    end
    return [z[(n + 1):end] for z in zs], [z[1:n] for z in zs], ending
end

# ---- folds of the static patterns -------------------------------------------
#
# The static pattern that branches off a Turing curve folds back where it stops existing:
# up to there both the pattern and the uniform state can be stable (when the onset is
# subcritical), so the fold curve is the far edge of bistability. Followed like the onset
# curves: a step along the curve, then the fold is solved for on the line across it,
# by following the pattern along that line (pseudo-arclength in the pattern and the
# position s on the line) to where the branch turns back. The pattern has the wavenumber
# of the Turing onset at the same value of the second parameter, as forca continue pattern
# has row by row (a fixed one if the Turing curve doubles back in the second parameter).

# The pattern problem on the line X0 + s n of the plane
struct _PatternLine
    P::_Plane
    # parameters (without conduction delays on a sheet: the pattern is static anyway)
    p::Any
    X0::Vector{Float64}
    n::Vector{Float64}
    # value of the second parameter => wavenumber
    kfun::Any
    # for its cosines; the wavenumber is set at each s
    g::HalfWave
end
_line_X(Lp::_PatternLine, s) = Lp.X0 .+ s .* Lp.n
function _line_pg(Lp::_PatternLine, s)
    X = _line_X(Lp, s)
    v = _unscale(Lp.P, X)
    q = set_param(set_param(Lp.p, Lp.P.names[1], v[1]), Lp.P.names[2], v[2])
    k = Lp.kfun(v[2])
    return q, HalfWave(k, Lp.g.H, Lp.g.x .* (Lp.g.k / k), Lp.g.C, Lp.g.T)
end

# Newton on [pattern equations; c ⋅ (U, s) = d], as _pattern_newton with the position on the
# line as parameter
function _line_newton(Lp::_PatternLine, U, v, c, d; max_iter=12, tol=1e-11)
    m = Lp.P.L.model
    U = copy(U)
    N = length(U)
    function F(U, v)
        pg = _line_pg(Lp, v)
        return vec(pattern_residual(m, pg[1], pg[2], U))
    end
    A = zeros(N + 1, N + 1)
    for it in 1:max_iter
        f = F(U, v)
        r = dot(view(c, 1:N), vec(U)) + c[N + 1] * v - d
        all(isfinite, f) || return nothing
        h = 1e-7
        q, g = _line_pg(Lp, v)
        _pattern_jacobian!(view(A, 1:N, 1:N), m, q, g, U)
        A[1:N, N + 1] .= (F(U, v + h) .- F(U, v - h)) ./ 2h
        A[N + 1, :] .= c
        LU = lu!(A; check=false)
        issuccess(LU) || return nothing
        δ = LU \ vcat(f, r)
        all(isfinite, δ) || return nothing
        U .-= reshape(view(δ, 1:N), size(U))
        v -= δ[N + 1]
        maximum(abs, δ) <= tol * (1 + maximum(abs, U)) &&
            return U, v, it, LU \ [zeros(N); 1.0]
    end
    return nothing
end

# The fold of the pattern on a line: from U (near it), the branch is followed to where it
# turns back. c: the direction in which the pattern changes at the last fold (the constraint
# that picks the point of the branch to start from). Returns (U, s, direction of change) or
# nothing.
function _fold_on_line(Lp::_PatternLine, U0, c, w; h0=0.02)
    N = length(U0)
    pack(U, s) = vcat(vec(U), s)
    unit(ż) = normalize(w .* ż)
    st = _line_newton(Lp, U0, 0.0, c, dot(c, pack(U0, 0.0)))
    isnothing(st) && return nothing
    q0 = (U=st[1], s=st[2], t=unit(st[4]))
    function arc(q, t, h)
        z = pack(q.U, q.s) .+ h .* t ./ w
        cn = t .* w
        r = _line_newton(Lp, reshape(z[1:N], size(U0)), z[N + 1], cn, dot(cn, z))
        isnothing(r) && return nothing
        tq = unit(r[4])
        if dot(tq, t) < 0
            tq = -tq
        end
        return (U=r[1], s=r[2], t=tq)
    end
    # walk along the branch, both ways, until the parameter part of the tangent changes sign
    for dir in (1, -1), h in (h0, 4h0)
        q, t = q0, dir .* q0.t
        for _ in 1:6
            r = arc(q, t, h)
            isnothing(r) && break
            if t[end] * r.t[end] <= 0
                # between q and r: false position on the distance along the branch
                a, b, lo, hi, best = t[end], r.t[end], 0.0, h, r
                for _ in 1:40
                    x = (lo * b - hi * a) / (b - a)
                    sx = arc(q, t, x)
                    isnothing(sx) && break
                    best, d = sx, sx.t[end]
                    (abs(d) < 1e-10 || hi - lo < 1e-10) && break
                    d * a > 0 ? ((lo, a) = (x, d)) : ((hi, b) = (x, d))
                end
                return best.U, best.s, vcat(best.t[1:N] ./ w[1:N], 0.0)
            end
            abs(r.t[end]) > abs(t[end]) && q !== q0 && break      # going away from the fold
            q, t = r, r.t
        end
    end
    return nothing
end

# The wavenumber of the patterns along a Turing curve, as a function of the second parameter
function _wavenumber_along(c::OnsetCurve, k0)
    y, k = [q.p[2] for q in c.points], [q.k for q in c.points]
    d = diff(y)
    (all(>(0), d) || all(<(0), d)) || return _ -> k0
    o = sortperm(y)
    y, k = y[o], k[o]
    return function (v)
        v <= y[1] && return k[1]
        v >= y[end] && return k[end]
        i = searchsortedlast(y, v)
        return k[i] + (k[i + 1] - k[i]) * (v - y[i]) / (y[i + 1] - y[i])
    end
end

# The fold curves of the static patterns that branch off Turing curve `turing`: the pattern
# is followed along the first parameter from the curve's point nearest the set's row
# (`set2`, the set's value of the second parameter), and each fold it has is followed in the
# plane. Returns the curves (scaled points, patterns, how the ends stopped), the wavenumber
# function, and what may have been missed ("" if nothing).
function _pattern_fold_curves(
    P::_Plane, turing::OnsetCurve, set2; step=0.02, max_points=500
)
    L, m = P.L, P.L.model
    i = argmin([abs(q.p[2] - set2) for q in turing.points])
    pt = turing.points[i]
    row = set_param(P.p, P.names[2], pt.p[2])
    # which side of the onset is unstable
    δ = 1e-4 * P.width[1]
    peaks = mode_peaks(
        L,
        pt.u,
        set_param(row, P.names[1], pt.p[1] + δ);
        continuous_k=P.continuous_k,
        only=:turing,
    )
    above = haskey(peaks, :turing) && peaks[:turing].growth > 0
    o = _onset_at(L, row, P.names[1], pt.p[1], pt.p[1], pt.u, :turing, 0.0, pt.k, above)
    rng = (P.lo[1], P.lo[1] + P.width[1])
    f = only(follow_patterns(m, row, P.names[1], [o], rng))
    br = f.branch
    isnothing(br) && return Any[], nothing, f.note
    kfun = _wavenumber_along(turing, pt.k)
    p = field_dimension(m) == 2 ? without_delays(m, P.p) : P.p
    r = variable_index(m, m.record[1])
    out = Any[]
    for v in br.folds
        j = findfirst(q -> q.param == v, br.points)
        isnothing(j) && continue
        U = br.points[j].U
        H = size(U, 1) - 1
        g = HalfWave(pt.k, H)
        M, n = size(U)
        base = max(_amplitude(U, r), 1e-8)
        w = vcat(fill(1 / (base * sqrt(M * n)), M * n), 1.0)
        X0 = _scale(P, (v, pt.p[2]))
        println(
            @sprintf(
                "  pattern fold at %s = %.6g, %s = %.6g: following it",
                P.names[1],
                v,
                P.names[2],
                pt.p[2]
            ),
        )
        flush(stdout)
        halves = map((1, -1)) do dir
            return _follow_pattern_fold(P, p, kfun, g, X0, U, dir, w, r; step, max_points)
        end
        (Xf, Uf, e1), (Xb, Ub, e2) = halves
        isempty(Xf) && isempty(Xb) && continue
        Xs = vcat(reverse(Xb), isempty(Xb) ? Xf : Xf[2:end])
        Us = vcat(reverse(Ub), isempty(Ub) ? Uf : Uf[2:end])
        # a point on the side of the fold where the pattern exists (towards the onset)
        side = X0 .+ [1e-3 * sign(pt.p[1] - v), 0.0]
        push!(out, (Xs, Us, [e2, e1], side))
    end
    at = @sprintf(" (followed at %s = %.6g)", P.names[2], pt.p[2])
    return out, kfun, isempty(br.warning) ? "" : br.warning * at
end

# One direction of a pattern-fold curve from the fold (X0, U0)
function _follow_pattern_fold(
    P::_Plane, p, kfun, g, X0, U0, dir, w, r; step=0.02, max_points=500
)
    N = length(U0)
    perp(t) = [-t[2], t[1]]
    # the first step: up or down in the second parameter, the fold solved for along the
    # first
    Lp = _PatternLine(P, p, X0, [1.0, 0.0], kfun, g)
    c0 = _fold_direction(Lp, U0, w)
    isnothing(c0) && return Vector{Float64}[], Matrix{Float64}[], "lost"
    first_fold = _fold_on_line(Lp, U0, c0, w)
    isnothing(first_fold) && return Vector{Float64}[], Matrix{Float64}[], "lost"
    Xs, Us, cs = [_line_X(Lp, first_fold[2])], [first_fold[1]], [first_fold[3]]
    # first try up or down in the second parameter; if the curve runs along the first, along
    # that
    starts = [[0.0, Float64(dir)], [Float64(dir), 0.0]]
    τ = popfirst!(starts)
    ds = step / 4
    amp0 = _amplitude(U0, r)
    ending = "max_points"
    while length(Xs) < max_points
        Xp = Xs[end] .+ ds .* τ
        Lp = _PatternLine(P, p, Xp, perp(τ), kfun, g)
        fr = _fold_on_line(Lp, Us[end], cs[end], w)
        ok = !isnothing(fr) && abs(fr[2]) < ds
        if ok
            Xn = _line_X(Lp, fr[2])
            τn = normalize(Xn .- Xs[end])
            ok = dot(τn, τ) > 0.5
        end
        if !ok
            ds /= 2
            if ds < 1e-4 && length(Xs) == 1 && !isempty(starts)
                τ, ds = popfirst!(starts), step / 4
                continue
            end
            ds < 1e-5 && (
                ending=_amplitude(Us[end], r) < 0.1 * amp0 ? "meets Turing" : "lost";
                break
            )
            continue
        end
        if !_inside(Xn)
            # on the edge: the fold solved for along it
            t = 1.0
            for i in 1:2, b in (0.0, 1.0)
                if (Xn[i] - b) * (Xs[end][i] - b) < 0
                    t = min(t, (b - Xs[end][i]) / (Xn[i] - Xs[end][i]))
                end
            end
            Z = Xs[end] .+ t .* (Xn .- Xs[end])
            i = argmin([min(abs(Z[1]), abs(Z[1] - 1)), min(abs(Z[2]), abs(Z[2] - 1))])
            Z[i] = round(Z[i])
            e = zeros(2)
            e[3 - i] = 1.0
            fe = _fold_on_line(_PatternLine(P, p, Z, e, kfun, g), fr[1], fr[3], w)
            if !isnothing(fe) && _inside(Z .+ fe[2] .* e; tol=1e-6)
                push!(Xs, clamp.(Z .+ fe[2] .* e, 0, 1))
                push!(Us, fe[1])
                push!(cs, fe[3])
            end
            ending = "edge"
            break
        end
        push!(Xs, Xn)
        push!(Us, fr[1])
        push!(cs, fr[3])
        τ = τn
        if _amplitude(fr[1], r) < 0.02 * amp0
            ending = "meets Turing"
            break
        end
        ds = min(1.5ds, step)
    end
    return Xs, Us, ending
end

# The direction in which the pattern changes at a fold: the null vector of the pattern
# Jacobian
function _fold_direction(Lp::_PatternLine, U, w)
    q, g = _line_pg(Lp, 0.0)
    J = _pattern_jacobian(Lp.P.L.model, q, g, U)
    v = svd(J).V[:, end]
    return all(isfinite, v) ? vcat(v, 0.0) : nothing
end

# ---- regions between the curves --------------------------------------------
#
# The curves cut the box into regions. On a grid of cells, the cells that a curve passes
# through are walls; the rest falls into connected regions, and each is named by the linear
# stability of the uniform state at one point inside it (as far from the walls as possible),
# the state followed there from the set. Where nothing grows, a region next to a pattern
# fold, on the side where the pattern exists, is bistable; next to a Turing curve in
# `unresolved`, whose pattern was not followed to its fold, it is only perhaps bistable.

const REGION_WORDS = Dict(
    :turing => "Turing",
    :hopf => "bulk oscillation",
    :turing_hopf => "waves",
    :real => "uniform state unstable (k = 0)",
    :short_wave => "short waves",
)

function _region_name(P::_Plane, X0, u0, X, near_pf, pattern_side, unknown)
    # the state, followed from the set in small steps (straight, else round a corner)
    function walk(path)
        u = u0
        for (A, B) in zip(path[1:(end - 1)], path[2:end])
            h0 = min(1.0, 0.005 / max(norm(B .- A), 1e-12))
            t, h = 0.0, h0
            while t < 1
                tn = min(t + h, 1.0)
                w = _follow_state(P.L, _params(P, A .+ (B .- A) .* tn), u)
                # it changes fast here: smaller steps, or it is gone
                if isnothing(w)
                    h /= 2
                    h < 1e-3 * h0 && return nothing
                    continue
                end
                t, u, h = tn, w, min(2h, h0)
            end
        end
        return u
    end
    u = walk([X0, X])
    if isnothing(u)
        u = walk([X0, [X[1], X0[2]], X])
    end
    if isnothing(u)
        u = walk([X0, [X0[1], X[2]], X])
    end
    point = isnothing(P.L.field)
    isnothing(u) && return point ? "steady state gone" : "uniform state gone"
    # the uniform (k = 0) mode grows also when Re λ rises from k = 0 to a larger peak
    # elsewhere
    peaks = _peaks_with_uniform(P.L, u, _params(P, X); continuous_k=P.continuous_k)
    return _region_word(
        peaks,
        point,
        () -> any(((pf, Xs),) -> _same_side(Xs, X, pattern_side[pf]), near_pf),
        () -> unknown,
    )
end

# One numeral for each region name, the same in every figure and in the app (app/diagram.py
# has a copy): a figure without a region skips its numeral. Other names take VIII, IX, ...
# in alphabetical order among the names of that figure.
const REGION_NUMERALS = [
    "Uniform state" => "I",
    "Steady state stable" => "I",
    "Bistability" => "II",
    "Perhaps bistable" => "II?",
    "Turing" => "III",
    "Turing + bulk oscillation" => "IV",
    "Bulk oscillation" => "V",
    "Oscillation (Hopf)" => "V",
    "Waves" => "VI",
    "Steady state unstable" => "VII",
]
const _MORE_NUMERALS = (
    "VIII", "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI", "XVII", "XVIII", "XIX", "XX"
)
"""
    region_numerals(names) -> Dict

The Roman numeral of each region name (`REGION_NUMERALS`), and the names in the order of
their numerals.
"""
function region_numerals(names)
    fixed = Dict(REGION_NUMERALS)
    others = sort(unique(filter(n -> !haskey(fixed, n), collect(names))))
    out = Dict(n => fixed[n] for n in names if haskey(fixed, n))
    foreach(((i, n),) -> out[n] = _MORE_NUMERALS[min(i, end)], enumerate(others))
    rank(n) =
        if haskey(fixed, n)
            findfirst(p -> p.first == n, REGION_NUMERALS)
        else
            length(REGION_NUMERALS) + findfirst(==(n), others)
        end
    return out, sort(unique(collect(names)); by=rank)
end

# The name of a region from the modes that grow there; `bistable()` says if a stable pattern
# is there too, `unknown()` if one may be, because the pattern's branch stopped too soon to
# tell
function _region_word(peaks, point, bistable, unknown=() -> false)
    grows = [
        t for t in (:turing, :hopf, :turing_hopf, :real, :short_wave) if
        haskey(peaks, t) && peaks[t].growth > 1e-9
    ]
    if isempty(grows)
        bistable() && return "Bistability"
        !point && unknown() && return "Perhaps bistable"
        return point ? "Steady state stable" : "Uniform state"
    end
    point && return :hopf in grows ? "Oscillation (Hopf)" : "Steady state unstable"
    name = join([REGION_WORDS[t] for t in grows], " + ")
    return uppercase(name[1:1]) * name[2:end]
end

# The peaks of the growth of the uniform state, with the uniform (k = 0) mode itself when it
# grows
function _peaks_with_uniform(L::Level, u, p; continuous_k=true)
    peaks = mode_peaks(L, u, p; continuous_k, sign_only=true)
    λ0 = _leading(L, u, p, 0.0)
    if real(λ0) > 1e-9 && !haskey(peaks, :hopf) && !haskey(peaks, :real)
        t0 = _is_complex(λ0) ? :hopf : :real
        peaks[t0] = Probe(real(λ0), t0, abs(imag(λ0)), 0.0)
    end
    return peaks
end

# Whether points X and Y are on the same side of the polyline Xs (each judged at its nearest
# segment)
function _same_side(Xs, X, Y)
    function side(Z)
        best, sgn = Inf, 0.0
        for i in 1:(length(Xs) - 1)
            A, B = Xs[i], Xs[i + 1]
            d = B .- A
            L2 = dot(d, d)
            L2 > 0 || continue
            t = clamp(dot(Z .- A, d) / L2, 0, 1)
            dist = norm(A .+ t .* d .- Z)
            if dist < best
                (best, sgn) = (dist, sign(d[1] * (Z[2] - A[2]) - d[2] * (Z[1] - A[1])))
            end
        end
        return sgn
    end
    return side(X) == side(Y)
end

function _regions(
    P::_Plane, X0, u0, curves, pattern_side, unresolved=String[]; n=200, min_cells=30
)
    # 0, or the curve (index) that passes through the cell
    wall = zeros(Int, n, n)
    cell(x) = clamp(floor(Int, x * n) + 1, 1, n)
    scaled = [[_scale(P, q.p) for q in c.points] for c in curves]
    for (ci, Xs) in enumerate(scaled), i in 1:(length(Xs) - 1)
        A, B = Xs[i], Xs[i + 1]
        m = max(1, ceil(Int, 4n * norm(B .- A)))
        for j in 0:m
            Z = A .+ (B .- A) .* (j / m)
            wall[cell(Z[2]), cell(Z[1])] = ci
        end
    end
    # connected regions of the other cells
    comp = zeros(Int, n, n)
    sizes = Int[]
    for j in 1:n, i in 1:n
        (wall[i, j] == 0 && comp[i, j] == 0) || continue
        push!(sizes, 0)
        c = length(sizes)
        stack = [(i, j)]
        comp[i, j] = c
        while !isempty(stack)
            a, b = pop!(stack)
            sizes[c] += 1
            for (da, db) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                x, y = a + da, b + db
                1 <= x <= n && 1 <= y <= n && wall[x, y] == 0 && comp[x, y] == 0 || continue
                comp[x, y] = c
                push!(stack, (x, y))
            end
        end
    end
    # distance of each cell from the walls and the edges (steps), to choose the point that
    # names a region
    dist = fill(typemax(Int), n, n)
    queue = Tuple{Int,Int}[]
    for j in 1:n, i in 1:n
        if wall[i, j] != 0
            dist[i, j] = 0
            push!(queue, (i, j))
        end
    end
    head = 1
    while head <= length(queue)
        a, b = queue[head]
        head += 1
        for (da, db) in ((1, 0), (-1, 0), (0, 1), (0, -1))
            x, y = a + da, b + db
            1 <= x <= n && 1 <= y <= n && dist[x, y] > dist[a, b] + 1 || continue
            dist[x, y] = dist[a, b] + 1
            push!(queue, (x, y))
        end
    end
    names, index, labels = String[],
    zeros(Int, n, n),
    Tuple{Float64,Float64,String,Symbol}[]
    pfs = [(c.name, scaled[ci]) for (ci, c) in enumerate(curves) if c.type == :pattern_fold]
    # largest first: a name is written once, in its largest region
    for c in sortperm(sizes; rev=true)
        sizes[c] >= min_cells || continue
        cells = findall(==(c), comp)
        room(I) = min(dist[I], I[1], I[2], n + 1 - I[1], n + 1 - I[2])
        best = cells[argmax(room.(cells))]
        X = [(best[2] - 0.5) / n, (best[1] - 0.5) / n]
        # pattern folds that this region touches
        touching = Set{Int}()
        for I in cells, (da, db) in ((1, 0), (-1, 0), (0, 1), (0, -1))
            x, y = I[1] + da, I[2] + db
            1 <= x <= n && 1 <= y <= n && wall[x, y] != 0 && push!(touching, wall[x, y])
        end
        near_pf = [
            (nm, Xs) for (nm, Xs) in pfs if any(ci -> curves[ci].name == nm, touching)
        ]
        name = _region_name(
            P,
            X0,
            u0,
            X,
            near_pf,
            pattern_side,
            any(ci -> curves[ci].name in unresolved, touching),
        )
        k = findfirst(==(name), names)
        if isnothing(k)
            push!(names, name)
            k = length(names)
        end
        index[cells] .= k
        # its name: across the region if it fits there (a letter is about 1/80 of the plot),
        # else turned along it, else outside with an arrow to it
        any(l -> l[3] == name, labels) && continue
        a, b = best[2], best[2]
        while a > 1 && comp[best[1], a - 1] == c
            a -= 1
        end
        while b < n && comp[best[1], b + 1] == c
            b += 1
        end
        lo, hi = best[1], best[1]
        while lo > 1 && comp[lo - 1, best[2]] == c
            lo -= 1
        end
        while hi < n && comp[hi + 1, best[2]] == c
            hi += 1
        end
        need = 0.05          # a Roman numeral
        if (b - a + 1) / n >= need
            push!(labels, (_unscale(P, [(a + b - 1) / 2n, X[2]])..., name, :across))
        elseif (hi - lo + 1) / n >= need && (b - a + 1) / n >= 0.035
            push!(labels, (_unscale(P, [X[1], (lo + hi - 1) / 2n])..., name, :turned))
        else
            push!(labels, (_unscale(P, [X[1], (lo + hi - 1) / 2n])..., name, :arrow))
        end
    end
    # the walls and the smallest regions take the region next to them
    for _ in 1:n
        any(==(0), index) || break
        new = copy(index)
        for j in 1:n, i in 1:n
            index[i, j] == 0 || continue
            for (da, db) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                x, y = i + da, j + db
                if 1 <= x <= n && 1 <= y <= n && index[x, y] != 0
                    new[i, j] = index[x, y]
                    break
                end
            end
        end
        index = new
    end
    xs = [P.lo[1] + (j - 0.5) / n * P.width[1] for j in 1:n]
    ys = [P.lo[2] + (i - 0.5) / n * P.width[2] for i in 1:n]
    return (; xs, ys, index, names, labels)
end

# ---- the whole plane --------------------------------------------------------

# Starting points: onsets along lines of the box, with the state followed to each line
function _seeds(P::_Plane, X0, u0; n_steps=100)
    out = Tuple{Symbol,Vector{Float64},Vector{Float64},Probe}[]
    # with wavenumbers that vary continuously, a coarser grid of them finds the same onsets
    # (each is solved for exactly, between grid points too) in a fraction of the time, which
    # matters on a sheet
    L = P.L
    if P.continuous_k && !isnothing(L.field) && length(L.field.ks) > 100
        ks = L.field.ks
        P = _Plane(
            Level(
                L.name,
                L.model,
                L.settings,
                FieldSettings(unique(vcat(ks[1:cld(length(ks), 75):end], ks[end]))),
            ),
            P.p,
            P.names,
            P.lo,
            P.width,
            true,
        )
    end
    # (the other lines only look for curves that the first misses, in coarser steps)
    function along(i, X, u; n_steps=n_steps ÷ 2)
        q = _params(P, X)
        rng = (P.lo[i], P.lo[i] + P.width[i])
        for o in
            find_onsets(P.L, q, P.names[i], u, rng; n_steps, continuous_k=P.continuous_k)
            Y = copy(X)
            Y[i] = (o.param - P.lo[i]) / P.width[i]
            push!(out, (o.type, Y, o.state, Probe(0.0, o.type, o.ω, o.k)))
        end
    end
    along(1, X0, u0; n_steps)
    along(2, X0, u0)
    # more lines along the first parameter, at other values of the second: the state carried
    # there in small steps
    for y in (0.1, 0.5, 0.9)
        X, u = copy(X0), u0
        steps = max(1, ceil(Int, abs(y - X0[2]) / 0.01))
        for s in 1:steps
            X[2] = X0[2] + (y - X0[2]) * s / steps
            w = _follow_state(P.L, _params(P, X), u)
            if isnothing(w)
                u = nothing
                break
            end
            u = w
        end
        isnothing(u) || along(1, X, u)
    end
    return out
end

_near_curve(Xs, X; tol=0.02) = any(Y -> norm(Y .- X) < tol, Xs)

"""
    two_parameter_curves(level, p, u, names, range1, range2; step = 0.02, max_points = 500, continuous_k = true, dimension = 0)

Follow every onset of the uniform steady state `u` of set `p` as a curve in the
plane of parameters `names` over `range1` × `range2`. `step` is the largest step
along a curve, as a fraction of the box; `max_points` the most points per curve
and direction. Returns a [`TwoParMap`](@ref).
"""
function two_parameter_curves(
    L::Level,
    p,
    u,
    names,
    range1,
    range2;
    step=0.02,
    max_points=500,
    continuous_k=true,
    dimension=0,
    patterns=true,
)
    lo = (range1[1], range2[1])
    width = (range1[2] - range1[1], range2[2] - range2[1])
    P = _Plane(L, p, (String(names[1]), String(names[2])), lo, width, continuous_k)
    set = (
        Float64(getproperty(p, Symbol(names[1]))), Float64(getproperty(p, Symbol(names[2])))
    )
    X0 = _scale(P, set)
    curves, points = OnsetCurve[], Codim2Point[]
    traced = Dict{Symbol,Vector{Vector{Float64}}}()
    counts = Dict{Symbol,Int}()
    for (type, Xs0, us0, near) in _seeds(P, X0, u)
        type in (:turing, :hopf, :turing_hopf, :real, :fold) || continue
        _near_curve(get(traced, type, Vector{Float64}[]), Xs0) && continue
        counts[type] = get(counts, type, 0) + 1
        name = TWO_PAR_LETTERS[type] * string(counts[type])
        println(
            "Following $name ($(TYPE_NAMES[type])) from $(names[1]) = $(@sprintf("%.6g", _unscale(P, Xs0)[1])), $(names[2]) = $(@sprintf("%.6g", _unscale(P, Xs0)[2]))",
        )
        flush(stdout)
        if type == :fold
            fwd, ufwd, e1 = _follow_fold(P, Xs0, us0, 1; step, max_points)
            bwd, ubwd, e2 = if e1 == "closed"
                (Vector{Float64}[], Vector{Float64}[], "closed")
            else
                _follow_fold(P, Xs0, us0, -1; step, max_points)
            end
            Xs = vcat(reverse(bwd), fwd[2:end])
            us = vcat(reverse(ubwd), ufwd[2:end])
            if isempty(Xs)
                Xs, us = fwd, ufwd
            end
            pts = [CurvePoint(_unscale(P, X), 0.0, 0.0, w) for (X, w) in zip(Xs, us)]
            rs = map(zip(Xs, us)) do (X, w)
                q = _params(P, X)
                return (
                    status=:ok,
                    g=0.0,
                    probe=Probe(0.0, :fold, 0.0, 0.0),
                    u=w,
                    peaks=mode_peaks(L, w, q; continuous_k),
                )
            end
        else
            fwd, rf, e1 = _follow_onset(P, type, Xs0, us0, 1; step, max_points, near)
            bwd, rb, e2 = if e1 == "closed"
                (Vector{Float64}[], Any[], "closed")
            else
                _follow_onset(P, type, Xs0, us0, -1; step, max_points, near)
            end
            Xs = isempty(bwd) ? fwd : vcat(reverse(bwd), fwd[2:end])
            rs = isempty(bwd) ? rf : vcat(reverse(rb), rf[2:end])
            pts = [_point(X, P, r) for (X, r) in zip(Xs, rs)]
        end
        isempty(pts) && continue
        append!(get!(traced, type, Vector{Float64}[]), Xs)
        c = OnsetCurve(type, name, pts, [e2, e1])
        push!(curves, c)
        # codimension-two points: crossings with the onsets of other kinds of mode, and the
        # ends where the mode changes kind
        for i in 1:(length(Xs) - 1)
            ra, rb = rs[i], rs[i + 1]
            (isnothing(ra.peaks) || isnothing(rb.peaks)) && continue
            own = type == :fold ? :real : type
            oa, ob = _others(ra.peaks, own), _others(rb.peaks, own)
            for other in union(keys(oa), keys(ob))
                other == type && continue
                type == :fold && other == :real && continue
                (get(oa, other, -Inf) > 0) == (get(ob, other, -Inf) > 0) && continue
                X, k, ω = _crossing(P, type, other, Xs[i], ra, Xs[i + 1], rb)
                a, b = sort(
                    [TWO_PAR_LETTERS[type], TWO_PAR_LETTERS[other]];
                    by=l -> findfirst(==(l), LETTER_ORDER),
                )
                pair = Set([type, other])
                label = pair == Set([:fold, :hopf]) ? "ZH" : "$a/$b"
                _add_point!(
                    points,
                    Codim2Point(
                        label,
                        get(CROSSING_NAMES, pair, "$a meets $b"),
                        _unscale(P, X),
                        k,
                        ω,
                        [name],
                    ),
                )
            end
        end
        # cusps: where a fold curve turns back in the plane (two folds meet)
        if type == :fold
            for i in 2:(length(Xs) - 1)
                d1, d2 = Xs[i] .- Xs[i - 1], Xs[i + 1] .- Xs[i]
                norm(d1) > 0 && norm(d2) > 0 && dot(d1, d2) < -0.5 * norm(d1) * norm(d2) ||
                    continue
                _add_point!(
                    points,
                    Codim2Point("CP", "cusp (two folds meet)", pts[i].p, 0.0, 0.0, [name]),
                )
            end
        end
        for (ending, pt) in ((e2, first(pts)), (e1, last(pts)))
            haskey(END_POINTS, ending) || continue
            lb, long = END_POINTS[ending]
            _add_point!(points, Codim2Point(lb, long, pt.p, pt.k, pt.ω, [name]))
        end
    end
    # the far edge of bistability: folds of the static patterns from each Turing curve
    pattern_side = Dict{String,Vector{Float64}}()
    warnings, unresolved = String[], String[]
    # (static patterns are followed for neural fields; a PDE model's patterns by forca
    # continue)
    if patterns && !isempty(L.model.inputs)
        nfold = 0
        for c in filter(c -> c.type == :turing, curves)
            found, kfun, problem = try
                _pattern_fold_curves(P, c, set[2]; step, max_points)
            catch err
                err isa ErrorException || rethrow()
                (Any[], nothing, NOT_STARTED * err.msg)
            end
            if !isempty(problem)
                push!(unresolved, c.name)
                push!(warnings, "$(c.name): $problem")
            end
            for (Xs, Us, ends, side) in found
                nfold += 1
                name = "PF$nfold"
                pts = [
                    CurvePoint(_unscale(P, X), kfun(_unscale(P, X)[2]), 0.0, U[1, :]) for
                    (X, U) in zip(Xs, Us)
                ]
                push!(curves, OnsetCurve(:pattern_fold, name, pts, ends))
                pattern_side[name] = side
                for (ending, pt) in zip(ends, (first(pts), last(pts)))
                    ending in ("lost", "max_points") || continue
                    push!(
                        warnings,
                        @sprintf(
                            "%s: the saddle-node of the pattern was followed only to %s = %.6g, %s = %.6g, so the edge of Bistability may be wrong beyond it. ",
                            name,
                            P.names[1],
                            pt.p[1],
                            P.names[2],
                            pt.p[2]
                        ) * (
                            if ending == "lost"
                                "Try a smaller --curve-step."
                            else
                                "Raise --max-points."
                            end
                        ),
                    )
                end
                for (ending, pt) in zip(ends, (first(pts), last(pts)))
                    ending == "meets Turing" && _add_point!(
                        points,
                        Codim2Point(
                            "DT",
                            "degenerate Turing: the onset turns from sub- to supercritical",
                            pt.p,
                            pt.k,
                            0.0,
                            [name, c.name],
                        ),
                    )
                end
            end
        end
    end
    println("Naming the regions between the curves")
    flush(stdout)
    regions = _regions(P, X0, u, curves, pattern_side, unresolved)
    return TwoParMap(
        P.names,
        (Tuple(range1), Tuple(range2)),
        set,
        dimension,
        curves,
        points,
        regions,
        warnings,
        P.L.model,
        p,
    )
end

# Add a codimension-two point, or the curve to one already there (the same crossing seen
# from the other curve)
function _add_point!(points, q::Codim2Point)
    for (i, o) in enumerate(points)
        if o.label == q.label && all(abs.(o.p .- q.p) .<= 1e-3 .* (1 .+ abs.(o.p)))
            points[i] = Codim2Point(
                o.label, o.name, o.p, o.k, o.ω, unique(vcat(o.curves, q.curves))
            )
            return points
        end
    end
    return push!(points, q)
end

const END_WORDS = Dict(
    "edge" => "the edge of the box",
    "closed" => "a closed loop",
    "fold" => "a fold of the uniform state",
    "BT" => "a Bogdanov–Takens point",
    "Lifshitz" => "a Lifshitz point (k → 0)",
    "becomes Turing" => "waves turning static (ω → 0)",
    "becomes Hopf" => "waves turning uniform (k → 0)",
    "meets Turing" => "the Turing curve (degenerate Turing point)",
    "lost" => "a point where it could not be followed",
    "max_points" => "the most points allowed",
)

function describe_two_par(io, map::TwoParMap)
    a, b = map.names
    where_ = if map.dimension == 1
        " on a line (1D)"
    elseif map.dimension == 2
        " on a sheet (2D)"
    else
        ""
    end
    @printf(
        io,
        "Onset curves of the uniform state in %s ∈ [%.6g, %.6g] and %s ∈ [%.6g, %.6g]%s; the set is at (%.6g, %.6g).\n",
        a,
        map.ranges[1]...,
        b,
        map.ranges[2]...,
        where_,
        map.set...
    )
    isempty(map.curves) && println(io, "  No onset in this box.")
    for c in map.curves
        x = extrema(q.p[1] for q in c.points)
        y = extrema(q.p[2] for q in c.points)
        @printf(
            io,
            "  %-4s %-28s %4d points, %s %.5g to %.5g, %s %.5g to %.5g; ends: %s\n",
            c.name,
            get(TYPE_NAMES, c.type, "fold of static patterns"),
            length(c.points),
            a,
            x...,
            b,
            y...,
            join(unique(END_WORDS[e] for e in c.ends), " and ")
        )
    end
    rg = map.regions
    if !isnothing(rg)
        println(io, "Regions (share of the box):")
        for (k, name) in enumerate(rg.names)
            @printf(
                io,
                "  %-45s %5.1f %%\n",
                name,
                100 * count(==(k), rg.index) / length(rg.index)
            )
        end
        "Bistability" in rg.names &&
            map.dimension == 2 &&
            println(
                io,
                "  (on a sheet, straight stripes can break up into spots or holes a little before their fold, so bistability can end a little sooner)",
            )
    end
    isempty(map.points) || println(io, "Codimension-two points:")
    for q in sort(map.points; by=q -> q.p)
        @printf(
            io, "  %-5s %s = %.8g, %s = %.8g  %s", q.label, a, q.p[1], b, q.p[2], q.name
        )
        q.k > 0 && @printf(io, ", k = %.4g", q.k)
        q.ω > 0 && @printf(io, ", ω = %.4g", q.ω)
        println(io, "  (on ", join(q.curves, ", "), ")")
    end
    return _print_warnings(io, map.warnings)
end

function save_two_par(maps, dir)
    a, b = maps[1].names
    open(joinpath(dir, "curves.csv"), "w") do io
        println(io, "dimension,curve,type,$a,$b,k,omega")
        for map in maps, c in map.curves, q in c.points
            @printf(
                io,
                "%d,%s,%s,%.12g,%.12g,%.8g,%.8g\n",
                map.dimension,
                c.name,
                c.type,
                q.p...,
                q.k,
                q.ω
            )
        end
    end
    open(joinpath(dir, "points.csv"), "w") do io
        println(io, "dimension,label,name,$a,$b,k,omega,curves")
        for map in maps, q in map.points
            @printf(
                io,
                "%d,%s,\"%s\",%.12g,%.12g,%.8g,%.8g,%s\n",
                map.dimension,
                q.label,
                q.name,
                q.p...,
                q.k,
                q.ω,
                join(q.curves, " ")
            )
        end
    end
    any(map -> !isnothing(map.regions), maps) &&
        open(joinpath(dir, "regions.csv"), "w") do io
            println(io, "dimension,$a,$b,region")
            for map in maps
                rg = map.regions
                isnothing(rg) && continue
                for (i, y) in enumerate(rg.ys), (j, x) in enumerate(rg.xs)
                    @printf(
                        io,
                        "%d,%.8g,%.8g,%s\n",
                        map.dimension,
                        x,
                        y,
                        rg.names[rg.index[i, j]]
                    )
                end
            end
        end
    any(map -> !isnothing(map.regions), maps) &&
        open(joinpath(dir, "region_labels.csv"), "w") do io
            println(io, "dimension,$a,$b,region,style")
            for map in maps
                isnothing(map.regions) && continue
                for (x, y, name, style) in map.regions.labels
                    @printf(io, "%d,%.8g,%.8g,%s,%s\n", map.dimension, x, y, name, style)
                end
            end
        end
    open(joinpath(dir, "set.csv"), "w") do io
        println(io, "$a,$b")
        @printf(io, "%.12g,%.12g\n", maps[1].set...)
    end
end

# Range of the two parameters: continuation.range / range2, else as `forca onset`
function _two_par_range(cfg, key, name, v0)
    e = _section(cfg, "continuation")
    r = get(e, key, nothing)
    if isnothing(r) && key == "range" && get(e, "param1", "") == name
        r = get(e, "range1", nothing)
    end
    if isnothing(r) && key == "range2" && get(e, "param2", "") != name
        r = nothing
    end
    isnothing(r) && return _onset_range(cfg, name, v0; section="")
    length(r) == 2 || error("continuation.$key must be two numbers: lo,hi")
    lo, hi = Float64.(minmax(r...))
    lo <= v0 <= hi ||
        error("The set has $name = $v0, outside continuation.$key = [$lo, $hi]")
    return (lo, hi)
end

"""
    run_two_par(cfg)

`forca continue two-par`: the onset curves of the set's uniform state in two
parameters (`continuation.vary = "a,b"`, default `param1` and `param2`), over
`range` and `range2`, with their codimension-two points. `both = true` follows
them on a line and on a sheet. Saves results.json ([`save_results`](@ref)), curves.csv,
points.csv, summary.txt and diagram.png / .pdf in results/<name>/continue-two-par/.
"""
function run_two_par(cfg)
    e = _section(cfg, "continuation")
    haskey(e, "line") && error("--line goes with forca continue all, pattern or cycle")
    vary = _names(get(e, "vary", ""))
    if length(vary) == 1
        vary = [vary[1], String(get(e, "param2", ""))]
    end
    if isempty(vary)
        vary = [String(get(e, "param1", "")), String(get(e, "param2", ""))]
    end
    length(vary) == 2 && all(!isempty, vary) && vary[1] != vary[2] || error(
        "Which two parameters? Give --vary a,b (or param1 and param2 in [continuation])"
    )
    both = Bool(get(e, "both", false))
    step = Float64(get(e, "curve_step", 0.02))
    max_points = Int(get(e, "max_points", 500))
    patterns = Bool(get(e, "patterns", true))
    maps = map(both ? [1, 2] : [0]) do d
        if d > 0
            isempty(cfg["_model"].inputs) &&
                error("continuation.both needs a neural field model")
            if !haskey(cfg, "field")
                cfg["field"] = Dict{String,Any}()
            end
            cfg["field"]["dimension"] = d
            set_field_dimension!(cfg["_model"], d)
            println(d == 1 ? "\nOn a line (1D):" : "\nOn a sheet (2D):")
        end
        m, p, L, u = load_set(cfg, "continuation")
        for nm in vary
            is_parameter(m, nm) ||
                error("continuation.vary: '$nm' is not a parameter of model \"$(m.name)\"")
        end
        ranges = [
            _two_par_range(cfg, key, nm, Float64(getproperty(p, Symbol(nm)))) for
            (key, nm) in zip(("range", "range2"), vary)
        ]
        # a PDE domain, or a field of given length, has only the wavenumbers that fit in it
        continuous_k =
            isnothing(m.space) &&
            Float64(get(_section(cfg, "field"), "domain_length", 0.0)) <= 0
        dim = d > 0 ? d : (isempty(m.inputs) ? 0 : field_dimension(m))
        println("Finding where to start: onsets along lines of the box")
        flush(stdout)
        mp = two_parameter_curves(
            L,
            p,
            u,
            vary,
            ranges...;
            step,
            max_points,
            continuous_k,
            dimension=dim,
            patterns,
        )
        println()
        describe_two_par(stdout, mp)
        return mp
    end
    dir = results_dir(cfg, "continue-two-par")
    open(
        io -> foreach(mp -> (describe_two_par(io, mp); println(io)), maps),
        joinpath(dir, "summary.txt"),
        "w",
    )
    save_two_par(maps, dir)
    foreach(
        ext -> save_plot(:two_par, (; maps), joinpath(dir, "diagram.$ext")), ("png", "pdf")
    )
    _save_results_file(maps, dir)
    return maps
end
