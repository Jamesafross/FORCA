# onset_curves.jl
# Turing, Hopf, Turing–Hopf and real onsets followed as curves in the plane of two
# parameters: tangent, corrector, the walk along the curve and the points where curves cross.

# Solve growth = 0 on the line X0 + s n, from s = 0, by the secant method; `slope` is a
# guess of d growth / ds
function _correct(P::_Plane, type, X0, n, u::AbstractVector, slope, smax; near=nothing)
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
function _tangent(P::_Plane, type, X, u::AbstractVector; h=1e-6, near=nothing)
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
# tangent). `near`: the Probe of the mode at X0. Returns the points (scaled), their results,
# and how it ended.
function _follow_onset(
    P::_Plane,
    type,
    X0,
    u0::AbstractVector,
    dir;
    step=0.02,
    max_points=500,
    start=X0,
    near=nothing,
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
function _edge_point(P::_Plane, type, X, Y, u::AbstractVector, near)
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
