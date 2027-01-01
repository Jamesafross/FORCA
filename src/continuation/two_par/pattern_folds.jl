# pattern_folds.jl
# Folds of static patterns (where the pattern itself disappears) followed as curves in the
# plane of two parameters.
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
    p::Parameters
    X0::Vector{Float64}
    n::Vector{Float64}
    # value of the second parameter => wavenumber
    kfun::Function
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
function _line_newton(Lp::_PatternLine, U::AbstractMatrix, v, c, d; max_iter=12, tol=1e-11)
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
        if maximum(abs, δ) <= tol * (1 + maximum(abs, U))
            all(
                !var.positive || minimum(view(U, :, i)) > 0 for
                (i, var) in enumerate(m.variables)
            ) || return nothing
            return U, v, it, LU \ [zeros(N); 1.0]
        end
    end
    return nothing
end

# The fold of the pattern on a line: from U (near it), the branch is followed to where it
# turns back. c: the direction in which the pattern changes at the last fold (the constraint
# that picks the point of the branch to start from). Returns (U, s, direction of change) or
# nothing.
function _fold_on_line(Lp::_PatternLine, U0::AbstractMatrix, c, w; h0=0.02)
    N = length(U0)
    pack(U, s) = vcat(vec(U), s)
    unit(ż) = normalize(w .* ż)
    st = _line_newton(Lp, U0, 0.0, c, dot(c, pack(U0, 0.0)))
    isnothing(st) && return nothing
    q0 = (U=st[1], s=st[2], t=unit(st[4]))
    function arc(q, t, h)
        z = pack(q.U, q.s) .+ h .* t ./ w
        cn = t .* w
        r = if_kernel() do
            return _line_newton(Lp, reshape(z[1:N], size(U0)), z[N + 1], cn, dot(cn, z))
        end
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
                # between q and r
                from = (q, t)
                best = _find_fold(t[end], h, r.t[end]) do x
                    sx = arc(from..., x)
                    return isnothing(sx) ? nothing : (sx, 0, sx.t)
                end
                isnothing(best) && break
                return best.U, best.s, vcat(best.t[1:N] ./ w[1:N], 0.0)
            end
            abs(r.t[end]) > abs(t[end]) && q !== q0 && break      # going away from the fold
            q, t = r, r.t
        end
    end
    return nothing
end

# The wavenumber of the patterns along a Turing curve, as a function of the second parameter
function _wavenumber_along(c::OnsetCurve, k0::Real)
    along, ks = [q.p[2] for q in c.points], [q.k for q in c.points]
    d = diff(along)
    (all(>(0), d) || all(<(0), d)) || return _ -> k0
    o = sortperm(along)
    y, k = along[o], ks[o]
    return function (v::Real)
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
    P::_Plane,
    p::Parameters,
    kfun,
    g,
    X0,
    U0::AbstractMatrix,
    dir,
    w,
    r;
    step=0.02,
    max_points=500,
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
        # the new point, and the direction to it from the last one
        Xn = isnothing(fr) ? Xp : _line_X(Lp, fr[2])
        τn = normalize(Xn .- Xs[end])
        if isnothing(fr) || abs(fr[2]) >= ds || !(dot(τn, τ) > 0.5)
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
function _fold_direction(Lp::_PatternLine, U::AbstractMatrix, w)
    q, g = _line_pg(Lp, 0.0)
    J = _pattern_jacobian(Lp.P.L.model, q, g, U)
    v = svd(J).V[:, end]
    return all(isfinite, v) ? vcat(v, 0.0) : nothing
end
