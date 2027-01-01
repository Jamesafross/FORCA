# delays.jl
# Delay differential equations (DDEs): stability, simulation and continuation.
#
# A model is a DDE as soon as an equation contains a delayed value such as
# x(t - tau) (model_file.jl). Its steady states are those of the same
# equations with every delayed value replaced by the current one, so steady
# states are found exactly as for an ODE. What changes:
#
# - stability: the eigenvalues are the roots of the characteristic equation
#   det(λI - J₀ - Σⱼ Jⱼ e^{-λτⱼ}) = 0 (delay_spectrum.jl), with J₀ = ∂f/∂u(t)
#   and Jⱼ = ∂f/∂u(t - τⱼ) from exact symbolic derivatives;
# - simulation: DelayDiffEq.jl (method of steps), constant history = the
#   initial state;
# - continuation: BifurcationKit.jl for the equilibria (the ODE's, with the
#   eigenvalue solver of delay_spectrum.jl, DelayEig below) and for the
#   curves of folds and Hopf points in two parameters (the equations of each
#   point are written out here);
# - periodic orbits: by simulation (dde_orbit_sweep), so only stable ones.

"""
    delay_system(u, m, p)

Linearisation of the DDE model `m` about the steady state `u`: `(J₀, Js,
τs)` with J₀ = ∂f/∂u(t) and Js[j] = ∂f/∂u(t - τⱼ), all at constant history u.
"""
function delay_system(u::AbstractVector, m::Model, p::Parameters)
    n = n_variables(m)
    τs = delay_values(m, p)
    J0 = Matrix{Float64}(m.delays.jac_now(u, p))
    JL = Matrix{Float64}(m.delays.jac_lag(u, p))
    return J0, [JL[:, ((j - 1) * n + 1):(j * n)] for j in eachindex(τs)], τs
end

"""
    stability_eigen(u, m, p; delay_settings = DelaySpectrumSettings())

Eigenvalues (sorted by decreasing real part) and eigenvectors that decide the
stability of the steady state `u` of the point model: those of the Jacobian
for an ODE, the rightmost roots of the characteristic equation for a DDE.
"""
function stability_eigen(
    u::AbstractVector, m::Model, p::Parameters; delay_settings=DelaySpectrumSettings()
)
    if has_delays(m)
        return delay_eigen(delay_system(u, m, p)...; settings=delay_settings)
    end
    F = eigen(jacobian(u, m, p))
    o = sortperm(F.values; by=real, rev=true)
    return ComplexF64.(F.values[o]), ComplexF64.(F.vectors[:, o])
end

# --------------------------------------------------------------------------
# Simulation

"""
    simulate_dde(m, p, u0, tspan; history = nothing, save_every = 0.05, abstol = 1e-9, reltol = 1e-7)

Integrate the DDE model `m` from `u0` (DelayDiffEq.jl, method of steps with
Tsit5). The history before t = 0 is `history(t)` if given, otherwise the
constant `u0`.
"""
function simulate_dde(
    m::Model,
    p::Parameters,
    u0::AbstractVector,
    tspan;
    history=nothing,
    save_every=0.05,
    abstol=1e-9,
    reltol=1e-7,
    progress=false,
)
    n = n_variables(m)
    τs = delay_values(m, p)
    any(<(0), τs) && error("Negative delay: τ = $τs")
    hist = isnothing(history) ? (t -> u0) : history
    h(q, t; idxs=nothing) = isnothing(idxs) ? hist(t) : hist(t)[idxs]
    dl = m.delays
    function f!(du, u, hf, q, t)
        lagged = Vector{eltype(u)}(undef, n * length(τs))
        for (j, τ) in enumerate(τs)
            lagged[((j - 1) * n + 1):(j * n)] .= τ == 0 ? u : hf(q, t - τ)
        end
        dl.rhs_iip(du, u, lagged, q)
        return du
    end
    lags = filter(>(0), τs)
    prob = DDE.DDEProblem(f!, u0, h, tspan, p; constant_lags=lags)
    return with_progress("t =", tspan[2]; shown=progress) do bar
        return DDE.solve(
            prob,
            DDE.MethodOfSteps(ODE.Tsit5());
            saveat=save_every,
            abstol,
            reltol,
            callback=progress_callback(bar),
        )
    end
end

# --------------------------------------------------------------------------
# Continuation of equilibria with BifurcationKit
#
# The steady states of a DDE solve f(u, u, …) = 0, an ordinary nonlinear
# system with Jacobian J₀ + Σ Jⱼ, so BifurcationKit continues them as usual.
# Only their stability differs: DelayEig gives BifurcationKit the roots of
# the characteristic equation instead of the eigenvalues of the Jacobian, so
# folds and Hopf points of the DDE are detected and located exactly.

"""
    DelayEig(system, settings = DelaySpectrumSettings())

BifurcationKit eigenvalue solver for steady states of a DDE: at each point
of a branch it calls `system(u, p) -> (J₀, Js, τs)` and returns the
rightmost roots of the characteristic equation ([`delay_eigen`](@ref)).
"""
struct DelayEig{F} <: BK.AbstractEigenSolver
    system::F
    settings::DelaySpectrumSettings
end
DelayEig(system) = DelayEig(system, DelaySpectrumSettings())

function (e::DelayEig)(J, nev; iter=nothing, state=nothing, kwargs...)
    if isnothing(iter) || isnothing(state)
        @warn "BifurcationKit asked for eigenvalues without saying at which state: these are those without the delays" maxlog =
            1
        # no point to evaluate the delays at (e.g. normal forms): plain eigenvalues
        F = eigen(Matrix(J))
        o = sortperm(F.values; by=real, rev=true)
        return ComplexF64.(F.values[o]), ComplexF64.(F.vectors[:, o]), true, 1
    end
    x, p = BK.getx(state), BK.getparams(iter, state)
    A0, As, τs = e.system(x, p)
    λ, V = delay_eigen(Matrix(A0), Matrix.(As), τs; settings=e.settings, nev)
    return λ, V, true, 1
end

"""
Delays of `m` at parameters `q`, keeping their number type (for automatic differentiation).
"""
_taus(m::Model, q) = collect(m.delays.taus_oop(collect(promote(values(q)...))))

# --------------------------------------------------------------------------
# Two-parameter curves of folds and Hopf points of a DDE
#
# Standard defining systems, continued with BifurcationKit's PALC in the
# second parameter, with Jacobians from ForwardDiff through the compiled
# symbolic functions:
#
#   fold:  f(u) = 0,  (J₀ + Σ Jⱼ) v = 0,  c·v = 1                unknowns (u, v, p₁)
#   Hopf:  f(u) = 0,  Δ(iω) v = 0,  cᴴv = 1 (real and imag.)      unknowns (u, Re v, Im v, ω, p₁)
#
# with Δ(λ) = λI - J₀ - Σ Jⱼ e^{-λτⱼ}. Codimension-two points are found
# afterwards from the spectrum along the curve: another pair of roots
# crossing the axis (Hopf–Hopf), a real root crossing zero (zero-Hopf) or
# ω → 0 (Bogdanov–Takens).

function _fold_residual(X, q, m::Model, name1, c)
    n = n_variables(m)
    u, v, p1 = X[1:n], X[(n + 1):2n], X[end]
    qq = set_param(q, name1, p1)
    return vcat(m.rhs_oop(u, qq), m.jac_oop(u, qq) * v, dot(c, v) - 1)
end

function _hopf_residual(X, q, m::Model, name1, cr, ci)
    n = n_variables(m)
    u, vr, vi, ω, p1 = X[1:n], X[(n + 1):2n], X[(2n + 1):3n], X[3n + 1], X[end]
    qq = set_param(q, name1, p1)
    J0 = m.delays.jac_now(u, qq)
    JL = m.delays.jac_lag(u, qq)
    τs = _taus(m, qq)
    # Δ(iω) v = iω v - J₀ v - Σ e^{-iωτ} Jⱼ v, split into real and imaginary parts
    Rr = -ω .* vi .- J0 * vr
    Ri = ω .* vr .- J0 * vi
    for j in eachindex(τs)
        Jj = JL[:, ((j - 1) * n + 1):(j * n)]
        cs, sn = cos(ω * τs[j]), sin(ω * τs[j])       # e^{-iωτ} = cs - i sn
        Rr = Rr .- Jj * (cs .* vr .+ sn .* vi)
        Ri = Ri .- Jj * (cs .* vi .- sn .* vr)
    end
    return vcat(
        m.rhs_oop(u, qq), Rr, Ri, dot(cr, vr) + dot(ci, vi) - 1, dot(cr, vi) - dot(ci, vr)
    )
end

"""
Spectrum summary at a point of a DDE codim-2 curve: unstable roots (all and real), excluding
the critical ones.
"""
# `next`: the growth rate, of those that are not the curve's own (0 on a fold curve, ±iω on a
# Hopf curve), that is closest to zero
function _curve_spectrum(
    m::Model, u::AbstractVector, q; ω=0.0, settings=DelaySpectrumSettings()
)
    # past a negative delay the curve stops (see _delays_valid); mark the point
    any(<(0), delay_values(m, q)) &&
        return (unstable_roots=-1, unstable_real_roots=-1, next=NaN)
    λ, _ = stability_eigen(u, m, q; delay_settings=settings)
    tol = 1e-6 * (1 + maximum(abs, λ[1:min(end, 4)]))
    unst = filter(x -> real(x) > tol, λ)
    others = collect(λ)
    for own in (ω == 0 ? (0.0,) : (im * ω, -im * ω))
        isempty(others) || deleteat!(others, argmin(abs.(others .- own)))
    end
    return (
        unstable_roots=length(unst),
        unstable_real_roots=count(x -> abs(imag(x)) <= tol, unst),
        next=isempty(others) ? NaN : real(others[argmin(abs.(real.(others)))]),
    )
end

"""
    dde_fold_curve(m, br, i, name2, range2; settings)
    dde_hopf_curve(m, br, i, name2, range2; settings)

Continue the fold (or Hopf) point `i` of the DDE equilibrium branch `br` in
the parameter `name2` over `range2`, keeping the first parameter in
`range1` (if given) and every delay non-negative; a Hopf curve also stops
where ω reaches 0. Returns the BifurcationKit branch: `param` is the
second parameter, and the record holds the first one (and ω for Hopf).
"""
function dde_fold_curve(
    m::Model, br, i, name2, range2; settings=ContinuationSettings(), range1=nothing
)
    sp = br.specialpoint[i]
    name1 = BK.get_lens_symbol(BK.getlens(br))
    q0 = set(getparams(br), BK.getlens(br), sp.param)
    n = n_variables(m)
    λ, V = stability_eigen(sp.x, m, q0)
    k = argmin(abs.(λ))
    v0 = real.(V[:, k])
    v0 ./= norm(v0)
    X0 = vcat(sp.x, v0, sp.param)
    F(X, q) = _fold_residual(X, q, m, name1, v0)
    # record_from_solution gets the value of the continued parameter (name2)
    rec =
        (X, p2; k...) -> merge(
            NamedTuple{(name1,)}((X[end],)),
            _curve_spectrum(m, X[1:n], set_param(set_param(q0, name2, p2), name1, X[end])),
        )
    prob = BifurcationProblem(
        F,
        X0,
        q0,
        param_lens(m, name2);
        J=(X, q) -> ForwardDiff.jacobian(x -> F(x, q), X),
        record_from_solution=rec,
    )
    c = _codim2_continuation(
        prob, range2, settings; valid=_curve_valid(m, q0, name1, name2, range1)
    )
    return _trim_curve(c, name1; hopf=false)
end

# The point at which a curve was stopped (negative delay, out of range, ω = 0)
# is stored before the stop: drop it. Returns the curve as a NamedTuple of
# columns (param, the first parameter, ω, spectrum counts), its special
# points, and whether a Hopf curve ended at ω → 0 (`ends_at_bt`).
function _trim_curve(c, name1; hopf)
    ok = c.unstable_roots .>= 0
    if hopf
        ok .&= c.ω .> 1e-6
    end
    ends_at_bt =
        hopf &&
        any(i -> !ok[i] && c.unstable_roots[i] >= 0 && c.ω[i] <= 1e-6, eachindex(ok))
    # the curve stops at its first invalid point on each side, so these are only the ends
    cols = (
        param=c.param[ok],
        unstable_roots=c.unstable_roots[ok],
        unstable_real_roots=c.unstable_real_roots[ok],
        next=c.next[ok],
    )
    cols = merge(NamedTuple{(name1,)}((getproperty(c, name1)[ok],)), cols)
    if hopf
        cols = merge(cols, (ω=c.ω[ok],))
    end
    return merge(cols, (specialpoint=c.specialpoint, ends_at_bt=ends_at_bt))
end

# a codim-2 curve stops where a delay would become negative, where the first
# parameter leaves range1, and (Hopf curves) where ω reaches 0 (a Bogdanov–Takens point)
function _curve_valid(m, q0, name1, name2, range1; iω=nothing)
    return function (X, p2)
        all(>=(0), delay_values(m, set_param(set_param(q0, name2, p2), name1, X[end]))) ||
            return false
        isnothing(range1) || range1[1] <= X[end] <= range1[2] || return false
        isnothing(iω) || X[iω] > 1e-6 || return false
        return true
    end
end

function dde_hopf_curve(
    m::Model, br, i, name2, range2; settings=ContinuationSettings(), range1=nothing
)
    sp = br.specialpoint[i]
    name1 = BK.get_lens_symbol(BK.getlens(br))
    q0 = set(getparams(br), BK.getlens(br), sp.param)
    n = n_variables(m)
    λ, V = stability_eigen(sp.x, m, q0)
    cand = findall(x -> imag(x) > 0, λ)
    isempty(cand) && error("No complex root at the Hopf point")
    k = cand[argmin(abs.(real.(λ[cand])))]
    v = V[:, k] ./ norm(V[:, k])
    X0 = vcat(sp.x, real.(v), imag.(v), imag(λ[k]), sp.param)
    cr, ci = real.(v), imag.(v)
    F(X, q) = _hopf_residual(X, q, m, name1, cr, ci)
    rec =
        (X, p2; k...) -> merge(
            NamedTuple{(name1, :ω)}((X[end], X[3n + 1])),
            _curve_spectrum(
                m,
                X[1:n],
                set_param(set_param(q0, name2, p2), name1, X[end]);
                ω=X[3n + 1],
            ),
        )
    prob = BifurcationProblem(
        F,
        X0,
        q0,
        param_lens(m, name2);
        J=(X, q) -> ForwardDiff.jacobian(x -> F(x, q), X),
        record_from_solution=rec,
    )
    c = _codim2_continuation(
        prob, range2, settings; valid=_curve_valid(m, q0, name1, name2, range1; iω=3n + 1)
    )
    return _trim_curve(c, name1; hopf=true)
end

function _codim2_continuation(prob, range2, s; valid=(X, p2) -> true)
    opts = ContinuationPar(;
        p_min=range2[1],
        p_max=range2[2],
        ds=clamp(s.ds, s.dsmin, s.dsmax),
        dsmin=s.dsmin,
        dsmax=s.dsmax,
        max_steps=s.max_steps_codim2,
        detect_bifurcation=0,
        detect_fold=false,
    )
    stop_if_invalid(z, tau, step, contres; k...) = valid(z.u, z.p)
    return continuation(
        prob,
        PALC(),
        opts;
        bothside=Val(true),
        normC=norminf,
        verbosity=s.verbosity,
        finalise_solution=stop_if_invalid,
    )
end

"""
    dde_codim2_points(curve, kind, name1)

Codimension-two points along a DDE fold or Hopf curve, from changes of the
spectrum between consecutive points: `:hh` (another complex pair crosses),
`:zh` (a real root crosses zero on a Hopf curve, or a pair crosses on a fold curve) and
`:bt` (ω → 0 on a Hopf curve, a second real root at zero on a fold curve). The place is
where the growth rate that changes sign is zero, by linear interpolation between the two
points, or their middle if it does not pass through zero there.
"""
function dde_codim2_points(c, kind, name1)
    out = NamedTuple[]
    p1 = getproperty(c, name1)
    nu, nr = c.unstable_roots, c.unstable_real_roots
    for i in 2:length(c.param)
        (nu[i] < 0 || nu[i - 1] < 0) && continue
        if nu[i] != nu[i - 1]
            t = if nr[i] != nr[i - 1]
                (kind == :hopf ? :zh : :bt)
            else
                (kind == :hopf ? :hh : :zh)
            end
            a, b = c.next[i - 1], c.next[i]
            s = a * b < 0 ? a / (a - b) : 0.5
            push!(
                out,
                (
                    type=t,
                    on=kind,
                    p1=p1[i - 1] + s * (p1[i] - p1[i - 1]),
                    p2=c.param[i - 1] + s * (c.param[i] - c.param[i - 1]),
                ),
            )
        end
    end
    # a Hopf curve that ends with ω → 0 has reached a Bogdanov–Takens point:
    # ω² vanishes linearly there, so extrapolate from the end with the smaller ω
    if kind == :hopf && get(c, :ends_at_bt, false) && length(c.param) >= 4
        ω, n = c.ω, length(c.ω)
        a, b = ω[1] < ω[n] ? (2, 1) : (n - 1, n)
        s = ω[b]^2 / (ω[a]^2 - ω[b]^2)
        if isfinite(s) && 0 <= s < 2
            push!(
                out,
                (
                    type=:bt,
                    on=kind,
                    p1=p1[b] + s * (p1[b] - p1[a]),
                    p2=c.param[b] + s * (c.param[b] - c.param[a]),
                ),
            )
        end
    end
    return out
end

# --------------------------------------------------------------------------
# Periodic orbits of a DDE, by simulation

"""
    dde_orbit_sweep(m, p, br, sp, name, prange; n = 25, t_end = 400.0, window = 100.0)

Stable periodic orbits born at the Hopf point `sp` of branch `br`, by
simulation: for `n` values of parameter `name` on the unstable side of the
Hopf point (within `prange`), start next to the steady state, integrate to
`t_end` and record the maximum and minimum of the first record variable
over the final `window` (for every record variable) and the period. Near the Hopf point the
cycle takes long to grow, so a run lasts 8 times the time in which small oscillations grow by a
factor e, if that is longer than `t_end`; values that need more than 8 `t_end` are left out.
Messages say where the oscillation still changes its size in the window (not settled, or not
periodic), and if the smallest cycle is already large: it may then not come from this Hopf
point.
Returns a [`CycleBranch`](@ref); values where the run settles to a steady state are left
out.
"""
function dde_orbit_sweep(
    m::Model, p::Parameters, br, sp, name, prange; n=25, t_end=400.0, window=100.0
)
    r = m.record[1]
    ir = variable_index(m, r)
    # the unstable side: compare the spectrum just to each side of the Hopf point
    δ = 1e-3 * (prange[2] - prange[1])
    us = sp.x
    # (more growing roots, since others may grow on both sides)
    n_growing(s) = begin
        q = set_param(p, name, sp.param + s * δ)
        state, ok = newton(m, q, us)
        ok ? count(z -> real(z) > 0, stability_eigen(state, m, q)[1]) : -1
    end
    side = n_growing(-1) > n_growing(+1) ? -1 : +1
    stop = side > 0 ? prange[2] : prange[1]
    vals = range(sp.param + side * δ, stop; length=n)
    rec = m.record
    irec = [variable_index(m, x) for x in rec]
    P, T = Float64[], Float64[]
    mx, mn = [Float64[] for _ in rec], [Float64[] for _ in rec]
    u = copy(us)
    slow, unsettled = Float64[], Float64[]
    for v in vals
        q = set_param(p, name, v)
        u2, ok = newton(m, q, u)
        if ok
            u = u2
        end
        λ, w = leading_point_mode(u, m, q)
        growing = real(λ)
        longest = 8t_end
        if 0 < growing < 8 / longest
            push!(slow, v)
            continue
        end
        run_time = growing > 0 ? max(t_end, 8 / growing) : t_end
        sol = _try("simulation at $name = $v") do
            return simulate(
                m,
                q,
                u .+ 1e-2 .* (1 + norm(u)) .* real.(w),
                (0.0, run_time);
                save_every=0.05,
            )
        end
        isnothing(sol) && continue
        t = sol.t
        x = sol[ir, :]
        w_ = findall(>=(t[end] - window), t)
        amp = maximum(x[w_]) - minimum(x[w_])
        amp < 1e-6 * (1 + abs(x[end])) && continue
        a, b = (
            maximum(x[h]) - minimum(x[h]) for h in (w_[1:(end ÷ 2)], w_[(end ÷ 2 + 1):end])
        )
        if abs(a - b) > 0.02 * max(a, b)
            push!(unsettled, v)
        end
        push!(P, v)
        push!(T, estimate_period(t[w_], x[w_]))
        for (k, i) in enumerate(irec)
            push!(mx[k], maximum(sol[i, w_]))
            push!(mn[k], minimum(sol[i, w_]))
        end
    end
    span(x) = "$(length(x)) of $n values of $name, from $(minimum(x)) to $(maximum(x))"
    isempty(slow) ||
        @info "Left out $(span(slow)): too close to the Hopf point for a simulation of $(8t_end) time units"
    isempty(unsettled) ||
        @info "At $(span(unsettled)), the oscillation has more than one size: it is not periodic, or needs a longer simulation"
    if !isempty(P)
        sizes = mx[1] .- mn[1]
        near = argmin(abs.(P .- sp.param))
        # cycles from the Hopf point grow like the square root of the distance to it
        expected = maximum(sizes) * sqrt(abs(P[near] - sp.param) / abs(stop - sp.param))
        sizes[near] > 5expected &&
            @info "The cycles nearest the Hopf point at $name = $(sp.param) are already large: the cycles that start there may be unstable, and these from elsewhere"
    end
    o = sortperm(P)
    columns(v) = reduce(hcat, [x[o] for x in v])
    # simulated, so stable
    return CycleBranch(P[o], T[o], columns(mn), columns(mx), zeros(length(o)), CycleEvent[])
end
