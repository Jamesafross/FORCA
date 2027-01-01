# steady_states.jl
# Automatic steady-state finding, without a starting guess: damped Newton
# with the exact Jacobian from many starting points spread over the
# variables' ranges (Latin hypercube, log scale where the model file says
# so), keeping every distinct converged solution.

"""
    SteadyStateSettings(; n_starts = 200, max_iter = 60, tol = 1e-10, seed = 1)

Settings of [`find_steady_states`](@ref): number of starting points, Newton
iterations per start, residual tolerance (relative to the size of the state)
and random seed (results are reproducible for a given seed).
"""
Base.@kwdef struct SteadyStateSettings
    n_starts::Int = 200
    max_iter::Int = 60
    tol::Float64 = 1e-10
    seed::Int = 1
end

function steady_state_settings(cfg::AbstractDict)
    s = _section(cfg, "steady_states")
    return SteadyStateSettings(;
        n_starts=Int(get(s, "n_starts", 200)),
        max_iter=Int(get(s, "max_iter", 60)),
        tol=Float64(get(s, "tol", 1e-10)),
        seed=Int(get(s, "seed", 1)),
    )
end

"""
    latin_hypercube(n, d; rng)

`n` points in [0, 1]^d, one in each of n equal slices of every axis
(spreads samples much more evenly than plain random sampling).
"""
function latin_hypercube(n, d; rng=Random.default_rng())
    X = zeros(n, d)
    for j in 1:d
        X[:, j] .= (randperm(rng, n) .- 1 .+ rand(rng, n)) ./ n
    end
    return X
end

function _starting_points(m::Model, n, seed)
    rng = Random.MersenneTwister(seed)
    U = latin_hypercube(n, n_variables(m); rng)
    X = similar(U)
    for (j, v) in enumerate(m.variables)
        lo, hi = v.range
        X[:, j] .= if v.log_scale
            exp.(log(lo) .+ U[:, j] .* (log(hi) - log(lo)))
        else
            lo .+ U[:, j] .* (hi - lo)
        end
    end
    return X
end

"""
    newton(m, p, u0; max_iter = 60, tol = 1e-10)

Damped Newton iteration for f(u) = 0 from `u0`, with the exact Jacobian and
a backtracking line search on |f|. Returns `(u, converged)`.
"""
function newton(m::Model, p::Parameters, u0::AbstractVector; max_iter=60, tol=1e-10)
    u = float.(copy(u0))
    f = rhs(u, m, p)
    nf = norm(f)
    for _ in 1:max_iter
        nf <= tol * (1 + norm(u, Inf)) && return u, true
        J = jacobian(u, m, p)
        δ = try
            J \ f
        catch
            return u, false
        end
        all(isfinite, δ) || return u, false
        t = 1.0
        improved = false
        for _ in 1:20
            un = u .- t .* δ
            fn = rhs(un, m, p)
            nfn = norm(fn)
            if isfinite(nfn) && nfn < (1 - 1e-4 * t) * nf
                u, f, nf, improved = un, fn, nfn, true
                break
            end
            t /= 2
        end
        improved || return u, nf <= tol * (1 + norm(u, Inf))
    end
    return u, nf <= tol * (1 + norm(u, Inf))
end

function _is_admissible(m::Model, u::AbstractVector)
    return all(isfinite, u) &&
           all(!v.positive || u[i] > 0 for (i, v) in enumerate(m.variables))
end

function _same_state(u::AbstractVector, w; rtol=1e-6)
    return maximum(abs, u .- w) <= rtol * (1 + maximum(abs, u))
end

"""
    find_steady_states(m, p; settings = SteadyStateSettings(), hints = [])

Every steady state of the point model `m` at parameters `p` that Newton's
method reaches from `settings.n_starts` starting points spread over the
variables' ranges (plus any states in `hints`, e.g. those found at a nearby
parameter value). States with a non-positive value of a `positive` variable
are discarded. Returns a vector of state vectors sorted by the first
recorded variable.
"""
function find_steady_states(
    m::Model, p::Parameters; settings=SteadyStateSettings(), hints=Vector{Float64}[]
)
    starts = _starting_points(m, settings.n_starts, settings.seed)
    states = Vector{Vector{Float64}}()
    function try_start(u0)
        u, ok = newton(m, p, u0; max_iter=settings.max_iter, tol=settings.tol)
        (ok && _is_admissible(m, u)) || return nothing
        return any(w -> _same_state(u, w), states) || push!(states, u)
    end
    for h in hints
        try_start(h)
    end
    for i in 1:size(starts, 1)
        try_start(view(starts, i, :))
    end
    r = variable_index(m, m.record[1])
    sort!(states; by=u -> u[r])
    return states
end

"""
    leading_eigenvalue(u, m, p)

Eigenvalue with the largest real part of the point model at the steady
state `u`: of the Jacobian for an ODE, of the characteristic equation for a
DDE (see [`stability_eigen`](@ref)).
"""
function leading_eigenvalue(u::AbstractVector, m::Model, p::Parameters)
    has_delays(m) && return stability_eigen(u, m, p)[1][1]
    λ = eigvals(jacobian(u, m, p))
    return λ[argmax(real.(λ))]
end

"""
    leading_mode(M; normalize = 1:size(M, 1))

Eigenvalue with the largest real part of the matrix `M` and its
eigenvector, scaled so that its largest entry among the indices `normalize`
is exactly 1. Returns `(λ, v)`.
"""
function leading_mode(M; normalize=1:size(M, 1))
    F = eigen(M)
    i = argmax(real.(F.values))
    v = F.vectors[:, i]
    j = normalize[argmax(abs.(v[normalize]))]
    return F.values[i], v ./ v[j]
end
