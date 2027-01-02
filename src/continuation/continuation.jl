# continuation.jl
# Automatic bifurcation exploration of a point model with BifurcationKit.jl
# (the XPP/AUTO workflow, without having to supply starting points):
#
#   1. Seed: find every steady state at several values of the main parameter
#      and continue each one that is not already on a branch.
#   2. Codim 1: folds, Hopfs and branch points are detected on each branch.
#   3. Codim 2: every fold and Hopf is continued in a second parameter
#      (skipping curves already found); Bogdanov–Takens, cusp, Bautin (GH),
#      zero-Hopf and Hopf–Hopf points are detected.
#   4. Periodic orbits from every Hopf (orthogonal collocation); folds of
#      cycles, period doublings and Neimark–Sacker points are detected, and
#      the cycles of twice the period are followed from each doubling.
#   5. From BT / ZH / HH points, switch onto the curves that start there.
#
# Written against BifurcationKit v0.9.

"""
    ContinuationSettings(; kwargs...)

Numerical settings for [`explore`](@ref). All can be set in the
`continuation` section of the settings file:

- `n_seeds = 9`: values of the main parameter at which all steady states are
  searched for (more seeds = more chance to find isolated branches)
- `ds = 0.01`, `dsmax = 0.1`, `dsmin = 1e-4`: initial, largest and smallest continuation
  step. A branch stops where even a step of `dsmin` fails, and a warning says where
- `newton_rate = 0.25`: a step is refused, and tried again with half the length, when a
  Newton correction is more than this fraction of the one before: the sign of a jump to
  another branch. `inf` accepts every step that converges
- `newton_rate_po = 0.5`: the same along periodic-orbit branches. Next to a Hopf point
  Newton halves the error at best, so a smaller value stops them there
- `max_steps = 2000`: steps per equilibrium branch
- `max_steps_codim2 = 2000`: steps per fold / Hopf curve
- `periodic_orbits = true`: continue periodic orbits from every Hopf point
- `po_mesh = [40, 4]`: collocation mesh (number of intervals, polynomial degree)
- `po_mesh_max = 160`: a branch of cycles that needs a finer mesh, as next to a canard
  explosion, is solved again on twice the intervals, up to this many. `po_mesh_max = 0`
  keeps the mesh as it is, and a warning says so if it is too coarse
- `max_steps_po = 300`: steps per periodic-orbit branch
- `dsmax_po = 0.05`: maximum step along periodic-orbit branches (raise it when
  the main parameter spans a wide range, e.g. tens or hundreds of units)
- `period_doublings = 3`: how many period doublings in a row to follow: from each one the
  cycles of twice the period, and from theirs the next ones. 0: only mark them. Each takes
  twice the mesh of the one before
- `switch_at_codim2 = true`: follow the curves that start at BT / ZH / HH points
- `verbosity = 0`: BifurcationKit verbosity (0 silent … 3 very chatty)
- `delay_nodes = 24`: DDE models only: Chebyshev nodes of the eigenvalue
  solver ([`DelaySpectrumSettings`](@ref))

For a model with delays (a DDE) the stability along branches comes from
the characteristic equation, fold and Hopf curves use the DDE defining
systems ([`dde_hopf_curve`](@ref Forca.dde_fold_curve)), and periodic orbits are traced by
simulation ([`dde_orbit_sweep`](@ref)). A model with a `space` section is a
PDE and is continued on its grid by [`explore_space`](@ref).
"""
Base.@kwdef struct ContinuationSettings
    n_seeds::Int = 9
    ds::Float64 = 0.01
    dsmax::Float64 = 0.1
    dsmin::Float64 = 1e-4
    newton_rate::Float64 = 0.25
    newton_rate_po::Float64 = 0.5
    max_steps::Int = 2000
    max_steps_codim2::Int = 2000
    periodic_orbits::Bool = true
    po_mesh::Tuple{Int,Int} = (40, 4)
    po_mesh_max::Int = 160
    max_steps_po::Int = 300
    dsmax_po::Float64 = 0.05
    period_doublings::Int = 3
    switch_at_codim2::Bool = true
    verbosity::Int = 0
    delay_nodes::Int = 24
end

"Build [`ContinuationSettings`](@ref) from the `continuation` section."
function continuation_settings(cfg::AbstractDict)
    e = _section(cfg, "continuation")
    kw = Dict{Symbol,Any}()
    for k in (
        "n_seeds",
        "max_steps",
        "max_steps_codim2",
        "max_steps_po",
        "po_mesh_max",
        "period_doublings",
        "verbosity",
        "delay_nodes",
    )
        if haskey(e, k)
            kw[Symbol(k)] = Int(e[k])
        end
    end
    for k in ("ds", "dsmax", "dsmin", "newton_rate", "newton_rate_po", "dsmax_po")
        if haskey(e, k)
            kw[Symbol(k)] = Float64(e[k])
        end
    end
    for k in ("periodic_orbits", "switch_at_codim2")
        if haskey(e, k)
            kw[Symbol(k)] = Bool(e[k])
        end
    end
    if haskey(e, "po_mesh")
        kw[:po_mesh] = (Int(e["po_mesh"][1]), Int(e["po_mesh"][2]))
    end
    return ContinuationSettings(; kw...)
end

function opts_eq(prange, s, n)
    return ContinuationPar(;
        p_min=prange[1],
        p_max=prange[2],
        ds=clamp(s.ds, s.dsmin, s.dsmax),
        dsmin=s.dsmin,
        dsmax=s.dsmax,
        max_steps=s.max_steps,
        detect_bifurcation=3,
        # halvings of the step round a bifurcation: puts Hopf points within about 1e-8
        n_inversion=16,
        max_bisection_steps=40,
        nev=n,
        tol_stability=1e-8,
    )
end

function opts_codim2(prange2, s, n)
    return ContinuationPar(;
        p_min=prange2[1],
        p_max=prange2[2],
        ds=clamp(s.ds, s.dsmin, s.dsmax),
        dsmin=s.dsmin,
        dsmax=s.dsmax,
        max_steps=s.max_steps_codim2,
        detect_bifurcation=1,
        n_inversion=6,
        nev=n,
    )
end

function opts_po(prange, s, n)
    return ContinuationPar(
        opts_eq(prange, s, n);
        ds=max(1e-3, s.dsmin),
        dsmax=s.dsmax_po,
        max_steps=s.max_steps_po,
        detect_bifurcation=0,
        save_sol_every_step=1,
    )
end

"""
    with_model_solvers(opts, m, s)

`opts` with the eigenvalue solver that model `m` needs: [`DelayEig`](@ref)
for a DDE (and room for a few more eigenvalues), unchanged otherwise.
"""
function with_model_solvers(opts, m::Model, s)
    has_delays(m) || return opts
    eig = DelayEig(
        (u, q) -> delay_system(u, m, q),
        DelaySpectrumSettings(;
            n_nodes=s.delay_nodes, n_polish=max(12, n_variables(m) + 6)
        ),
    )
    return with_eigsolver(opts, eig; nev=max(opts.nev, min(n_variables(m) + 4, 12)))
end

"""
    with_eigsolver(opts, eig; nev = opts.nev)

Copy of the continuation options `opts` with eigenvalue solver `eig`.
"""
function with_eigsolver(opts::ContinuationPar, eig; nev=opts.nev)
    kw = Dict{Symbol,Any}(
        k => getfield(opts, k) for k in fieldnames(ContinuationPar) if k != :newton_options
    )
    kw[:nev] = nev
    no = opts.newton_options
    kw[:newton_options] = NewtonPar(;
        tol=no.tol,
        max_iterations=no.max_iterations,
        linsolver=no.linsolver,
        eigsolver=eig,
        verbose=no.verbose,
    )
    return ContinuationPar(; kw...)
end

"""
    recorder(m)

Function recording the model's `record` variables at each point of an equilibrium branch, as
one vector called `recorded`: with the names of the variables instead, which would be part of
the type of a branch, Julia would compile the continuation again for every model.
"""
function recorder(m::Model)
    idx = [variable_index(m, r) for r in m.record]
    return (x, p; k...) -> (recorded=x[idx],)
end

"The `record` variable number `i` along the equilibrium branch `br`."
recorded(br, i) = [x[i] for x in br.recorded]

"""
    bifurcation_problem(m, u0, p, name)

BifurcationKit problem for model `m` from state `u0`, continued in parameter
`name`, with the exact Jacobian.
"""
function bifurcation_problem(m::Model, u0::AbstractVector, p::Parameters, name)
    F!(du, u, q) = m.rhs_iip(du, u, q)
    return BifurcationProblem(
        F!,
        u0,
        p,
        param_lens(m, name);
        J=(u, q) -> jacobian(u, m, q),
        record_from_solution=recorder(m),
        inplace=true,
    )
end

function _try(f, what)
    try
        return f()
    catch err
        err isa InterruptException && rethrow()
        @warn "Skipped: $what" exception = (err, catch_backtrace())
        return nothing
    end
end

# --------------------------------------------------------------------------
# De-duplication helpers

"Distance from (qx, qy) to the polyline through (xs[i], ys[i])."
function _polyline_distance(xs, ys, qx, qy)
    d = Inf
    for i in 1:(length(xs) - 1)
        ax, ay, bx, by = xs[i], ys[i], xs[i + 1], ys[i + 1]
        vx, vy = bx - ax, by - ay
        L2 = vx^2 + vy^2
        t = L2 == 0 ? 0.0 : clamp(((qx - ax) * vx + (qy - ay) * vy) / L2, 0.0, 1.0)
        d = min(d, hypot(qx - ax - t * vx, qy - ay - t * vy))
    end
    return d
end

# Whether the steady state `u` at parameter value `pv` is on branch `br`. Where the branch
# passes `pv`, its state there, from the two points around it, is corrected by Newton's
# method, and is compared with `u` in every variable, recorded or not.
function _on_branch(m::Model, br, name, p::Parameters, pv, u::AbstractVector; tol=1e-6)
    sols = br.sol
    q = set_param(p, name, pv)
    # at a bifurcation many states near the right one satisfy the equations to rounding:
    # those have a residual of nothing between them as well
    flat(w) =
        maximum(abs, w .- u) < 1e-2 * (1 + maximum(abs, u)) && all(
            t -> norm(rhs(u .+ t .* (w .- u), m, q)) <= 1e-9 * (1 + norm(u)),
            (0.25, 0.5, 0.75),
        )
    same(w) = all(abs.(w .- u) .<= tol .* (1e-3 .+ abs.(u))) || flat(w)
    for i in 1:(length(sols) - 1)
        a, b = sols[i], sols[i + 1]
        min(a.p, b.p) <= pv <= max(a.p, b.p) || continue
        t = a.p == b.p ? 0.0 : (pv - a.p) / (b.p - a.p)
        guess = a.x .+ t .* (b.x .- a.x)
        w, ok = newton(m, q, guess)
        # near a fold Newton's method may reach the other branch: then the steps between the
        # points decide
        if ok && _state_distance(w, guess) <= _state_distance(a.x, b.x) + 1e-6
            same(w) && return true
        elseif all(abs.(guess .- u) .<= abs.(b.x .- a.x) .+ tol .* (1 .+ abs.(u)))
            return true
        end
    end
    return false
end

function _curve_contains(c, s1, p1, p2; tol=1e-3)
    return _polyline_distance(getproperty(c, s1), c.param, p1, p2) <
           tol * (1 + abs(p1) + abs(p2))
end

# --------------------------------------------------------------------------

"""
    NewtonContracts(; rate = 0.25, also = nothing)

A Newton callback for `continuation` that refuses a step on which Newton does not converge
fast, which keeps a branch from jumping to another one.

The equations of a step only ask for a solution in the plane at the end of the step along
the predicted direction. Other branches cross that plane too. From a prediction close to its
own branch Newton converges quadratically: each correction is a small fraction of the one
before. On the way to another branch it wanders first. So a step is refused as soon as a
correction is more than `rate` times the one before, and BifurcationKit tries it again with
half the length. This compares corrections only with each other, so there is no length in it
that would have to suit the model. It also stops a Newton iteration that runs away, before
its linear equations become singular.

`also` is a second callback that has to agree.
"""
mutable struct NewtonContracts{F}
    rate::Float64
    also::F
    last::Vector{Float64}    # the last iterate: the solution, then the parameter
    correction::Float64      # how far it was from the one before
end

NewtonContracts(; rate=0.25, also=nothing) = NewtonContracts(rate, also, Float64[], Inf)

function (check::NewtonContracts)(s; fromNewton=false, kwargs...)
    isnothing(check.also) || check.also(s; fromNewton, kwargs...) || return false
    # the last call of a step repeats the last iterate, and does not have all the fields
    repeats = fromNewton ? !hasproperty(s, :J) : !hasproperty(s, :z0)
    repeats && return check.correction < Inf || s.step == 0
    # where a step would leave the range it ends on the edge: the parameter is fixed there
    now = [_flat_solution(s.x); fromNewton ? 0.0 : s.p]
    if s.step == 0
        check.last, check.correction = now, Inf
        return true
    end
    correction = _step_length(now, check.last)
    # below this a correction is rounding error
    rounding = 1e-7 * (1 + _step_length(now, zero(now)))
    fast = correction <= max(check.rate * check.correction, rounding)
    check.last = now
    check.correction = fast ? correction : Inf
    return fast && isfinite(correction)
end

# The numbers of a solution one after the other. On a curve of folds or Hopf points a
# solution is a state together with the first parameter (and the frequency).
_flat_solution(x::AbstractVector) = x
_flat_solution(x::Number) = [x]
_flat_solution(x::BK.BorderedArray) = [_flat_solution(x.u); _flat_solution(x.p)]

# Length as BifurcationKit measures a step: the mean square over the solution, and the
# parameter
function _step_length(a, b)
    d = a - b
    return sqrt(sum(abs2, @view d[1:(end - 1)]) / (length(d) - 1) + d[end]^2)
end

"""
    equilibrium_branches(m, p, name, prange; settings, steady)

Continue every distinct steady state found at `settings.n_seeds` values of
parameter `name` spread over `prange` (with `n_seeds = 1`: at its current
value only).
"""
function equilibrium_branches(
    m::Model,
    p::Parameters,
    name,
    prange;
    settings=ContinuationSettings(),
    steady=SteadyStateSettings(),
)
    opts = with_model_solvers(opts_eq(prange, settings, n_variables(m)), m, settings)
    branches = Any[]
    seeds = if settings.n_seeds == 1
        [clamp(getproperty(p, Symbol(name)), prange...)]
    else
        range(prange[1], prange[2]; length=settings.n_seeds)
    end
    for pv in seeds
        ps = set_param(p, name, pv)
        for u0 in find_steady_states(m, ps; settings=steady)
            any(br -> _on_branch(m, br, name, p, pv, u0), branches) && continue
            br = _try("equilibrium branch from $name = $pv") do
                return continuation(
                    bifurcation_problem(m, u0, ps, name),
                    PALC(),
                    opts;
                    bothside=Val(true),
                    normC=norminf,
                    callback_newton=NewtonContracts(; rate=settings.newton_rate),
                    verbosity=settings.verbosity,
                )
            end
            isnothing(br) && continue
            _warn_where_stuck(br, name, prange, settings)
            _mark_turning_points!(br)
            _add_missed_folds!(br)
            _solve_for_folds!(br, m, settings)
            _locate_at_ends!(br, m, ps, name)
            push!(branches, br)
        end
    end
    return branches
end

# Say where a branch of steady states stopped because no step was accepted, and how to go on
function _warn_where_stuck(br, name, prange, settings)
    br.retcode == BK.ReturnCode.DsLessThanMin || return nothing
    ends = unique([first(br.branch.param), last(br.branch.param)])
    for v in filter(v -> minimum(prange) < v < maximum(prange), ends)
        v = round(v; sigdigits=6)
        @warn "A branch of steady states stopped at $name = $v: no step was accepted, down to " *
            "$(settings.dsmin). To carry on from there, with smaller steps: $name=$v " *
            "continuation.n_seeds=1 continuation.dsmin=$(settings.dsmin / 100). If the model " *
            "has a corner there, start from a value on the other side of it. To accept every " *
            "step that converges: continuation.newton_rate=inf"
    end
    return nothing
end

# A simple real eigenvalue crossing zero is reported by BifurcationKit as a branch point
# (:bp) even when it is a fold (saddle-node), e.g. in one-variable models. Relabel a :bp as
# :fold when the branch turns round in the parameter there, so that folds are always named
# and continued as folds. The same for a :nd where one eigenvalue crosses: a fold where the
# two real eigenvalues also become a complex pair within the same step.
function _mark_turning_points!(br)
    ps = br.branch.param
    n = length(ps)
    drop = Int[]
    for (i, sp) in pairs(br.specialpoint)
        sp.type == :bp || (sp.type == :nd && abs(sp.δ[1]) == 1) || continue
        j = sp.idx
        (2 <= j <= n - 1) || continue
        # compare a few steps either side: points located by bisection can repeat a value
        before, after = ps[j] - ps[max(1, j - 5)], ps[min(n, j + 5)] - ps[j]
        before * after < 0 || continue
        if any(q -> q.type == :fold && abs(q.idx - j) <= 2, br.specialpoint)
            push!(drop, i)                       # already reported as a fold
        else
            br.specialpoint[i] = setproperties(sp; type=:fold)
        end
    end
    deleteat!(br.specialpoint, drop)
    return br
end

# Put the folds of a branch exactly where they are. BifurcationKit estimates them from the
# points around them, so that the last digits depend on where the steps happen to land.
function _solve_for_folds!(br, m::Model, settings)
    not_there = Int[]
    for (i, sp) in pairs(br.specialpoint)
        sp.type == :fold || continue
        sp.status == :missed && push!(not_there, i)
        found = try
            BK.newton(br, i; start_with_eigen=true, normN=norminf)
        catch err
            err isa InterruptException && rethrow()
            continue     # the estimate stays
        end
        solution = _flat_solution(found.u)
        u, value = solution[1:(end - 1)], solution[end]
        moved = _step_length([u; value], [sp.x; sp.param])
        BK.converged(found) && moved < settings.dsmax || continue
        br.specialpoint[i] = setproperties(
            sp; x=u, param=value, printsol=recorder(m)(u, value), status=:converged
        )
        setdiff!(not_there, i)
    end
    deleteat!(br.specialpoint, not_there)
    return br
end

# A step that passes a fold and also a Hopf point is reported as the Hopf point only. Where
# the parameter turns round and no fold is listed, add one. `_solve_for_folds!` puts it in
# its place, or takes it out again if there is none.
function _add_missed_folds!(br)
    ps, points = br.branch.param, br.specialpoint
    for j in 2:(length(ps) - 1)
        (ps[j] - ps[j - 1]) * (ps[j + 1] - ps[j]) < 0 || continue
        any(q -> q.type in (:fold, :bp, :nd) && abs(q.idx - j) <= 2, points) && continue
        before, at, after = (br.sol[k] for k in (j - 1):(j + 1))
        i = something(findfirst(q -> q.type != :endpoint && q.idx >= j, points), 0)
        i == 0 && continue       # only steps with another bifurcation lose a fold
        event = points[i]
        event.idx <= j + 1 || continue
        along = after.x - before.x
        fold = setproperties(
            event;
            type=:fold,
            idx=j,
            param=at.p,
            x=copy(at.x),
            τ=BK.BorderedArray(along ./ norminf(along), zero(at.p)),
            δ=(1, 0),
            ind_ev=argmin(abs.(br.eig[j].eigenvals)),
            status=:missed,
        )
        insert!(points, i, fold)
    end
    return br
end

# BifurcationKit does not search the last step of a branch, which ends on the edge of the
# range, and puts a bifurcation from that step on the edge. Find it by bisection in the
# parameter.
function _locate_at_ends!(br, m::Model, p::Parameters, name)
    ps = br.branch.param
    n_unstable(u, v) = count(
        >(br.contparams.tol_stability) ∘ real,
        stability_eigen(u, m, set_param(p, name, v))[1],
    )
    for (i, sp) in pairs(br.specialpoint)
        sp.type in (:bp, :hopf, :nd) || continue
        edge = if sp.param == ps[1]
            1
        elseif sp.param == ps[end]
            length(ps)
        else
            continue
        end
        inner = edge == 1 ? findfirst(!=(ps[1]), ps) : findlast(!=(ps[end]), ps)
        isnothing(inner) && continue
        u, value, w, out = br.sol[inner].x, ps[inner], br.sol[edge].x, ps[edge]
        inside = n_unstable(u, value)
        n_unstable(w, out) == inside && continue
        for _ in 1:40
            v = (value + out) / 2
            x, converged = newton(m, set_param(p, name, v), (u .+ w) ./ 2)
            converged || break
            n_unstable(x, v) == inside ? ((u, value) = (x, v)) : ((w, out) = (x, v))
        end
        br.specialpoint[i] = setproperties(sp; x=w, param=out, printsol=recorder(m)(w, out))
    end
    return br
end

const CODIM2_TYPES = (:bt, :cusp, :gh, :zh, :hh)

"""
    ContinuationResult

Everything [`explore`](@ref) found: `equilibria` (branches), `folds` and
`hopfs` (codim-2 curves), `orbits` (periodic-orbit branches, each with the
Hopf point it starts from), `switched` (curves from codim-2 points),
`codim2_points`, and the parameters and ranges used.
"""
const ContinuationResult = NamedTuple

"""
    explore(m, p; param1, range1, param2, range2, settings, steady)

Run the automatic bifurcation exploration of model `m` at parameters `p`:
equilibrium branches in `param1`, their folds and Hopf points continued in
`param2`, codim-2 points, periodic orbits from every Hopf point and curves
from BT / ZH / HH points. Codim-2 curves are bounded by `range2` in
`param2` and by `max_steps_codim2` in `param1`. Returns a NamedTuple (see
[`ContinuationResult`](@ref)).
"""
function explore(
    m::Model,
    p::Parameters;
    param1,
    range1,
    param2=nothing,
    range2=nothing,
    settings=ContinuationSettings(),
    steady=SteadyStateSettings(),
)
    s1 = Symbol(param1)
    n = n_variables(m)
    eq = equilibrium_branches(m, p, param1, range1; settings, steady)
    folds, hopfs, orbits, switched = Any[], Any[], Any[], Any[]
    codim2 = !isnothing(param2)
    if codim2
        isnothing(range2) && error("explore needs range2 as well as param2")
        lens2 = param_lens(m, param2)
        p2_base = getproperty(p, Symbol(param2))
        o2 = with_model_solvers(opts_codim2(range2, settings, n), m, settings)
    end

    for br in eq, (i, sp) in pairs(br.specialpoint)
        sp.type in (:fold, :hopf) || continue
        store = sp.type == :fold ? folds : hopfs
        if codim2 &&
            has_delays(m) &&
            !any(c -> _curve_contains(c, s1, sp.param, p2_base), store)
            c = _try("$(sp.type) curve from $s1 = $(sp.param)") do
                return (sp.type == :fold ? dde_fold_curve : dde_hopf_curve)(
                    m, br, i, param2, range2; settings, range1
                )
            end
            isnothing(c) || push!(store, c)
        elseif codim2 && !any(c -> _curve_contains(c, s1, sp.param, p2_base), store)
            c = _try("$(sp.type) curve from $s1 = $(sp.param)") do
                return continuation(
                    br,
                    i,
                    lens2,
                    o2;
                    start_with_eigen=true,
                    detect_codim2_bifurcation=2,
                    update_minaug_every_step=1,
                    bothside=Val(true),
                    bdlinsolver=MatrixBLS(),
                    normC=norminf,
                    callback_newton=NewtonContracts(; rate=settings.newton_rate),
                    verbosity=settings.verbosity,
                )
            end
            isnothing(c) || push!(store, c)
        end
        if sp.type == :hopf && settings.periodic_orbits && has_delays(m)
            po = _try("periodic orbits (by simulation) from Hopf at $s1 = $(sp.param)") do
                return dde_orbit_sweep(m, p, br, sp, s1, range1)
            end
            isnothing(po) || push!(orbits, (from=sp, branch=po))
        elseif sp.type == :hopf && settings.periodic_orbits
            po = _try("periodic orbits from Hopf at $s1 = $(sp.param)") do
                return cycles_from_hopf(
                    m,
                    p,
                    s1,
                    br,
                    i,
                    range1;
                    settings,
                    folds=Tuple{Float64,Vector{Float64}}[
                        (q.param, Vector{Float64}(q.x)) for b in eq for
                        q in b.specialpoint if q.type == :fold
                    ],
                )
            end
            isnothing(po) || push!(orbits, (from=sp, branch=po))
        end
    end

    points = Any[]
    if has_delays(m)
        for (kind, curves) in ((:fold, folds), (:hopf, hopfs)),
            c in curves,
            q in dde_codim2_points(c, kind, s1)

            any(
                r -> r.type == q.type && abs(r.p1 - q.p1) + abs(r.p2 - q.p2) < 1e-3, points
            ) || push!(points, q)
        end
    end
    for (kind, curves) in ((:fold, folds), (:hopf, hopfs)),
        c in curves,
        (i, sp) in pairs(c.specialpoint)

        sp.type in CODIM2_TYPES || continue
        # Hopf–Hopf needs two pairs of eigenvalues (n ≥ 4) and zero–Hopf three (n ≥ 3):
        # in smaller systems these are numerical artefacts of the test functions.
        (sp.type == :hh && n < 4 || sp.type == :zh && n < 3) && continue
        p1 = get(sp.printsol, s1, NaN)
        any(
            q -> q.type == sp.type && abs(q.p1 - p1) + abs(q.p2 - sp.param) < 1e-4, points
        ) && continue
        push!(points, (type=sp.type, on=kind, p1=p1, p2=sp.param))
        if settings.switch_at_codim2 && sp.type in (:bt, :zh, :hh)
            newc = _try("curve switched from $(sp.type) at ($p1, $(sp.param))") do
                return continuation(
                    c,
                    i,
                    o2;
                    detect_codim2_bifurcation=2,
                    normC=norminf,
                    callback_newton=NewtonContracts(; rate=settings.newton_rate),
                    verbosity=settings.verbosity,
                )
            end
            isnothing(newc) || push!(switched, (from=sp.type, curve=newc))
        end
    end
    return (;
        model=m,
        params=p,
        equilibria=eq,
        folds,
        hopfs,
        orbits,
        switched,
        codim2_points=points,
        param1=s1,
        range1,
        param2=isnothing(param2) ? nothing : Symbol(param2),
        range2,
    )
end

function _hopf_eig(m::Model, br, sp)
    ps = set(getparams(br), BK.getlens(br), sp.param)
    λ = stability_eigen(sp.x, m, ps)[1]
    # a real eigenvalue may be closer to zero than the pair
    pairs = filter(_is_complex, λ)
    λ = isempty(pairs) ? λ : pairs
    return λ[argmin(abs.(real.(λ)))]
end

"""
    summarize(res; io = stdout)

Print a plain-text table of everything [`explore`](@ref) found: folds and
Hopf points (with frequency ω) on each equilibrium branch, codim-2 points,
and bifurcations of periodic orbits.
"""
function summarize(res; io=stdout)
    s1, s2 = res.param1, res.param2
    println(io, "== Equilibrium branches: ", length(res.equilibria))
    names = _point_names(res)
    for (b, br) in enumerate(res.equilibria), (i, sp) in pairs(br.specialpoint)
        haskey(names, (b, i)) || continue
        ω = if sp.type == :hopf
            "  (ω ≈ $(round(abs(imag(_hopf_eig(res.model, br, sp))), sigdigits = 4)))"
        else
            ""
        end
        println(
            io,
            "  branch $b: $(names[(b, i)]) $(sp.type) at $s1 = $(round(sp.param, sigdigits = 6))$ω",
        )
    end
    if !isnothing(s2)
        println(
            io,
            "== Codim-2 curves in ($s1, $s2): $(length(res.folds)) fold, $(length(res.hopfs)) Hopf, ",
            "$(length(res.switched)) switched from codim-2 points",
        )
        for q in res.codim2_points
            println(
                io,
                "  $(q.type) on $(q.on) curve at $s1 = $(round(q.p1, sigdigits = 6)), $s2 = $(round(q.p2, sigdigits = 6))",
            )
        end
    end
    cycles = _named_orbits(res)
    println(io, "== Periodic-orbit branches: ", length(cycles))
    hopfs = [o.from.param for o in res.orbits]
    for (o, q) in enumerate(cycles)
        from = if isempty(q.parent)
            "Hopf at $s1 = $(round(hopfs[o], sigdigits = 6))"
        else
            q.name
        end
        for (i, e) in enumerate(q.cycle.events)
            println(
                io,
                "  from $from: $(PO_LABELS[e.type]) at $s1 = $(round(e.value, sigdigits = 6))",
                e.type == :pd ? " ($(q.points[i]))" : "",
                haskey(q.cycle.notes, i) ? ": $(q.cycle.notes[i])" : "",
            )
        end
        mesh = _describe_mesh(q.cycle)
        isempty(mesh) || println(io, "  from $from: ", mesh)
        for a in q.cycle.abrupt
            println(io, "  from $from: ", describe_abrupt(a, q.cycle, s1, res.model.record))
        end
    end
end

# Every branch of limit cycles by name: those from the Hopf points H1, H2, … and those that
# branch off them
function _named_orbits(res)
    names = _point_names(res)
    from(o) = only(
        name for ((b, i), name) in names if res.equilibria[b].specialpoint[i] === o.from
    )
    return named_cycles([from(o) => o.branch for o in res.orbits])
end

"""
    save_continuation(res, dir)

Write the branches as CSV files in `dir`, which [`read_diagram`](@ref) and
`make diagram` read back:

- `equilibria.csv`: branch, param1, every record variable, stable
- `special_points.csv`: branch, type (fold, hopf, bp), param1, record variables
- `periodic_orbits.csv`: orbit (the number of the branch), param1, max and min of every record
  variable over the orbit, period, stable (from the Floquet multipliers)
- `orbit_points.csv`: bifurcations of periodic orbits (fold of cycles,
  period doubling, Neimark–Sacker, branch point), with max / min there
- `codim2_curves.csv`: kind (fold, hopf, switched), curve, param1, param2
- `codim2_points.csv`: type, on, param1, param2
"""
function save_continuation(res, dir)
    m = res.model
    rec = m.record
    s1 = res.param1
    open(joinpath(dir, "equilibria.csv"), "w") do io
        println(io, "branch,$s1,", join(rec, ","), ",stable")
        for (b, br) in enumerate(res.equilibria), i in eachindex(br.param)
            println(
                io, b, ",", br.param[i], ",", join(br.recorded[i], ","), ",", br.stable[i]
            )
        end
    end
    open(joinpath(dir, "special_points.csv"), "w") do io
        println(io, "branch,type,$s1,", join(rec, ","))
        for (b, br) in enumerate(res.equilibria), sp in br.specialpoint
            sp.type in (:fold, :hopf, :bp) || continue
            println(
                io, b, ",", sp.type, ",", sp.param, ",", join(sp.printsol.recorded, ",")
            )
        end
    end
    cycles = _named_orbits(res)
    mm = join(("$(r)_max,$(r)_min" for r in rec), ",")
    extremes(low, high) = join((x for (l, h) in zip(low, high) for x in (h, l)), ",")
    open(joinpath(dir, "periodic_orbits.csv"), "w") do io
        println(io, "orbit,$s1,", mm, ",period,stable")
        for (o, q) in enumerate(cycles), i in eachindex(q.cycle.values)
            c = q.cycle
            println(
                io,
                o,
                ",",
                c.values[i],
                ",",
                extremes(c.low[i, :], c.high[i, :]),
                ",",
                c.period[i],
                ",",
                is_stable(c)[i],
            )
        end
    end
    open(joinpath(dir, "orbit_points.csv"), "w") do io
        println(io, "orbit,type,$s1,", mm)
        for (o, q) in enumerate(cycles), e in q.cycle.events
            println(io, o, ",", e.type, ",", e.value, ",", extremes(e.low, e.high))
        end
    end
    if !isnothing(res.param2)
        open(joinpath(dir, "codim2_curves.csv"), "w") do io
            println(io, "kind,curve,$s1,$(res.param2)")
            for (kind, curves) in (
                ("fold", res.folds),
                ("hopf", res.hopfs),
                ("switched", [sw.curve for sw in res.switched]),
            )
                for (c, cv) in enumerate(curves), i in eachindex(cv.param)
                    println(io, kind, ",", c, ",", getproperty(cv, s1)[i], ",", cv.param[i])
                end
            end
        end
        open(joinpath(dir, "codim2_points.csv"), "w") do io
            println(io, "type,on,$s1,$(res.param2)")
            for q in res.codim2_points
                println(io, q.type, ",", q.on, ",", q.p1, ",", q.p2)
            end
        end
    end
    return dir
end

"""
    continuation_parameter(cfg, p)

The parameter to move and its range, `(name, (lo, hi))`, from `continuation`: `vary` (else
`param1`), and `range`, else `range1` if that is for the same parameter, else the default of
[`run_onset`](@ref). `(nothing, nothing)` if there is neither.
"""
function continuation_parameter(cfg::AbstractDict, p::Parameters)
    e = _section(cfg, "continuation")
    name = String(get(e, "vary", get(e, "param1", "")))
    isempty(name) && return nothing, nothing
    m = cfg["_model"]
    is_parameter(m, name) || error(
        "continuation.vary: '$name' is not a parameter of model \"$(m.name)\" (it has $(join(user_parameters(m), ", ")))",
    )
    r = if haskey(e, "range")
        e["range"]
    elseif name == get(e, "param1", "")
        get(e, "range1", nothing)
    else
        nothing
    end
    isnothing(r) && return name,
    _onset_range(cfg, name, Float64(getproperty(p, Symbol(name))); section="")
    length(r) == 2 || error("The range of $name must be two numbers: lo,hi")
    return name, Float64.(minmax(r...))
end

# The number of each point among those of its type, in order of the parameter: (branch,
# index) => name
function _point_names(res)
    points = sort([
        (sp.type, sp.param, b, i) for (b, br) in enumerate(res.equilibria) for
        (i, sp) in pairs(br.specialpoint) if sp.type in (:fold, :hopf, :bp)
    ])
    counts, names = Dict{Symbol,Int}(), Dict{Tuple{Int,Int},String}()
    for (type, _, b, i) in points
        counts[type] = get(counts, type, 0) + 1
        names[(b, i)] =
            Dict(:fold => "F", :hopf => "H", :bp => "B")[type] * string(counts[type])
    end
    return names
end

"""
    run_continuation(cfg)

`make continue` (`MODE=steady-state`): run [`explore`](@ref) with the model, `parameters`
and `continuation` of `cfg` (`param1`, `range1`, optional `param2`, `range2`), print the
summary and save summary.txt, results.json ([`save_results`](@ref)), the CSV files (see
[`save_continuation`](@ref)) and, with Plots loaded, the XPP-style diagram.png in
results/<name>/continuation/. `set`, `vary` and `range` can take the place of the file's
parameters, `param1` and `range1`, as in [`run_continue`](@ref).
"""
function run_continuation(cfg::AbstractDict)
    e = _section(cfg, "continuation")
    haskey(e, "set") && println("Set: ", use_set!(cfg, string(e["set"])))
    haskey(e, "line") && error("--line goes with forca continue all, pattern or cycle")
    m, p = cfg["_model"], model_params(cfg)
    isnothing(m.space) || return run_space_continuation(cfg)
    isempty(m.inputs) ||
        println("Without space or conduction delays; `forca continue all` includes both.")
    name, range = continuation_parameter(cfg, p)
    isnothing(name) && error("continuation needs param1 and range1 (or vary and range)")
    p2 = get(e, "param2", nothing)
    # param2 = "" (e.g. --param2=): one parameter only
    if (p2 == name || p2 == "")
        p2 = nothing
    end
    res = explore(
        m,
        p;
        param1=name,
        range1=range,
        param2=p2,
        range2=isnothing(p2) ? nothing : Tuple(Float64.(e["range2"])),
        settings=continuation_settings(cfg),
        steady=steady_state_settings(cfg),
    )
    dir = results_dir(cfg, "continuation")
    summarize(res)
    open(io -> summarize(res; io), joinpath(dir, "summary.txt"), "w")
    save_continuation(res, dir)
    draw_diagram(cfg, dir)
    println()
    _save_results_file(res, dir)
    return res
end
