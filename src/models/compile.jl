# compile.jl
# Compile the symbolic equations of a model into fast right-hand sides and exact Jacobians.

# In place of the functions of the field inputs, for a model that has none
_no_inputs(args...) = error("This model has no field inputs")

# Turn the text of a model into functions: every expression is parsed into symbols
# (Symbolics), differentiated, and built into Julia code. In here
#   F    the equations, with the field inputs as symbols ψ
#   S    the sources of the field inputs
#   D    the coefficients of laplacian(u_j) in equation i, diffusion coefficients included
#   C    those of dx(u_j), then those of dy(u_j)
function _compile(
    name,
    description,
    file,
    vars,
    pnames,
    defaults,
    inputs,
    diffusion,
    record,
    eqs,
    exprs;
    space=nothing,
    formulas=Dict{Symbol,KernelFormula}(),
    nonnegative=false,
    quantities=_YAMLDict(),
)
    n, m = length(vars), length(inputs)
    usym = [Symbolics.variable(v.name) for v in vars]
    psym = [Symbolics.variable(pn) for pn in pnames]
    ψsym = [Symbolics.variable(inp.name) for inp in inputs]
    # the names that each kind of expression may use
    env = Dict{Symbol,Any}(zip(pnames, psym))
    penv = copy(env)                       # parameters only (delays, diffusion)
    penv[:__now__] = usym
    lags = LagRegistry([v.name for v in vars], penv)
    derivatives = DerivativeRegistry([v.name for v in vars])
    for (v, s) in zip(vars, usym)
        env[v.name] = s
    end
    for (inp, s) in zip(inputs, ψsym)
        env[inp.name] = s
    end
    for (k, v) in exprs
        k = Symbol(k)
        haskey(env, k) &&
            error("Expression name '$k' clashes with a variable, parameter or input")
        env[k] = parse_expression(v, env, "expression '$k'", lags, derivatives)
    end
    F = Num[
        Num(
            parse_expression(e, env, "equation for d$(vars[i].name)/dt", lags, derivatives)
        ) for (i, e) in enumerate(eqs)
    ]
    # sources of the field inputs (functions of the states and parameters only)
    srcenv = copy(env)
    for inp in inputs
        delete!(srcenv, inp.name)
    end
    for k in keys(quantities)
        haskey(env, Symbol(k)) && error(
            "Quantity name '$k' clashes with a variable, parameter, input or expression"
        )
    end
    qs = Quantity[_quantity(k, v, srcenv) for (k, v) in quantities]
    S = Num[
        Num(parse_expression(inp.source, srcenv, "source of input $(inp.name)", lags)) for
        inp in inputs
    ]
    _check_no_derivatives(derivatives, [q.name => q.expression for q in qs], "quantity")
    _check_no_derivatives(
        derivatives, [inp.name => s for (inp, s) in zip(inputs, S)], "source of input"
    )
    F, D, C = _take_out_derivatives(F, derivatives, psym)
    diffusion = _all_diffusion(diffusion, D, derivatives, penv)
    if !isempty(diffusion) || !isempty(derivatives.syms) || !isnothing(space)
        taken = [keys(env)..., Symbol.(keys(quantities))...]
        for d in DERIVATIVES
            d in taken && error(
                "The name '$d' stands for a derivative in space ($d(u)): give the variable, parameter or expression called '$d' another name",
            )
        end
    end
    cross_diffusion = any(!iszero(D[i, j]) for i in 1:n, j in 1:n if i != j)
    advection = (any(!iszero, C[:, 1:n]), any(!iszero, C[:, (n + 1):end]))
    m > 0 &&
        (cross_diffusion || any(advection)) &&
        error(
            "Model \"$name\" has nonlocal field inputs: with these, each equation can only have the laplacian of its own variable, not dx, dy or the laplacian of another one",
        )

    # delayed states: lagsym[i, j] = variable i a delay τ_j ago
    nd = length(lags.taus)
    lagsym = Num[
        get(lags.syms, (i, j), Symbolics.variable(Symbol(vars[i].name, "_lag", j))) for
        i in 1:n, j in 1:nd
    ]
    lagvec = vec(lagsym)
    # steady states see a constant history: u(t - τ) = u
    now = Dict(lagsym[i, j] => usym[i] for i in 1:n, j in 1:nd)
    nolag(x) = nd == 0 ? x : [Symbolics.substitute(e, now) for e in x]

    # point model: input = weight × source
    wsym = psym[(end - m + 1):end]
    subs = Dict(ψsym[j] => wsym[j] * S[j] for j in 1:m)
    # point model, delays kept
    Fdelay = m == 0 ? F : [Symbolics.substitute(f, subs) for f in F]
    Fpoint = nolag(Fdelay)
    Jpoint = Symbolics.jacobian(Fpoint, usym)

    rhs_oop, rhs_iip = _build(Fpoint, usym, psym)
    jac_oop, _ = _build(Jpoint, usym, psym)
    ψarg = m == 0 ? [Symbolics.variable(:_noinput)] : ψsym
    Floc = nolag(F)
    _, local_rhs_iip = _build(Floc, usym, ψarg, psym)
    local_jac_oop, _ = _build(Symbolics.jacobian(Floc, usym), usym, ψarg, psym)
    Sloc = nolag(S)
    input_jac_oop, source_oop, source_iip, source_jac_oop = if m == 0
        _no_inputs, _no_inputs, _no_inputs, _no_inputs
    else
        _build(Symbolics.jacobian(Floc, ψsym), usym, ψarg, psym)[1],
        _build(Sloc, usym, psym)...,
        _build(Symbolics.jacobian(Sloc, usym), usym, psym)[1]
    end
    diffusion_oop, _ = _build(D, psym)
    advection_oop, _ = _build(C, psym)
    delays = if nd > 0
        _compile_delays(lags, Fdelay, F, S, nolag; usym, lagvec, ψsym, ψarg, psym)
    else
        nothing
    end
    # a kernel given as a formula can have a weight that follows its parameters
    if !isempty(formulas) && !isempty(inputs)
        rhs_oop, rhs_iip, jac_oop, delays = _with_current_weights(
            inputs, rhs_oop, rhs_iip, jac_oop, delays
        )
    end
    return Model(
        name,
        description,
        file,
        vars,
        pnames,
        defaults,
        inputs,
        diffusion,
        formulas,
        nonnegative,
        qs,
        record,
        eqs,
        rhs_oop,
        rhs_iip,
        jac_oop,
        local_rhs_iip,
        local_jac_oop,
        input_jac_oop,
        source_oop,
        source_iip,
        source_jac_oop,
        diffusion_oop,
        advection_oop,
        cross_diffusion,
        advection,
        delays,
        space,
    )
end

# The equations without their derivatives in space, and the matrices of the coefficients of
# these: D[i, j] of laplacian(u_j) in equation i, C[i, j] of dx(u_j) and C[i, n + j] of dy(u_j).
# The coefficients have to be constant in space and time.
function _take_out_derivatives(F, derivatives::DerivativeRegistry, psym)
    names = derivatives.names
    n = length(names)
    D, C = fill(Num(0), n, n), fill(Num(0), n, 2n)
    isempty(derivatives.syms) && return F, D, C
    parameters = Set(Symbolics.unwrap.(psym))
    for ((f, j), symbol) in derivatives.syms
        coefficients = Symbolics.jacobian(F, [symbol])
        for i in 1:n
            c = coefficients[i, 1]
            all(in(parameters), Symbolics.get_variables(c)) || error(
                "In the equation for d$(names[i])/dt: $f($(names[j])) can only be multiplied by parameters and numbers, and only once, got the coefficient $c",
            )
            f == :laplacian ? (D[i, j] = c) : (C[i, f == :dx ? j : n + j] = c)
        end
    end
    nothing_there = Dict(symbol => 0 for symbol in values(derivatives.syms))
    return Num[Symbolics.substitute(f, nothing_there) for f in F], D, C
end

# Add the `diffusion` section to the coefficients D, and give back that section with what
# the equations say about the laplacian of their own variable
function _all_diffusion(section, D, derivatives::DerivativeRegistry, penv)
    diffusion = copy(section)
    for (i, name) in enumerate(derivatives.names)
        in_equation = !iszero(D[i, i])
        if haskey(section, name)
            in_equation && error(
                "The equation for d$name/dt has laplacian($name), and `diffusion` gives a coefficient for $name too: leave one of them out",
            )
            D[i, i] = Num(parse_expression(section[name], penv, "diffusion of $name"))
        elseif in_equation
            diffusion[name] = string(D[i, i])
        end
    end
    return diffusion
end

# A helper expression with a derivative in space is for equations only
function _check_no_derivatives(derivatives::DerivativeRegistry, named, what)
    symbols = Set(Symbolics.unwrap.(collect(values(derivatives.syms))))
    for (name, ex) in named
        any(in(symbols), Symbolics.get_variables(ex)) && error(
            "The $what '$name' uses an expression with a derivative in space, which only equations can have",
        )
    end
end

# The functions of the point model, which use the hidden weights, with those brought up to
# date at every call
function _with_current_weights(inputs, rhs_oop, rhs_iip, jac_oop, delays)
    # the parameters of the last call, what came of them, and the kernels they are for
    seen = Ref{Any}(nothing)
    function current(p)
        last = seen[]
        if !isnothing(last) && isequal(last[1], p)
            all(
                x -> x[1].formula === x[2] && x[1].dimension == last[4],
                zip(inputs, last[3]),
            ) && return last[2]
        end
        q = _current_weights(inputs, p)
        seen[] = (p, q, [inp.formula for inp in inputs], inputs[1].dimension)
        return q
    end
    fresh(f) = (args...) -> f(args[1:(end - 1)]..., current(args[end]))
    if !isnothing(delays)
        delays = setproperties(
            delays,
            (;
                rhs_oop=fresh(delays.rhs_oop),
                rhs_iip=fresh(delays.rhs_iip),
                jac_now=fresh(delays.jac_now),
                jac_lag=fresh(delays.jac_lag),
            ),
        )
    end
    return fresh(rhs_oop), fresh(rhs_iip), fresh(jac_oop), delays
end

# A symbolic expression as two Julia functions: one that returns its value, one that writes
# it into its first argument
_build(ex, args...) = Symbolics.build_function(ex, args...; expression=Val{false})

# The functions that a model with delays needs besides (DelayParts). `Fdelay` are the
# equations of the point model and `F` those with field inputs, both with the delayed states
# `lagvec` still in them; `nolag` replaces those by the present ones
function _compile_delays(lags, Fdelay, F, S, nolag; usym, lagvec, ψsym, ψarg, psym)
    jacobian_of(ex, vars) = nolag(Symbolics.jacobian(ex, vars))
    taus_oop, _ = _build(Num.(lags.taus), psym)
    rhs_oop, rhs_iip = _build(Fdelay, usym, lagvec, psym)
    jac_now, _ = _build(jacobian_of(Fdelay, usym), usym, psym)
    jac_lag, _ = _build(jacobian_of(Fdelay, lagvec), usym, psym)
    _, local_rhs_iip = _build(F, usym, lagvec, ψarg, psym)
    local_jac_now, _ = _build(jacobian_of(F, usym), usym, ψarg, psym)
    local_jac_lag, _ = _build(jacobian_of(F, lagvec), usym, ψarg, psym)
    input_jac, source_iip, source_jac_now, source_jac_lag = if isempty(ψsym)
        _no_inputs, _no_inputs, _no_inputs, _no_inputs
    else
        _build(jacobian_of(F, ψsym), usym, ψarg, psym)[1],
        _build(S, usym, lagvec, psym)[2],
        _build(jacobian_of(S, usym), usym, psym)[1],
        _build(jacobian_of(S, lagvec), usym, psym)[1]
    end
    return DelayParts(
        lags.texts,
        taus_oop,
        rhs_oop,
        rhs_iip,
        jac_now,
        jac_lag,
        local_rhs_iip,
        local_jac_now,
        local_jac_lag,
        input_jac,
        source_iip,
        source_jac_now,
        source_jac_lag,
    )
end
