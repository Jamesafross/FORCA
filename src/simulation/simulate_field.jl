# simulate_field.jl
# Time simulation of a neural field model on a ring (periodic 1D domain), or
# on a line with absorbing edges (edges.jl),
# with the same kernels, delays and parameters as the stability analysis in
# field.jl (`make sim MODE=field`).
#
# Method (pseudo-spectral, exact in the linear part):
# - every model variable lives on a grid x_j = jL/N;
# - each field input ψ = w ⊗ s (with delays) is LINEAR in its source s, so
#   it is computed mode by mode in a real Fourier basis {1, cos k_m x,
#   sin k_m x}: Ŵ(k, λ) is realised as ż = A(k) z + b ŝ, ψ̂ = c(k)·z
#   (no delays: ψ̂ = Ŵ(k) ŝ). Cos and sin parts obey the same equations
#   because Ŵ depends on k only through k²;
# - diffusion is applied spectrally (-D k²);
# - the local equations are the model's own, evaluated at each grid point.
# Linearising this system about a homogeneous state gives exactly
# field_matrix(u, m, p, k_m) for every ring mode, so growth rates measured
# in a simulation can be compared directly with the dispersion relation.

"""
    RingGrid(L, N)

Periodic grid of `N` points (N even) on a ring of length `L`: positions `x`,
synthesis matrix `S` (column j = basis function j on the grid: 1, then
cos/sin pairs, then the Nyquist cosine), its inverse `T` (grid → Fourier
coefficients) and the wavenumber `kcol[j]` of each column.
"""
struct RingGrid
    L::Float64
    N::Int
    x::Vector{Float64}
    S::Matrix{Float64}
    T::Matrix{Float64}
    kcol::Vector{Float64}
end

function RingGrid(L, N)
    iseven(N) || error("n_x must be even, got $N")
    x = collect(0:(N - 1)) .* (L / N)
    S = zeros(N, N)
    kcol = zeros(N)
    S[:, 1] .= 1.0
    for j in 1:(N ÷ 2 - 1)
        k = 2π * j / L
        S[:, 2j] .= cos.(k .* x)
        S[:, 2j + 1] .= sin.(k .* x)
        kcol[2j] = kcol[2j + 1] = k
    end
    S[:, N] .= cos.((π * N / L) .* x)
    kcol[N] = π * N / L
    return RingGrid(Float64(L), N, x, S, inv(S), kcol)
end

"Columns of ring mode `j`: `(cos column, sin column)`; the sin column is 0 for j = 0."
mode_columns(g::RingGrid, j) = j == 0 ? (1, 0) : (2j, 2j + 1)

struct InputOnRing
    nz::Int
    W::Vector{Float64}         # nz = 0: transfer per column
    A::Array{Float64,3}        # nz × nz × N
    b::Vector{Float64}
    cv::Matrix{Float64}        # nz × N
    zoff::Int
end

"""
    FieldRHS

Callable right-hand side `(du, y, _, t)` of the field model on a ring, built
by [`field_rhs`](@ref). State layout: each variable on the grid
(variable-major, `N` values each), then the delay states of each input
(nz × N, column-major by Fourier column).
"""
struct FieldRHS{P}
    model::Model
    p::P
    g::RingGrid
    inputs::Vector{InputOnRing}
    D::Vector{Float64}
    len::Int
    # work buffers
    # N × n_inputs, sources on the grid
    src::Matrix{Float64}
    # Fourier coefficients of sources
    shat::Matrix{Float64}
    psihat::Matrix{Float64}
    psi::Matrix{Float64}
    uloc::Vector{Float64}
    duloc::Vector{Float64}
    ψloc::Vector{Float64}
    sloc::Vector{Float64}
    tmp::Vector{Float64}
    tmp2::Vector{Float64}
    # discrete delays (empty without)
    τs::Vector{Float64}
    # delayed local state, [u(t-τ₁); u(t-τ₂); …]
    lagloc::Vector{Float64}
    edges::Union{Nothing,AbsorbingEdges}
end

"""
    field_rhs(m, p, g::RingGrid; edges = nothing)

Right-hand side of the field version of model `m` on ring grid `g`, damped in
the strips of `edges` ([`AbsorbingEdges`](@ref)) if given.
"""
function field_rhs(m::Model, p, g::RingGrid; edges=nothing)
    N, n, ni = g.N, n_variables(m), length(m.inputs)
    off = n * N
    ins = InputOnRing[]
    for j in 1:ni
        tfs = [input_transfers(m, p, k)[j] for k in g.kcol]
        if tfs[1] isa Number
            push!(
                ins,
                InputOnRing(0, Float64.(tfs), zeros(0, 0, N), Float64[], zeros(0, N), off),
            )
        else
            A1, b, _ = realize(tfs[1]...)
            nz = size(A1, 1)
            A, cv = zeros(nz, nz, N), zeros(nz, N)
            for c in 1:N
                Ac, bc, cc = realize(tfs[c]...)
                A[:, :, c] .= Ac
                cv[:, c] .= cc
            end
            push!(ins, InputOnRing(nz, zeros(N), A, b, cv, off))
            off += nz * N
        end
    end
    D = Float64.(diffusion_coefficients(m, p))
    nb = max(ni, 1)
    τs = delay_values(m, p)
    return FieldRHS(
        m,
        p,
        g,
        ins,
        D,
        off,
        zeros(N, nb),
        zeros(N, nb),
        zeros(N, nb),
        zeros(N, nb),
        zeros(n),
        zeros(n),
        zeros(nb),
        zeros(nb),
        zeros(N),
        zeros(N),
        τs,
        zeros(n * length(τs)),
        edges,
    )
end

# ODE form (no discrete delays)
(F::FieldRHS)(du, y, _, t) = field_eval!(du, y, nothing, F)

# DDE form: h is the history of the solution
function (F::FieldRHS)(du, y, h, _, t)
    nN = n_variables(F.model) * F.g.N
    lagged = [τ == 0 ? y[1:nN] : h(F.p, t - τ; idxs=1:nN) for τ in F.τs]
    return field_eval!(du, y, lagged, F)
end

function _lagged_local!(F::FieldRHS, lagged, x)
    isnothing(lagged) && return nothing
    n, N = n_variables(F.model), F.g.N
    @inbounds for (j, Y) in enumerate(lagged), i in 1:n
        F.lagloc[(j - 1) * n + i] = Y[(i - 1) * N + x]
    end
end

"""
    field_eval!(du, y, lagged, F)

Right-hand side of the field model on the ring; `lagged[j]` is the grid
state a delay τⱼ ago (`nothing` for a model without discrete delays).
"""
function field_eval!(du, y, lagged, F::FieldRHS)
    m, p, g = F.model, F.p, F.g
    dl = m.delays
    N, n = g.N, n_variables(m)
    # sources on the grid, then per Fourier column
    if !isempty(F.inputs)
        @inbounds for x in 1:N
            for i in 1:n
                F.uloc[i] = y[(i - 1) * N + x]
            end
            if isnothing(dl)
                m.source_iip(F.sloc, F.uloc, p)
            else
                _lagged_local!(F, lagged, x)
                dl.source_iip(F.sloc, F.uloc, F.lagloc, p)
            end
            for j in eachindex(F.inputs)
                F.src[x, j] = F.sloc[j]
            end
        end
        mul!(F.shat, g.T, F.src)
        @inbounds for (j, inp) in enumerate(F.inputs)
            nz = inp.nz
            for c in 1:N
                s = F.shat[c, j]
                if nz == 0
                    F.psihat[c, j] = inp.W[c] * s
                else
                    base = inp.zoff + (c - 1) * nz
                    acc = 0.0
                    for r in 1:nz
                        d = 0.0
                        for q in 1:nz
                            d += inp.A[r, q, c] * y[base + q]
                        end
                        du[base + r] = d + inp.b[r] * s
                        acc += inp.cv[r, c] * y[base + r]
                    end
                    F.psihat[c, j] = acc
                end
            end
        end
        mul!(F.psi, g.S, F.psihat)
    end
    # local dynamics at each grid point
    @inbounds for x in 1:N
        for i in 1:n
            F.uloc[i] = y[(i - 1) * N + x]
        end
        for j in eachindex(F.inputs)
            F.ψloc[j] = F.psi[x, j]
        end
        if isnothing(dl)
            m.local_rhs_iip(F.duloc, F.uloc, F.ψloc, p)
        else
            _lagged_local!(F, lagged, x)
            dl.local_rhs_iip(F.duloc, F.uloc, F.lagloc, F.ψloc, p)
        end
        for i in 1:n
            du[(i - 1) * N + x] = F.duloc[i]
        end
    end
    # diffusion, spectrally
    for i in 1:n
        iszero(F.D[i]) && continue
        rng = ((i - 1) * N + 1):(i * N)
        mul!(F.tmp, g.T, view(y, rng))
        F.tmp .*= g.kcol .^ 2
        mul!(F.tmp2, g.S, F.tmp)
        @views du[rng] .-= F.D[i] .* F.tmp2
    end
    absorb!(du, y, F.edges)
    return du
end

"""
    equilibrate_delays!(y, F)

Set the delay states of every input to their equilibrium for the current
fields in `y`, so a simulation starts without an artificial transient.
"""
function equilibrate_delays!(y, F::FieldRHS)
    any(inp -> inp.nz > 0, F.inputs) || return y
    m, N, n = F.model, F.g.N, n_variables(F.model)
    src = zeros(N, length(F.inputs))
    for x in 1:N
        src[x, :] .= m.source_oop([y[(i - 1) * N + x] for i in 1:n], F.p)
    end
    shat = F.g.T * src
    for (j, inp) in enumerate(F.inputs), c in 1:N
        inp.nz == 0 && continue
        z = -(inp.A[:, :, c] \ (inp.b .* shat[c, j]))
        y[(inp.zoff + (c - 1) * inp.nz + 1):(inp.zoff + c * inp.nz)] .= z
    end
    return y
end

"Full field state for the homogeneous steady state `u`."
function homogeneous_field_state(F::FieldRHS, u)
    N = F.g.N
    y = zeros(F.len)
    for i in eachindex(u)
        y[((i - 1) * N + 1):(i * N)] .= u[i]
    end
    return equilibrate_delays!(y, F)
end

"""
    add_field_mode!(y, F, v, j, a)

Add `a·Re(v e^{i k_j x})` to the field state `y`, where `v` is an
eigenvector of [`field_matrix`](@ref) at k_j = 2πj/L. This is the initial
condition that excites exactly that linear mode.
"""
function add_field_mode!(y, F::FieldRHS, v, j, a)
    g, N, n = F.g, F.g.N, n_variables(F.model)
    cc, sc = mode_columns(g, j)
    shape_c = g.S[:, cc]
    shape_s = sc == 0 ? zeros(N) : g.S[:, sc]
    for i in 1:n
        y[((i - 1) * N + 1):(i * N)] .+=
            a .* (real(v[i]) .* shape_c .- imag(v[i]) .* shape_s)
    end
    off = n
    for inp in F.inputs
        for r in 1:inp.nz
            y[inp.zoff + (cc - 1) * inp.nz + r] += a * real(v[off + r])
            if sc != 0
                y[inp.zoff + (sc - 1) * inp.nz + r] -= a * imag(v[off + r])
            end
        end
        off += inp.nz
    end
    return y
end

"Settings that `[simulate_field]` accepts."
const FIELD_SIM_KEYS = (
    "which_state",
    "t_end",
    "save_every",
    "save_from",
    "n_x",
    "domain_length",
    "n_wavelengths",
    "k",
    "perturb",
    "amplitude",
    "seed",
    "start",
    "patch_state",
    "patch_width",
    "boundary",
    "edge_width",
    "noise_length",
    "independent_noise",
    "set",
    "sets_file",
    "t_plot",
    "gif",
    "gif_frames",
    "gif_fps",
    "show",
    "directions",
    "reltol",
    "delays",
)   # the last three: sheets only

"""
    field_sim_settings(cfg)

`[simulate_field]` settings, with `which_state` falling back to `[simulate]`
and `domain_length` to `[field]`. An unknown setting is an error, so a typo
(or a setting this version does not have) is not silently ignored.
"""
function field_sim_settings(cfg)
    bad = setdiff(keys(_section(cfg, "simulate_field")), FIELD_SIM_KEYS)
    isempty(bad) || error(
        "Unknown [simulate_field] setting(s): $(join(sort(collect(bad)), ", ")). Known: $(join(FIELD_SIM_KEYS, ", "))",
    )
    sc = merge(
        Dict{String,Any}("which_state" => get(_section(cfg, "simulate"), "which_state", 1)),
        _section(cfg, "simulate_field"),
    )
    fL = Float64(get(_section(cfg, "field"), "domain_length", 0.0))
    if fL > 0 && !haskey(sc, "domain_length")
        sc["domain_length"] = fL
    end
    return sc
end

"""
    choose_ring(u, m, p, fs, sc)

Ring length L, grid size N and target mode number j for a field simulation.
`k = "critical"` targets the fastest-growing mode; a number targets the
nearest ring mode. If `domain_length` is 0, L fits `n_wavelengths` of the
target wavenumber exactly (k = 0: `n_wavelengths` × 2π × the largest scale).
`n_x = "auto"` chooses N by [`automatic_ring_points`](@ref); a number less
than half of that gives a warning. Returns `(L, N, j)`.
"""
function choose_ring(u, m::Model, p, fs::FieldSettings, sc)
    nx = get(sc, "n_x", "auto")
    ktarget = get(sc, "k", "critical")
    nw = Float64(get(sc, "n_wavelengths", 6))
    L = Float64(get(sc, "domain_length", 0.0))
    σ = _scales(m, p)
    growth = real.(dispersion(u, m, p, fs))
    kc = ktarget isa Number ? Float64(ktarget) : fs.ks[argmax(growth)]
    if !(L > 0)
        L = kc > 0 ? nw * 2π / kc : nw * 2π * maximum(σ)
    end
    automatic = automatic_ring_points(m, p, fs, growth, kc, L)
    N = nx isa Number ? Int(nx) : automatic
    2N < automatic &&
        @warn "n_x = $N is coarse for this pattern: the automatic grid (leave n_x out, or n_x = \"auto\") has $automatic points"
    jmax = N ÷ 2 - 1
    if ktarget isa Number
        j = clamp(round(Int, ktarget * L / 2π), 0, jmax)
    else
        ks = [2π * i / L for i in 0:jmax]
        j = argmax(real.(dispersion(u, m, p, FieldSettings(ks)))) - 1
    end
    return L, N, j
end

"The homogeneous steady state a field simulation starts from: `which_state` of `sc`."
function choose_homogeneous_state(
    m::Model, p, fs::FieldSettings, sc; steady=SteadyStateSettings(), verbose=true
)
    states = find_steady_states(m, p; settings=steady)
    isempty(states) && error("No homogeneous steady state for these parameters")
    probes = [field_probe(u, m, p, fs) for u in states]
    verbose && describe_states(m, states, probes)
    i = pick_state(states, probes, get(sc, "which_state", 1))
    verbose && println("Using steady state $i")
    return states[i]
end

"""
    starting_state(m, u, start)

The uniform state a field simulation starts from: the steady state `u` with
the values of the variables named by `start` replaced. `start` is the
`simulate_field.start` setting: `"A=0"`, `"A=0,K=2"`, or a table
`{A = 0, K = 2}`. Without it, `u` itself.
"""
function starting_state(m::Model, u, start)
    pairs = if start isa AbstractDict
        collect(start)
    else
        [split(s, '='; limit=2) for s in split(String(start), ','; keepempty=false)]
    end
    isempty(pairs) && return u
    w = collect(Float64, u)
    for pair in pairs
        length(pair) == 2 || error(
            "simulate_field.start should look like \"A=0\" or \"A=0,K=2\" (variable=value), got \"$start\"",
        )
        name, value = Symbol(strip(String(pair[1]))), pair[2]
        x = value isa Real ? Float64(value) : tryparse(Float64, value)
        isnothing(x) && error("simulate_field.start: '$value' is not a number (for $name)")
        i = findfirst(v -> v.name == name, m.variables)
        isnothing(i) && error(
            "simulate_field.start: '$name' is not a variable of model \"$(m.name)\" ($(join((v.name for v in m.variables), ", ")))",
        )
        m.variables[i].positive &&
            x <= 0 &&
            error("simulate_field.start: $name must be above 0")
        w[i] = x
    end
    return w
end

# What is printed about a start away from the steady state
function describe_start(sc)
    start = get(sc, "start", "")
    isempty(start) && return nothing
    text = start isa AbstractDict ? join(("$k=$v" for (k, v) in start), ", ") : start
    return println(
        "Starting values: $text; the other variables start at the steady state (which the prediction above is for)",
    )
end

"""
    patch_state(m, p, fs, sc, u; steady = SteadyStateSettings())

The steady state that the middle part of the domain starts in: the
`patch_state` setting, chosen like `which_state` (a number, `"stable"`,
`"unstable"`, `"lowest"` or `"highest"`). `nothing` without the setting. It
has to differ from `u`, the state of the rest of the domain.
"""
function patch_state(m::Model, p, fs::FieldSettings, sc, u; steady=SteadyStateSettings())
    which = get(sc, "patch_state", "")
    which == "" && return nothing
    width = patch_width(sc)
    0 < width < 1 || error(
        "simulate_field.patch_width is a fraction of the domain, above 0 and below 1, got $width",
    )
    states = find_steady_states(m, p; settings=steady)
    isempty(states) && error("No homogeneous steady state for these parameters")
    which isa Real &&
        !(1 <= which <= length(states)) &&
        error(
            "simulate_field.patch_state = $which, but there are $(length(states)) steady states",
        )
    probes = if which in ("stable", "unstable")
        [field_probe(s, m, p, fs) for s in states]
    else
        states
    end
    s = states[pick_state(states, probes, which)]
    isapprox(s, u; rtol=1e-6) && error(
        "simulate_field.patch_state is the steady state that the rest of the domain starts in; choose another one, or another which_state",
    )
    return s
end

patch_width(sc) = Float64(get(sc, "patch_width", 0.2))

# Put the points of `inside` (a Bool for each grid point) in the state `s`
function set_patch!(y, F, inside, s)
    N = F.g.N
    for i in eachindex(s)
        view(y, ((i - 1) * N + 1):(i * N))[inside] .= s[i]
    end
    return equilibrate_delays!(y, F)
end

# What is printed about a part of the domain that starts in another state
function describe_patch(m::Model, sc, s, shape)
    isnothing(s) && return nothing
    values = join(
        (@sprintf("%s = %.4g", r, s[variable_index(m, r)]) for r in recorded_variables(m)),
        ", ",
    )
    @printf(
        "The middle %s starts in another steady state: %s\n",
        replace(shape, "WIDTH" => @sprintf("%.3g", patch_width(sc))),
        values
    )
end

"""
The `noise_length` of a `[simulate_field]` section: 0 (the default) gives every grid point
its own random number.
"""
function noise_length(sc)
    len = Float64(get(sc, "noise_length", 0.0))
    len >= 0 || error("simulate_field.noise_length must be 0 or a length, got $len")
    return len
end

"""
    random_shapes(sc, seed, dims, L, n)

The shapes of `perturb = "random"` for `n` variables ([`random_shape`](@ref)): the same for
all of them, or with `independent_noise = true` a new one for each.
"""
function random_shapes(sc, seed, dims, L, n)
    rng, len = Random.MersenneTwister(seed), noise_length(sc)
    first_shape = random_shape(rng, dims, L, len)
    get(sc, "independent_noise", false) || return fill(first_shape, n)
    return [first_shape, (random_shape(rng, dims, L, len) for _ in 2:n)...]
end

"""
    random_shape(rng, dims, L, len)

Random numbers with standard deviation 1 on a periodic grid with `dims` points and
sides of length `L`: the shape of the starting noise. With `len > 0` they are smoothed by a
Gaussian of that width, so points closer than about `len` start alike, and scaled back to
standard deviation 1.
"""
function random_shape(rng, dims, L, len)
    noise = randn(rng, dims...)
    len > 0 || return vec(noise)
    wavenumber(n) = 2π / L .* [min(i, n - i) for i in 0:(n - 1)]
    damp(k) = exp(-(k * len)^2 / 2)
    filter = if length(dims) == 1
        damp.(wavenumber(dims[1]))
    else
        damp.(wavenumber(dims[1])) .* damp.(wavenumber(dims[2]))'
    end
    smooth = vec(real(FFTW.ifft(FFTW.fft(noise) .* filter)))
    smooth .-= sum(smooth) / length(smooth)
    spread = sqrt(sum(abs2, smooth) / length(smooth))
    spread > 1e-6 ||
        error("simulate_field.noise_length = $len is too long for a domain of length $L")
    return smooth ./ spread
end

"The line about the perturbation printed before a run."
function describe_perturbation(kind, a, sc)
    return "Perturbation: $kind, amplitude $a" *
           (
               if kind == "random" && get(sc, "independent_noise", false)
                   ", independent for each variable"
               else
                   ""
               end
           ) *
           (
               if kind == "random" && noise_length(sc) > 0
                   ", smooth over a length of $(noise_length(sc))"
               else
                   ""
               end
           )
end

"""
    simulate_field(m, p, fs, sc; state = nothing, steady = SteadyStateSettings())

Simulate the field model on a ring (or on a sheet if `field.dimension = 2`:
[`simulate_sheet`](@ref)). Chooses the homogeneous steady state
(`state`, else `which_state`), the ring and target mode
([`choose_ring`](@ref)), perturbs according to `perturb`:
`"eigenvector"` (default; the exact linear mode at the target k),
`"cos"`, `"random"` ([`random_shapes`](@ref)) or `"none"`, with size `amplitude`, after
setting the variables named by `start` ([`starting_state`](@ref)) and putting the middle
`patch_width` of the ring in another steady state if `patch_state` is given
([`patch_state`](@ref)). With `boundary = "absorbing"` the ring becomes a line whose ends
let activity leave ([`absorbing_edges`](@ref)); the strips outside the ends are simulated
but not returned. Integrates to `t_end`, saving every `save_every` from `save_from` (default
0). Returns a NamedTuple with the solution `sol`, grid `g`, steady state `u`, target mode
`j`, `k`, predicted eigenvalue `λ` and more. `verbose = false` prints nothing, not even the
progress bar (for sampling many runs). `monitor`: see [`simulate_sheet`](@ref).
"""
function simulate_field(
    m::Model,
    p,
    fs::FieldSettings,
    sc;
    state=nothing,
    steady=SteadyStateSettings(),
    verbose=true,
    monitor=nothing,
)
    field_dimension(m) == 2 &&
        return simulate_sheet(m, p, fs, sc; state, steady, verbose, monitor)
    isnothing(monitor) || error("monitor is for sheets (field.dimension = 2) only")
    u = isnothing(state) ? choose_homogeneous_state(m, p, fs, sc; steady, verbose) : state
    n = n_variables(m)
    L, N, j = choose_ring(u, m, p, fs, sc)
    g = RingGrid(L, N)
    edges = absorbing_edges(u, m, p, sc, L, N)
    # the grid that is simulated
    G = isnothing(edges) ? g : RingGrid(enlarged(edges, L, N)...)
    F = field_rhs(m, p, G; edges)
    k = 2π * j / L
    λ, v = field_mode(u, m, p, k)
    kind, a, seed = perturb_settings(sc)
    patch = patch_state(m, p, fs, sc, u; steady)
    if verbose
        println(describe_grid(isnothing(edges) ? "ring" : "line", m, p, sc, L, N, k))
        @printf("Target mode %d, k = %.4g (wavelength %.4g)\n", j, k, k > 0 ? 2π / k : Inf)
        @printf("Predicted at this k: λ = %.5g %+.5gi\n", real(λ), imag(λ))
        describe_start(sc)
        describe_patch(
            m, sc, patch, isnothing(edges) ? "WIDTH of the ring" : "WIDTH of the line"
        )
        describe_edges(edges, "")
        println(describe_perturbation(kind, a, sc))
    end
    x = domain_positions(edges, G)
    u_start = starting_state(m, u, get(sc, "start", ""))
    y0 = homogeneous_field_state(F, u_start)
    isnothing(patch) ||
        set_patch!(y0, F, abs.(x .- L / 2) .< patch_width(sc) * L / 2, patch)
    yss = copy(y0)
    add_mode!(y, w) =
        if isnothing(edges)
            add_field_mode!(y, F, w, j, a)
        else
            add_open_mode!(y, F, edges, x, w, k, a)
        end
    if kind == "eigenvector"
        add_mode!(y0, v)
    elseif kind in ("cos", "random")
        shapes = if kind == "cos"
            fill(g.S[:, mode_columns(g, j)[1]], n)
        else
            random_shapes(sc, seed, (N,), L, n)
        end
        for i in 1:n
            y0[((i - 1) * G.N + 1):(i * G.N)] .*= 1 .+ a .* in_strips(edges, shapes[i])
        end
        equilibrate_delays!(y0, F)
    elseif kind != "none"
        error(
            "simulate_field.perturb must be \"eigenvector\", \"cos\", \"random\" or \"none\", got \"$kind\"",
        )
    end
    for (i, var) in enumerate(m.variables)
        var.positive && (
            y0[((i - 1) * G.N + 1):(i * G.N)] .= max.(
                y0[((i - 1) * G.N + 1):(i * G.N)], 1e-12
            )
        )
    end
    t_end = Float64(get(sc, "t_end", 500.0))
    dt_save = Float64(get(sc, "save_every", 0.5))
    t_from = clamp(Float64(get(sc, "save_from", 0.0)), 0.0, t_end)
    saveat = t_from > 0 ? collect(range(t_from, t_end; step=dt_save)) : dt_save
    save_idxs = domain_indices(edges, 1:n, G.N)
    sol = with_progress("t =", t_end; shown=verbose) do bar
        callback = progress_callback(bar)
        if !has_delays(m)
            prob = ODE.ODEProblem(F, y0, (0.0, t_end))
            return ODE.solve(
                prob, ODE.Tsit5(); saveat, save_idxs, callback, abstol=1e-9, reltol=1e-7
            )
        end
        # history: the starting state, plus the exact linear mode a·Re(v e^{λt})
        # when kicked along the eigenvector (so the mode grows from t = 0)
        hist(t) = kind == "eigenvector" ? add_mode!(copy(yss), v .* exp(λ * t)) : yss
        h(q, t; idxs=nothing) = isnothing(idxs) ? hist(t) : hist(t)[idxs]
        prob = DDE.DDEProblem(F, y0, h, (0.0, t_end); constant_lags=filter(>(0), F.τs))
        return DDE.solve(
            prob,
            DDE.MethodOfSteps(ODE.Tsit5());
            saveat,
            save_idxs,
            callback,
            abstol=1e-9,
            reltol=1e-7,
        )
    end
    return (;
        model=m,
        sol=add_quantities(m, sol, F.p, N),
        g,
        u,
        j,
        k,
        λ,
        kind,
        amplitude=a,
        F,
        boundary=boundary_name(edges),
    )
end

"""
    shown_variables(m, show)

The variables and quantities ([`Quantity`](@ref)) named by a `show` setting, a
list (`["u", "v"]`) or a string (`"u"` or `"u,v"`), as Symbols. Any other name
is an error.
"""
function shown_variables(m::Model, show)
    vars = unique(Symbol.(strip.(
        if show isa AbstractVector
            String.(show)
        else
            split(String(show), ','; keepempty=false)
        end,
    )))
    names = Symbol[[v.name for v in m.variables]; [q.name for q in m.quantities]]
    for v in vars
        v in names || error(
            "show: '$v' is not a variable or quantity of model \"$(m.name)\" ($(join(names, ", ")))",
        )
    end
    return vars
end

"""
    field_index(m, name)

Position of a variable, or of a recorded [`Quantity`](@ref), in the state of a
ring simulation: the quantities in `m.record` follow the variables.
"""
function field_index(m::Model, name)
    isnothing(find_quantity(m, name)) && return variable_index(m, name)
    i = findfirst(==(Symbol(name)), setdiff(m.record, recorded_variables(m)))
    isnothing(i) && error(
        "$name was not saved: simulate again with show = \"$name\" (forca sim … --show $name)",
    )
    return n_variables(m) + i
end

# The values of a quantity at the grid points, from the n columns `U` of variables there
quantity_values(f, U, p) = [Float64(f(view(U, i, :), p)) for i in axes(U, 1)]

# A ring solution with the quantities in m.record appended to every saved state
function add_quantities(m::Model, sol, p, N)
    names = setdiff(m.record, recorded_variables(m))
    isempty(names) && return sol
    fs = [quantity_function(m, find_quantity(m, q)) for q in names]
    n = n_variables(m)
    return (;
        t=sol.t,
        u=[
            reduce(
                vcat, [quantity_values(f, reshape(y, N, n), p) for f in fs]; init=collect(y)
            ) for y in sol.u
        ],
        retcode=sol.retcode,
    )
end

# The plot settings of `[simulate_field]`, as keywords of `save_field_run` and
# `plot_field_run`. Variables in `show` that the model does not record are
# added to its record variables, so that they are saved too; the first one,
# by which a run is classified, stays the same.
function field_plot_options!(m::Model, sc)
    show = shown_variables(m, get(sc, "show", String[]))
    append!(m.record, setdiff(show, m.record))
    return (;
        t_plot=Float64(get(sc, "t_plot", Inf)),
        gif=Bool(get(sc, "gif", false)),
        gif_frames=Int(get(sc, "gif_frames", 150)),
        gif_fps=Int(get(sc, "gif_fps", 15)),
        show,
    )
end

# The variables to draw: those asked for, else the first two that the model records
plotted_variables(m::Model, show) = isempty(show) ? m.record[1:min(2, end)] : show

# Delete the files of variables that an earlier run in `dir` saved and this one does not
function remove_stale_variables(dir, m::Model, file_names)
    for v in [m.variables; m.quantities], name in file_names(v.name)
        v.name in m.record || rm(joinpath(dir, name); force=true)
    end
end

_grid_field(res, y, var) = view(y, ((var - 1) * res.g.N + 1):(var * res.g.N))

"""
    measured_growth(res)

Growth rate of the target mode measured from a field simulation (log
amplitude of that mode in the first record variable, fitted over the linear
phase), for comparison with the predicted Re λ. NaN if there are too few points.
"""
function measured_growth(res)
    g, N = res.g, res.g.N
    r = variable_index(res.model, res.model.record[1])
    t = res.sol.t
    if res.j == 0
        d = [abs(sum(_grid_field(res, y, r)) / N - res.u[r]) for y in res.sol.u]
        pk = [
            i for i in 2:(length(d) - 1) if d[i] >= d[i - 1] && d[i] >= d[i + 1] && d[i] > 0
        ]
        if abs(imag(res.λ)) < 1e-9
            pk = collect(eachindex(d))[d .> 0]
        end
        amp, tt = d[pk], t[pk]
    else
        cc, sc = mode_columns(g, res.j)
        amp = [
            begin
                ch = g.T * _grid_field(res, y, r)
                hypot(ch[cc], ch[sc])
            end for y in res.sol.u
        ]
        tt = t
    end
    (isempty(amp) || amp[1] <= 0) && return NaN
    # the linear phase: from the start until the mode first grows 20-fold
    last_lin = something(findfirst(a -> !(0 < a < 20amp[1]), amp), length(amp) + 1) - 1
    idx = [i for i in 1:last_lin if tt[i] <= t[end] / 2]
    length(idx) < 5 && return NaN
    x, ly = tt[idx], log.(amp[idx])
    xm, lm = sum(x) / length(x), sum(ly) / length(ly)
    return sum((x .- xm) .* (ly .- lm)) / sum((x .- xm) .^ 2)
end

"""
    classify_field_run(res)

What the end of a field simulation looks like: `(label, k_dom)` with label
"decayed to homogeneous steady state", "still near onset: raise t_end",
"new homogeneous steady state", "bulk oscillation", "static pattern", "pattern with bulk
oscillation" (the shape stands still, but the mean or the size of the pattern oscillates) or
"waves", and the dominant wavenumber of the final profile.
"""
function classify_field_run(res)
    g, N = res.g, res.g.N
    r = variable_index(res.model, res.model.record[1])
    ys = res.sol.u
    nt = length(ys)
    w = max(1, nt - max(2, nt ÷ 5)):nt
    fin = collect(_grid_field(res, ys[end], r))
    μ = sum(fin) / N
    spread = maximum(fin) - minimum(fin)
    ch = g.T * fin
    pw = [
        i == 0 ? 0.0 : hypot(ch[mode_columns(g, i)[1]], ch[mode_columns(g, i)[2]]) for
        i in 0:(N ÷ 2 - 1)
    ]
    kdom = 2π * (argmax(pw) - 1) / g.L
    means = [sum(_grid_field(res, y, r)) / N for y in ys[w]]
    tvar = maximum(means) - minimum(means)
    x0 = _grid_field(res, ys[1], r)
    s0 = max(maximum(x0) - minimum(x0), abs(sum(x0) / N - res.u[r]), 1e-300)
    tol = 1e-8 * (1 + abs(μ))
    dev = max(spread, abs(μ - res.u[r]), tvar)
    # a start as large as a pattern says nothing about growth: such a run decayed if it is
    # still shrinking or almost gone
    large = s0 > 0.1 * (1 + abs(res.u[r]))
    first_dev = (
        y=_grid_field(res, ys[w[1]], r);
        max(maximum(y) - minimum(y), abs(sum(y) / N - res.u[r]))
    )
    dev < max(tol, large ? max(1e-3 * s0, 0.7first_dev) : 0.5s0) &&
        return ("decayed to homogeneous steady state", 0.0)
    kdom = spread > 1e-3 * max(dev, tol) ? kdom : 0.0
    !large && dev < 20s0 && return ("still near onset: raise t_end", kdom)
    spread < 1e-3 * dev && return (
        tvar < 1e-3 * dev ? "new homogeneous steady state" : "bulk oscillation", 0.0
    )
    # static if the shape of the pattern (mean removed, normalised) does not
    # change over the window; a fixed shape still growing or saturating counts
    shape(y) = (
        x=collect(_grid_field(res, y, r));
        x .-= sum(x) / N;
        x ./ max(sqrt(sum(abs2, x)), 1e-300)
    )
    sfin = shape(ys[end])
    change = maximum(sqrt(sum(abs2, shape(y) .- sfin)) for y in ys[w])
    change < 0.1 || return ("waves", kdom)
    # the shape leaves out the mean and the size, which can oscillate by themselves
    sizes = [(y=_grid_field(res, y, r); maximum(y) - minimum(y)) for y in ys[w]]
    beats(x) =
        maximum(x) - minimum(x) > 0.05 * spread &&
        !isnan(oscillation_frequency(res.sol.t[w], x))
    label =
        beats(means) || beats(sizes) ? "pattern with bulk oscillation" : "static pattern"
    return (label, kdom)
end

"""
    unresolved_power(res)

Share of the pattern's power above half the largest wavenumber of the grid
(large: raise n_x), in the first record variable at the end of the run.
"""
function unresolved_power(res)
    power =
        (
            res.g.T * _grid_field(
                res, res.sol.u[end], variable_index(res.model, res.model.record[1])
            )
        ) .^ 2
    total = sum(view(power, 2:res.g.N))        # without the mean
    return total == 0 ? 0.0 : sum(power[res.g.kcol .> π * res.g.N / res.g.L / 2]) / total
end

"""
    save_field_run(res, dir; title = "")

Save a field simulation: spacetime.csv (first row x, then t followed by the
first record variable on the grid), summary.txt and, with Plots loaded,
spacetime.png; with `gif = true` also spacetime.gif, an animation along the
ring (`gif_frames` frames at `gif_fps` frames a second). `show` lists the
variables to draw (default: the first two record variables). Returns the summary NamedTuple.
"""
function save_field_run(
    res, dir; title="", t_plot=Inf, gif=false, gif_frames=150, gif_fps=15, show=Symbol[]
)
    g = res.g
    r = variable_index(res.model, res.model.record[1])
    growth = measured_growth(res)
    label, kdom = classify_field_run(res)
    @printf(
        "Measured growth of the target mode: %s (predicted %.4g)\n",
        isnan(growth) ? "n/a" : @sprintf("%.4g", growth),
        real(res.λ)
    )
    @printf(
        "End state: %s%s\n", label, kdom > 0 ? @sprintf(", dominant k = %.4g", kdom) : ""
    )
    label in ("static pattern", "pattern with bulk oscillation", "waves") &&
        warn_unresolved(unresolved_power(res))
    remove_stale_variables(dir, res.model, v -> ("spacetime_$v.csv",))
    for (j, var) in enumerate(res.model.record)
        vi = field_index(res.model, var)
        open(joinpath(dir, j == 1 ? "spacetime.csv" : "spacetime_$(var).csv"), "w") do io
            println(io, "t\\x,", join((@sprintf("%.6g", x) for x in g.x), ","))
            for (i, ti) in enumerate(res.sol.t)
                println(
                    io,
                    @sprintf("%.6g", ti),
                    ",",
                    join(
                        (@sprintf("%.8g", v) for v in _grid_field(res, res.sol.u[i], vi)),
                        ",",
                    ),
                )
            end
        end
    end
    summary = (;
        label,
        k_dom=kdom,
        k_target=res.k,
        lambda_re=real(res.λ),
        lambda_im=imag(res.λ),
        growth_measured=growth,
        L=g.L,
        N=g.N,
        boundary=res.boundary,
        perturb=res.kind,
        amplitude=res.amplitude,
    )
    open(joinpath(dir, "summary.txt"), "w") do io
        for (key, val) in pairs(summary)
            println(io, key, " = ", val)
        end
    end
    plot_field_run(res, dir; title, t_plot, gif, gif_frames, gif_fps, show)
    return summary
end

"""
    last_window(res, t_plot)

`res` with its solution cut to the last `t_plot` time units (all of it if
`t_plot` is Inf or longer than the run).
"""
function last_window(res, t_plot)
    t = res.sol.t
    (isempty(t) || !isfinite(t_plot) || t_plot >= t[end] - t[1]) && return res
    idx = findall(>=(t[end] - t_plot), t)
    return merge(res, (; sol=(; t=t[idx], u=res.sol.u[idx], retcode=res.sol.retcode)))
end

"""
    plot_field_run(res, dir; title = "", t_plot = Inf, gif = false, gif_frames = 150, gif_fps = 15, show = Symbol[])

Draw spacetime.png (and with `gif = true` spacetime.gif) in `dir` from the
last `t_plot` time units of field simulation `res`. `show` lists the
variables to draw (default: the first two record variables). Needs Plots.
"""
function plot_field_run(
    res, dir; title="", t_plot=Inf, gif=false, gif_frames=150, gif_fps=15, show=Symbol[]
)
    w = last_window(res, t_plot)
    vars = plotted_variables(res.model, show)
    out = save_plot(:spacetime, (; res=w, title, vars), joinpath(dir, "spacetime.png"))
    isnothing(out) && return nothing
    if gif
        file = save_plot(
            :spacetime_gif,
            (; res=w, title, vars, frames=gif_frames, fps=gif_fps),
            joinpath(dir, "spacetime.gif"),
        )
        isnothing(file) || println("Animation: ", file)
    end
    return out
end

"""
    read_field_run(cfg, dir)

A field simulation saved by [`save_field_run`](@ref) in `dir`, read back
from its spacetime CSV files and summary.txt, enough to plot it again.
"""
function read_field_run(cfg, dir)
    m = cfg["_model"]
    field_dimension(m) == 2 && return read_sheet_run(cfg, dir)
    isfile(joinpath(dir, "spacetime.csv")) || error(
        "No saved field simulation in $dir: run make sim MODE=field first (same PARAMS and SET)",
    )
    summ = Dict(
        strip(a) => strip(b) for (a, b) in (
            split(l, '='; limit=2) for
            l in eachline(joinpath(dir, "summary.txt")) if occursin('=', l)
        )
    )
    g = RingGrid(parse(Float64, summ["L"]), parse(Int, summ["N"]))
    N, n = g.N, n_variables(m) + length(m.record) - length(recorded_variables(m))
    cols = Dict{Int,Matrix{Float64}}()
    t = Float64[]
    for (j, var) in enumerate(m.record)
        f = joinpath(dir, j == 1 ? "spacetime.csv" : "spacetime_$(var).csv")
        isfile(f) || error(
            "$var was not saved in $dir: simulate again with show = \"$var\" (forca sim … --show $var)",
        )
        rows = [parse.(Float64, split(l, ',')) for l in Iterators.drop(eachline(f), 1)]
        t = first.(rows)
        cols[field_index(m, var)] = reduce(hcat, [r[2:end] for r in rows])
    end
    us = [
        begin
            y = zeros(n * N)
            for (vi, X) in cols
                y[((vi - 1) * N + 1):(vi * N)] .= X[:, c]
            end
            y
        end for c in eachindex(t)
    ]
    return (;
        model=m,
        g,
        sol=(; t, u=us, retcode=:Success),
        boundary=get(summ, "boundary", "periodic"),
    )
end

"""
    run_field_replot(cfg)

`make sim MODE=replot`: redraw spacetime.png (and spacetime.gif with
`simulate_field.gif = true`) of the last `make sim MODE=field` with the same
PARAMS and SET, from its saved CSV files, without simulating again. Use
`simulate_field.t_plot` to show only the last stretch of the run and
`simulate_field.show` to choose the variables drawn.
"""
function run_field_replot(cfg)
    sc = field_sim_settings(cfg)
    options = field_plot_options!(cfg["_model"], sc)
    dir = results_dir(cfg, "simulate_field")
    res = read_field_run(cfg, dir)
    spec = get(sc, "set", "")
    out = plot_field_run(res, dir; title=isempty(spec) ? "" : "set $spec", options...)
    if isnothing(out)
        println("Nothing drawn (Plots is not installed, or see the warning above)")
    else
        println("Saved plots in ", dir)
    end
    return out
end

"""
    find_regime_sets(cfg)

The sets_by_regime.toml files written for this parameter file by `make
explore MODE=sample` or `MODE=simulate`, newest first: results/<name>*/
sample/ and sim_sample/ (any overrides).
"""
function find_regime_sets(cfg)
    base = splitext(basename(cfg["_source"]))[1]
    root = cfg["_results_root"]
    isdir(root) || return String[]
    files = String[]
    for d in readdir(root), kind in ("sample", "sim_sample")
        (d == base || startswith(d, base * "__")) || continue
        f = joinpath(root, d, kind, "sets_by_regime.toml")
        isfile(f) && push!(files, f)
    end
    return sort(files; by=mtime, rev=true)
end

"""
    pick_regime_set(cfg, spec)

Parameter values of set `spec` = "label:number" (e.g. "turing_hopf:3",
numbered from 1 in file order) from `simulate_field.sets_file`, or else the
newest sets_by_regime.toml of this parameter file ([`find_regime_sets`](@ref)).
Returns `(values, label, number, file)`.
"""
function pick_regime_set(cfg, spec)
    parts = split(String(spec), ':')
    length(parts) == 2 || error(
        "simulate_field.set should look like \"turing_hopf:3\" (label:number), got \"$spec\"",
    )
    label, num = String(parts[1]), parse(Int, parts[2])
    file = String(get(_section(cfg, "simulate_field"), "sets_file", ""))
    if isempty(file)
        found = find_regime_sets(cfg)
        isempty(found) && error(
            "No sets_by_regime.toml for this parameter file under $(cfg["_results_root"]): " *
            "run make explore MODE=sample first, or give simulate_field.sets_file=path",
        )
        file = first(found)
    end
    groups = load_regime_sets(file)
    haskey(groups, label) || error(
        "No \"$label\" sets in $file. Labels there: $(join(sort(collect(keys(groups))), ", "))",
    )
    sets = groups[label]
    1 <= num <= length(sets) ||
        error("$file has $(length(sets)) \"$label\" set(s); asked for number $num")
    return sets[num], label, num, file
end

"""
    labelled_state(m, p, fs, label; steady)

The homogeneous steady state that gives parameter set `p` its regime
`label` (as [`regime`](@ref) assigns it: the least unstable state whose
unstable mode types make up the label). `nothing` if none matches. The
label `static` ([`find_static_sets`](@ref)) means a `turing` state, or else one
with other unstable modes besides.
"""
function labelled_state(m::Model, p, fs::FieldSettings, label; steady=SteadyStateSettings())
    states = find_steady_states(m, p; settings=steady)
    best, g = nothing, Inf
    all_modes = [spectra(field_level(m, fs), u, p, fs.ks) for u in states]
    curves = [first.(λs) for λs in all_modes]
    labels = [linear_label(fs.ks, λs) for λs in all_modes]
    matches(l) =
        if label != "static"
            l == label
        elseif "turing" in labels
            l == "turing"
        else
            keeps_label(l, ["turing"])
        end
    for (u, λ, l) in zip(states, curves, labels)
        matches(l) || continue
        gu = maximum(real.(λ))
        if gu < g
            (best, g) = (u, gu)
        end
    end
    return best
end

# The parameter set of `simulate_field.set` ("" = the parameter file's own values),
# printed: (; m, p, fs, state, spec, bank), `state` the steady state its label belongs to
function field_simulation_set!(cfg, sc, steady)
    m, p, fs = cfg["_model"], model_params(cfg), field_settings(cfg)
    state = nothing
    spec = String(get(sc, "set", ""))
    bank = nothing
    if startswith(spec, "bank:")
        name = spec[6:end]
        entry, bfile = use_bank_entry!(cfg, name)
        name = current_set_name(cfg, name)
        bank = (; name, file=bfile)
        m, p, fs = cfg["_model"], model_params(cfg), field_settings(cfg)
        println("Bank set \"$name\" ($(get(entry, "label", ""))) from $bfile")
        isempty(get(entry, "note", "")) || println("  ", entry["note"])
        # with the values given on the command line
        for (nm, v) in sort(collect(cfg["parameters"]))
            @printf("  %-10s = %.6g\n", nm, v)
        end
        label = get(entry, "label", "")
        state = isempty(label) ? nothing : labelled_state(m, p, fs, label; steady)
        isnothing(state) || println("Starting from the steady state labelled $label")
    elseif !isempty(spec)
        vals, label, num, file = pick_regime_set(cfg, spec)
        println("Set $label:$num from $file")
        cfg["simulate_field"]["sets_file"] = file   # params_used.toml records which file
        given = Set(
            first(split(replace(ov, r"^parameters\." => ""), '=')) for
            ov in _parameter_overrides(cfg)
        )
        for (nm, v) in sort(collect(vals))
            # name=value on the command line wins, as for a bank set
            if nm in given
                v = getproperty(p, Symbol(nm))
            end
            p = set_param(p, nm, v)
            cfg["parameters"][nm] = v           # so params_used.toml reproduces the run
            @printf("  %-10s = %.6g\n", nm, v)
        end
        state = labelled_state(m, p, fs, label; steady)
        if isnothing(state)
            @warn(
                "No steady state with label $label (check field.k_max / n_k); using which_state"
            )
        else
            println("Starting from the steady state labelled $label")
        end
    end
    if !isnothing(state) && get(sc, "patch_state", "") != ""
        println(
            "For a front, which_state chooses the state outside the middle, not the label"
        )
        state = nothing
    end
    return (; m, p, fs, state, spec, bank)
end

"""
    run_field_simulation(cfg)

`make sim MODE=field`: simulate the field model with `[parameters]`,
`[field]` and `[simulate_field]`; saves results in
results/<name>/simulate_field/. With `simulate_field.set = "bank:name"` the set
saved under that name in the bank ([`bank_add!`](@ref)) is simulated and the
run recorded there. With `simulate_field.set = "turing_hopf:3"`
the parameters of that set from sets_by_regime.toml
([`pick_regime_set`](@ref)) replace `[parameters]`, and the run starts from
the steady state that gave the set its label ([`labelled_state`](@ref)).
Parameter overrides (`kappa=2.5`) apply on top of either kind of set.
"""
function run_field_simulation(cfg)
    sc, steady = field_sim_settings(cfg), steady_state_settings(cfg)
    (; m, p, fs, state, spec, bank) = field_simulation_set!(cfg, sc, steady)
    options = field_plot_options!(m, sc)
    res = simulate_field(m, p, fs, sc; state, steady)
    dir = results_dir(cfg, "simulate_field")
    title = isempty(spec) ? "" : "set $spec"
    summary = save_field_run(res, dir; title, options...)
    println("Saved results in ", dir)
    if !isnothing(bank)
        rec = bank_record_run!(
            cfg,
            bank.name,
            Dict{String,Any}(
                "date" => Libc.strftime("%Y-%m-%d", time()),
                "end_state" => String(summary.label),
                "k_dom" => Float64(summary.k_dom),
                "dimension" => field_dimension(m),
                "n_x" => res isa SheetRun ? res.g.n : res.g.N,
                "domain_length" => res.g.L,
                "t_end" => Float64(res.sol.t[end]),
                "perturb" => String(res.kind),
                "folder" => dir,
            ),
        )
        println("Recorded the run in ", rec)
    end
    return res, summary
end
