# field_start.jl
# The settings of a field simulation, and the state it starts from: which steady state, the
# size of the domain, and the small perturbation or patch added to it.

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
function field_sim_settings(cfg::AbstractDict)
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
function choose_ring(
    u::AbstractVector, m::Model, p::Parameters, fs::FieldSettings, sc::AbstractDict
)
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
    m::Model,
    p::Parameters,
    fs::FieldSettings,
    sc::AbstractDict;
    steady=SteadyStateSettings(),
    verbose=true,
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
function starting_state(m::Model, u::AbstractVector, start)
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
function describe_start(sc::AbstractDict)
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
function patch_state(
    m::Model,
    p::Parameters,
    fs::FieldSettings,
    sc::AbstractDict,
    u::AbstractVector;
    steady=SteadyStateSettings(),
)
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

patch_width(sc::AbstractDict) = Float64(get(sc, "patch_width", 0.2))

# Put the points of `inside` (a Bool for each grid point) in the state `s`
function set_patch!(y, F, inside, s)
    N = F.g.N
    for i in eachindex(s)
        view(y, ((i - 1) * N + 1):(i * N))[inside] .= s[i]
    end
    return equilibrate_delays!(y, F)
end

# What is printed about a part of the domain that starts in another state
function describe_patch(m::Model, sc::AbstractDict, s, shape)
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
function noise_length(sc::AbstractDict)
    len = Float64(get(sc, "noise_length", 0.0))
    len >= 0 || error("simulate_field.noise_length must be 0 or a length, got $len")
    return len
end

"""
    random_shapes(sc, seed, dims, L, n)

The shapes of `perturb = "random"` for `n` variables ([`random_shape`](@ref)): the same for
all of them, or with `independent_noise = true` a new one for each.
"""
function random_shapes(sc::AbstractDict, seed, dims, L, n)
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
function describe_perturbation(kind, a, sc::AbstractDict)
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
    multiply_shapes!(y, F, shapes, amplitude, edges)

Perturb the start `y` of a field in 1D or 2D: variable `i` is multiplied by
`1 + amplitude * shapes[i]` at each point, and the delayed inputs are set to match.
"""
function multiply_shapes!(y, F, shapes, amplitude, edges)
    N = F.g.N
    for (i, shape) in enumerate(shapes)
        y[((i - 1) * N + 1):(i * N)] .*= 1 .+ amplitude .* in_strips(edges, shape)
    end
    return equilibrate_delays!(y, F)
end

"Raise the variables that the model marks `positive` to at least 1e-12 at all `N` points."
function keep_positive!(y, m::Model, N)
    for (i, variable) in enumerate(m.variables)
        points = ((i - 1) * N + 1):(i * N)
        variable.positive && (y[points] .= max.(y[points], 1e-12))
    end
    return y
end
