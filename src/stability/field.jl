# field.jl
# Linear stability of spatially homogeneous steady states of a neural field
# model, exactly, for every wavenumber k, including conduction delays.
#
# The model file's `field.inputs` say which symbols in the equations are
# nonlocal inputs  ψ_j = w_j ⊗ s_j  (kernel w_j, source s_j(u)). Linearising
# about a homogeneous state u* with a perturbation e^{λt + ikx}:
#
#   λ δu = J_loc δu + Σ_j B_j δψ_j - D k² δu + ik C δu,   δψ_j = Ŵ_j(k, λ) (∇s_j · δu)
#
# with J_loc = ∂f/∂u at fixed inputs, B_j = ∂f/∂ψ_j, D the diffusion
# coefficients and C those of ∂u/∂x (advection, in PDE models). Each Ŵ_j with delays is realised as ż_j = A_j z_j + b_j
# (∇s_j·δu), δψ_j = c_j·z_j (kernels.jl), so the spectrum at k is the
# eigenvalues of one finite matrix: the field matrix. At k = 0 without delays
# it reduces to the point model's Jacobian.

"""
    FieldSettings

Settings of the field analysis: wavenumbers `ks` to test. Built by
[`field_settings`](@ref) from the `[field]` section (`k_max`, `n_k`, or
`domain_length = L > 0` for only the modes 2πn/L of a ring).
"""
struct FieldSettings
    ks::Vector{Float64}
end

"""
    field_settings(cfg)
    field_settings(m, p; k_max, n_k = 200, domain_length = 0)

Wavenumbers for the field analysis, from the `[field]` section of `cfg`.
`k_max` defaults to 5 / (smallest kernel scale above 0).
"""
function field_settings(cfg::AbstractDict)
    f = _section(cfg, "field")
    m, p = cfg["_model"], model_params(cfg)
    kw = Dict{Symbol,Any}()
    if haskey(f, "k_max")
        kw[:k_max] = Float64(f["k_max"])
    end
    if haskey(f, "n_k")
        kw[:n_k] = Int(f["n_k"])
    end
    if haskey(f, "domain_length")
        kw[:domain_length] = Float64(f["domain_length"])
    end
    # a PDE model: the modes its domain supports
    if !isnothing(m.space)
        g = space_grid(cfg, p)
        why = no_wavenumbers(m, g)
        isempty(why) || error(why)
        haskey(kw, :domain_length) && return field_settings(m, p; kw...)
        ks = grid_modes(g, domain_length(m, p); k_max=get(kw, :k_max, Inf))
        return FieldSettings(ks)
    end
    return field_settings(m, p; kw...)
end

"""
    no_wavenumbers(m, g::SpaceGrid)

Why the modes of model `m` on grid `g` can't be studied one wavenumber at a time, in words;
empty if they can. With advection that takes a line whose ends are joined: a wall stops the
flow, so the uniform state is not a steady state there and waves are not its modes, and in
2D a mode's growth also depends on its direction.
"""
function no_wavenumbers(m::Model, g)
    has_advection(m) || return ""
    instead = "Simulate it (forca sim space) or follow its steady states on the grid (forca continue)."
    g.dims == 2 &&
        return "The growth rate at each wavenumber is not worked out in 2D for a model with advection, where it depends on the direction too. $instead"
    g.boundary == :periodic ||
        return "With advection the growth rate at each wavenumber needs space.boundary = \"periodic\": at a wall the flow stops, so the uniform state is not steady there. $instead"
    return ""
end

function field_settings(m::Model, p::Parameters; k_max=nothing, n_k=200, domain_length=0.0)
    is_spatial(m) || error(
        "Model \"$(m.name)\" has nothing that couples points in space (field inputs, diffusion, laplacian or dx)",
    )
    kmax = something(k_max, 5.0 / minimum(_scales(m, p)))
    L = domain_length
    ks = if L > 0
        [2π * j / L for j in 0:floor(Int, kmax * L / 2π)]
    else
        collect(range(0.0, kmax; length=n_k))
    end
    return FieldSettings(ks)
end

# Kernel scales of the inputs, to choose lengths, grids and wavenumbers by. An
# input with scale 0 is local (its kernel has no width), so it sets none of these.
function _scales(m::Model, p::Parameters)
    scales = Float64[getproperty(p, inp.scale) for inp in m.inputs]
    filter!(>(0), scales)
    return isempty(scales) ? [1.0] : scales
end

"Conduction speed of a field input (`Inf` without delays)."
function input_speed(inp::FieldInput, p::Parameters)
    speed = inp.speed
    return isnothing(speed) ? Inf : getproperty(p, speed)
end

"""
    input_transfers(m, p, k; directions = 0)

Transfer function of every field input of `m` at wavenumber `k`, for the
field's dimension. `directions` is the accuracy of delayed kernels in
2D ([`sheet_transfer`](@ref)).
"""
function input_transfers(m::Model, p::Parameters, k::Real; directions=0)
    return [
        begin
            σ, c = getproperty(p, inp.scale), input_speed(inp, p)
            if inp.dimension == 2
                sheet_transfer(input_kernel(inp, p), σ, c, k; directions)
            else
                kernel_transfer(input_kernel(inp, p), σ, c, k)
            end
        end for inp in m.inputs
    ]
end

"Values of the field inputs at a homogeneous state `u`: ψ_j = weight_j × s_j(u)."
function homogeneous_inputs(m::Model, u::AbstractVector, p::Parameters)
    isempty(m.inputs) && return [0.0]
    s = m.source_oop(u, p)
    return [input_weight(inp, p) * s[j] for (j, inp) in enumerate(m.inputs)]
end

"""
    field_system(u, m, p, k; directions = 0)

Linearisation of the field model about the homogeneous steady state `u`
for perturbations with wavenumber `k`, as a linear DDE
`ẋ = M₀ x + Σⱼ Mⱼ x(t - τⱼ)`: returns `(M₀, Ms, τs)`. The first
`n_variables(m)` components are the model's variables (M₀ is complex with
advection, for perturbations e^{ikx}); then come the
states that realise the conduction delays of each input with a finite
speed. `Ms` and `τs` are empty for a model without discrete delays.
"""
function field_system(u::AbstractVector, m::Model, p::Parameters, k::Real; directions=0)
    n = n_variables(m)
    ψ = homogeneous_inputs(m, u, p)
    dl = m.delays
    τs = delay_values(m, p)
    nd = length(τs)
    Jloc = isnothing(dl) ? m.local_jac_oop(u, ψ, p) : dl.local_jac_now(u, ψ, p)
    Jlag = nd == 0 ? zeros(n, 0) : dl.local_jac_lag(u, ψ, p)
    lagblk(j) = ((j - 1) * n + 1):(j * n)
    if isempty(m.inputs)
        M = Matrix{Float64}(Jloc) .- k^2 .* diffusion_matrix(m, p)
        if has_advection(m)
            m.advection[2] && error(
                "Model \"$(m.name)\" uses dy: the growth rate at each wavenumber is worked out in 1D only",
            )
            M = M .+ im * k .* advection_matrices(m, p)[1]
        end
        return M, [Matrix{Float64}(Jlag[:, lagblk(j)]) for j in 1:nd], τs
    end
    Bψ = isnothing(dl) ? m.input_jac_oop(u, ψ, p) : dl.input_jac(u, ψ, p)
    S = isnothing(dl) ? m.source_jac_oop(u, p) : dl.source_jac_now(u, p)
    Slag = nd == 0 ? zeros(length(m.inputs), 0) : dl.source_jac_lag(u, p)
    tfs = input_transfers(m, p, k; directions)
    nz = n_states.(tfs)
    N = n + sum(nz)
    M = zeros(N, N)
    Ms = [zeros(N, N) for _ in 1:nd]
    M[1:n, 1:n] .= Jloc
    for j in 1:nd
        Ms[j][1:n, 1:n] .= Jlag[:, lagblk(j)]
    end
    D = diffusion_coefficients(m, p)
    for i in 1:n
        M[i, i] -= D[i] * k^2
    end
    off = n
    for j in eachindex(m.inputs)
        if nz[j] == 0
            M[1:n, 1:n] .+= tfs[j] .* (Bψ[:, j] * S[j, :]')
            for d in 1:nd
                Ms[d][1:n, 1:n] .+= tfs[j] .* (Bψ[:, j] * Slag[j, lagblk(d)]')
            end
        else
            A, b, c = realize(tfs[j])
            z = (off + 1):(off + nz[j])
            M[z, z] .= A
            M[z, 1:n] .+= b * S[j, :]'
            for d in 1:nd
                Ms[d][z, 1:n] .+= b * Slag[j, lagblk(d)]'
            end
            M[1:n, z] .+= Bψ[:, j] * c'
            off += nz[j]
        end
    end
    return M, Ms, τs
end

"""
    field_matrix(u, m, p, k)

Linearisation of the field model about the homogeneous steady state `u` for
perturbations with wavenumber `k`. Its eigenvalues are exactly the
solutions λ of the characteristic equation at that k, conduction delays
included. The first `n_variables(m)` rows/columns are the model's
variables; then come the delay states of each input that has a finite
conduction speed. For a model with discrete delays `x(t - tau)` this is the
limit τ → 0; use [`field_eigen`](@ref) for the true spectrum. In 2D
with a finite conduction speed the delay states are an approximation, whose
accuracy `directions` sets ([`sheet_transfer`](@ref)); `field_eigen` is exact.
"""
function field_matrix(u::AbstractVector, m::Model, p::Parameters, k::Real; directions=0)
    M, Ms, _ = field_system(u, m, p, k; directions)
    return isempty(Ms) ? M : M .+ sum(Ms)
end

"""
    field_eigen(u, m, p, k; delay_settings = DelaySpectrumSettings())

Eigenvalues (decreasing real part) and eigenvectors of the field model
linearised about `u` at wavenumber `k`, discrete delays included. `growing`: see
[`delay_eigen`](@ref).
"""
function field_eigen(
    u::AbstractVector,
    m::Model,
    p::Parameters,
    k::Real;
    delay_settings=DelaySpectrumSettings(),
    nev=delay_settings.n_polish,
    growing=false,
)
    delayed_sheet(m, p) && return sheet_eigen(u, m, p, k; delay_settings)
    M, Ms, τs = field_system(u, m, p, k)
    isempty(τs) || return delay_eigen(M, Ms, τs; settings=delay_settings, nev, growing)
    F = eigen(M)
    o = sortperm(F.values; by=real, rev=true)
    return ComplexF64.(F.values[o]), ComplexF64.(F.vectors[:, o])
end

"""
    field_mode(u, m, p, k)

Leading eigenvalue at wavenumber `k` and its eigenvector, scaled so that
its largest entry among the model variables is 1.
"""
function field_mode(u::AbstractVector, m::Model, p::Parameters, k::Real)
    has_delays(m) ||
        delayed_sheet(m, p) ||
        return leading_mode(field_matrix(u, m, p, k); normalize=1:n_variables(m))
    λ, V = field_eigen(u, m, p, k)
    v = V[:, 1]
    n = n_variables(m)
    return λ[1], v ./ v[argmax(abs.(v[1:n]))]
end

"""
Chebyshev nodes used for the delay spectrum in dispersion curves (scans evaluate it many
times).
"""
const DELAY_SCAN_NODES = Ref(16)

"""
    dispersion(u, m, p, fs::FieldSettings)

Leading eigenvalue (largest real part) of the field model at each
wavenumber of `fs`: the dispersion curve λ(k), as a vector of complex
numbers. Discrete delays are included (see [`field_eigen`](@ref)).
"""
function dispersion(u::AbstractVector, m::Model, p::Parameters, fs::FieldSettings)
    return [λ[argmax(real.(λ))] for λ in dispersion_spectra(u, m, p, fs)]
end

# The rightmost eigenvalues at each wavenumber: all of them without delays, else those that
# grow and a few more
function dispersion_spectra(u::AbstractVector, m::Model, p::Parameters, fs::FieldSettings)
    delayed_sheet(m, p) && return sheet_dispersion(u, m, p, fs)
    if has_delays(m)
        ds = DelaySpectrumSettings(; n_nodes=DELAY_SCAN_NODES[], n_polish=4)
        return [
            field_eigen(u, m, p, k; delay_settings=ds, nev=1, growing=true)[1] for
            k in fs.ks
        ]
    end
    return [ComplexF64.(eigvals(field_matrix(u, m, p, k))) for k in fs.ks]
end

# --------------------------------------------------------------------------
# Classifying instabilities

"""
    Probe

What is measured at a steady state to decide its stability: `growth`
(largest real part, over all k for the field), the mode `type`, its
frequency `ω` and wavenumber `k`. Mode types:

- `:real`: k = 0, real eigenvalue (fold / branch point of the homogeneous state)
- `:hopf`: k = 0, complex pair (bulk oscillation)
- `:turing`: k > 0, real (static spatial pattern)
- `:turing_hopf`: k > 0, complex (travelling or standing waves)
- `:short_wave`: fastest growth at the top of the k range: no preferred
  pattern size, usually because the local dynamics are unstable on their
  own and the kernels no longer couple neighbours at short wavelengths
- `:local`: the leading eigenvalue is the same at every k (to 1 part in
  10³): a mode of the local dynamics that the spatial coupling does not
  touch, e.g. a fast oscillation filtered out by slow synapses. Every point
  oscillates on its own, so there is no preferred pattern size
"""
struct Probe
    growth::Float64
    type::Symbol
    ω::Float64
    k::Float64
end

"Readable names of mode types."
const TYPE_NAMES = Dict(
    :real => "real (fold / branch point)",
    :hopf => "Hopf (bulk oscillation)",
    :turing => "Turing (static pattern)",
    :turing_hopf => "Turing–Hopf (waves)",
    :short_wave => "short-wave",
    :fold => "fold of steady states",
    :local => "local (same at every k, or at all short waves)",
)

_is_complex(λ) = abs(imag(λ)) > 1e-7 * (1 + abs(λ))

"""
    is_flat(λs; rtol = 1e-3)

Whether a dispersion curve is the same at every k: Re λ and |Im λ| each
vary by less than `rtol` (1 + |λ(k₁)|). Such a mode is labelled `:local`.
"""
function is_flat(λs; rtol=1e-3)
    length(λs) > 1 || return false
    tol = rtol * (1 + abs(λs[1]))
    spread(x) = maximum(x) - minimum(x)
    return spread(real.(λs)) < tol && spread(abs.(imag.(λs))) < tol
end

"""
    is_unselective(λs; frac = 0.5)

Whether the instability is not selected by wavelength: Re λ peaks before the
largest k but is still positive there, at least `frac` of the peak growth
(a curve still rising at the largest k is `:short_wave` instead). The kernels have
died out there, so the growth comes from the local (point) dynamics with the
field input frozen, and every short wave grows about equally: a simulation
then forms grid-scale structure that gets finer as the grid is refined. Such
a curve is labelled `:local`, like a flat one ([`is_flat`](@ref)).
"""
function is_unselective(λs; frac=0.5)
    length(λs) > 1 || return false
    g = real.(λs)
    return argmax(g) < length(g) && g[end] > 0 && g[end] >= frac * maximum(g)
end

function _mode_type(ks::AbstractVector, i, λ)
    k, cplx = ks[i], _is_complex(λ)
    k == 0 && return cplx ? :hopf : :real
    (i == length(ks) && length(ks) > 1) && return :short_wave
    return cplx ? :turing_hopf : :turing
end

"Point-model probe: leading eigenvalue of the exact Jacobian."
function mass_probe(u::AbstractVector, m::Model, p::Parameters)
    λ = leading_eigenvalue(u, m, p)
    return Probe(real(λ), _is_complex(λ) ? :hopf : :real, abs(imag(λ)), 0.0)
end

"Field probe: the fastest-growing mode over all wavenumbers of `fs`."
function field_probe(u::AbstractVector, m::Model, p::Parameters, fs::FieldSettings)
    λs = dispersion(u, m, p, fs)
    i = argmax(real.(λs))
    (is_flat(λs) || is_unselective(λs)) &&
        return Probe(real(λs[i]), :local, abs(imag(λs[i])), fs.ks[i])
    return Probe(real(λs[i]), _mode_type(fs.ks, i, λs[i]), abs(imag(λs[i])), fs.ks[i])
end

"""
    unstable_modes(ks, λs)

Every unstable band of a dispersion curve: the local maxima of Re λ(k) with
Re λ > 0, each as a [`Probe`](@ref). Empty if the steady state is stable.
A flat curve ([`is_flat`](@ref)), or one still growing about as fast at the
largest k ([`is_unselective`](@ref)), gives one `:local` mode.

An unstable bulk oscillation (complex λ at k = 0) next to a Turing peak is
listed too, even where Re λ rises from k = 0 to that peak: it belongs to
another branch than the real, static mode, so both grow, and the bulk
oscillation can take over from the static pattern.

A mode that is below a faster one at every k does not show in `λs`: give the level and the
state, or the [`spectra`](@ref), to find those too.
"""
function unstable_modes(ks::AbstractVector, λs)
    g = real.(λs)
    if is_flat(λs) || is_unselective(λs)
        i = argmax(g)
        return g[i] > 0 ? [Probe(g[i], :local, abs(imag(λs[i])), ks[i])] : Probe[]
    end
    out = Probe[]
    bulk = length(g) > 1 && ks[1] == 0 && g[1] > 0 && _is_complex(λs[1]) && g[2] > g[1]
    if bulk
        i = something(findfirst(j -> j == length(g) || g[j] >= g[j + 1], 2:length(g))) + 1
        _mode_type(ks, i, λs[i]) == :turing &&
            push!(out, Probe(g[1], :hopf, abs(imag(λs[1])), 0.0))
    end
    for i in eachindex(g)
        g[i] > 0 || continue
        left = i == 1 || g[i] >= g[i - 1]
        right = i == length(g) || g[i] >= g[i + 1]
        (left && right) || continue
        push!(out, Probe(g[i], _mode_type(ks, i, λs[i]), abs(imag(λs[i])), ks[i]))
    end
    return out
end

"""
    Level

How steady states are found and probed, for [`locate_events`](@ref),
sampling and the pipeline: [`mass_level`](@ref) uses the point model,
[`field_level`](@ref) the spatial model (growth over all wavenumbers).
"""
struct Level{M,S,F}
    name::Symbol
    model::M
    settings::S                 # SteadyStateSettings
    field::F                    # FieldSettings or nothing
end

"Point-model level for model `m`."
mass_level(m::Model; settings=SteadyStateSettings()) = Level(:mass, m, settings, nothing)
"Field level for model `m` with wavenumbers from `fs`."
function field_level(m::Model, fs::FieldSettings; settings=SteadyStateSettings())
    return Level(:field, m, settings, fs)
end

"""
    level_from_config(cfg, name)

`mass_level` or `field_level` for the config's model, by `name`: `"point"` or `"space"`
(or their old names, `"mass"` and `"field"`).
"""
function level_from_config(cfg::AbstractDict, name)
    m, ss = cfg["_model"], steady_state_settings(cfg)
    level = CLI.new_level(name)
    level == "point" && return mass_level(m; settings=ss)
    level == "space" && return field_level(m, field_settings(cfg); settings=ss)
    return error("level must be \"point\" or \"space\", got \"$name\"")
end

function level_states(L::Level, p::Parameters; hints=Vector{Float64}[])
    return find_steady_states(L.model, p; settings=L.settings, hints)
end
function level_probe(L::Level, u::AbstractVector, p::Parameters)
    return if isnothing(L.field)
        mass_probe(u, L.model, p)
    else
        field_probe(u, L.model, p, L.field)
    end
end

"""
    regime(level, p)

Classify a parameter set. Returns a NamedTuple with the number of
(homogeneous) steady states, how many are stable, and `label`: "stable",
"bistable", "stable+unstable", the unstable mode types of the least
unstable state joined by "+" (e.g. "hopf", "turing", "turing+hopf"), or
"none" if there is no steady state. Also `growth`, `ω`, `k` of the fastest
mode.
"""
function regime(L::Level, p::Parameters)
    states = level_states(L, p)
    isempty(states) &&
        return (n_states=0, n_stable=0, label="none", growth=NaN, ω=NaN, k=NaN)
    modes = map(states) do u
        return unstable_modes(L, u, p)
    end
    n_stable = count(isempty, modes)
    label = if n_stable >= 2
        "bistable"
    elseif n_stable == 1
        length(states) == 1 ? "stable" : "stable+unstable"
    else
        j = argmin([maximum(md.growth for md in ms) for ms in modes])
        join(sort(unique(string.(getfield.(modes[j], :type)))), "+")
    end
    allm = reduce(vcat, modes)
    top = isempty(allm) ? nothing : argmax(md -> md.growth, allm)
    return (
        n_states=length(states),
        n_stable,
        label,
        growth=isnothing(top) ? 0.0 : top.growth,
        ω=isnothing(top) ? 0.0 : top.ω,
        k=isnothing(top) ? 0.0 : top.k,
    )
end
