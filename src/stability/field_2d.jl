# field_2d.jl
# Dispersion relation of a neural field on a sheet (two space dimensions)
# with a finite conduction speed.
#
# The transfer functions Ŵ(k, λ) of delayed kernels on a sheet contain
# fractional powers of λ, so the spectrum at each k is no longer that of one
# finite matrix. The growth rates λ solve the nonlinear eigenproblem
#
#   G(λ) δu = 0,   G(λ) = λI - J_loc + D k² - Σ_τ J_τ e^{-λτ}
#                         - Σ_j Ŵ_j(k, λ) B_j (∇s_j + Σ_τ ∇s_j,τ e^{-λτ}).
#
# First guesses come from the finite matrix of field.jl with fitted waves
# (sheet_transfer), from the neighbouring wavenumber and from the uncoupled
# local dynamics; Newton's method on det G = 0 then makes them exact.
# Without conduction delays Ŵ is a number for each k and field.jl does it all.

"Whether `m` is a neural field in 2D with a finite conduction speed at parameters `p`."
function delayed_sheet(m::Model, p::Parameters)
    return field_dimension(m) == 2 &&
           any(inp -> is_delayed(input_kernel(inp, p), input_speed(inp, p)), m.inputs)
end

"""
    SheetCharacteristic(u, m, p)

The matrix function G(λ) of a neural field in 2D about the homogeneous
state `u`; evaluate it with [`characteristic`](@ref).
"""
struct SheetCharacteristic
    Jloc::Matrix{Float64}
    Jlag::Vector{Matrix{Float64}}
    B::Matrix{Float64}
    S::Matrix{Float64}
    Slag::Vector{Matrix{Float64}}
    D::Vector{Float64}
    τs::Vector{Float64}
    kernels::Vector{Union{Symbol,OwnKernel{Float64}}}
    σ::Vector{Float64}
    c::Vector{Float64}
end

function SheetCharacteristic(u::AbstractVector, m::Model, p::Parameters)
    n, ψ, dl, τs = n_variables(m), homogeneous_inputs(m, u, p), m.delays, delay_values(m, p)
    lags(M) = [Matrix{Float64}(M[:, ((d - 1) * n + 1):(d * n)]) for d in eachindex(τs)]
    return SheetCharacteristic(
        isnothing(dl) ? m.local_jac_oop(u, ψ, p) : dl.local_jac_now(u, ψ, p),
        isnothing(dl) ? Matrix{Float64}[] : lags(dl.local_jac_lag(u, ψ, p)),
        isnothing(dl) ? m.input_jac_oop(u, ψ, p) : dl.input_jac(u, ψ, p),
        isnothing(dl) ? m.source_jac_oop(u, p) : dl.source_jac_now(u, p),
        isnothing(dl) ? Matrix{Float64}[] : lags(dl.source_jac_lag(u, p)),
        diffusion_coefficients(m, p),
        τs,
        [input_kernel(inp, p) for inp in m.inputs],
        [getproperty(p, inp.scale) for inp in m.inputs],
        [input_speed(inp, p) for inp in m.inputs],
    )
end

"""
Rightmost real part of the continuous spectrum, -c/σ times the decay rate of the kernel
(1 for the built-in ones): characteristic roots are only defined
to its right.
"""
function continuum_edge(C::SheetCharacteristic)
    return maximum(
        -C.c[j] / C.σ[j] * kernel_decay(C.kernels[j]) for
        j in eachindex(C.c) if is_delayed(C.kernels[j], C.c[j])
    )
end

"""
    characteristic(C::SheetCharacteristic, k, λ)

`(G, G′)` at wavenumber `k` and growth rate `λ`.
"""
function characteristic(C::SheetCharacteristic, k::Real, λ)
    n = size(C.Jloc, 1)
    G, dG = -complex.(C.Jloc), Matrix{ComplexF64}(I, n, n)
    for i in 1:n
        G[i, i] += λ + C.D[i] * k^2
    end
    S, dS = complex.(C.S), zeros(ComplexF64, size(C.S))
    for (d, τ) in enumerate(C.τs)
        e = exp(-λ * τ)
        G .-= e .* C.Jlag[d]
        dG .+= τ * e .* C.Jlag[d]
        S .+= e .* C.Slag[d]
        dS .-= τ * e .* C.Slag[d]
    end
    for j in eachindex(C.σ)
        W, dW = sheet_symbol(C.kernels[j], C.σ[j], C.c[j], k, λ)
        for b in 1:n, a in 1:n
            G[a, b] -= W * C.B[a, j] * S[j, b]
            dG[a, b] -= C.B[a, j] * (dW * S[j, b] + W * dS[j, b])
        end
    end
    return G, dG
end

"""
    sheet_root(C, k, λ; iters = 40, tol = 1e-11)

Newton's method on det G(λ) = 0 from the guess `λ`; `nothing` if it does not
converge or runs into the continuous spectrum ([`continuum_edge`](@ref)).
G is real on the real axis, so a real guess can only reach real roots: if it
ends far away or nowhere, a guess just off the axis is tried as well, which
finds a nearby complex pair.
"""
function sheet_root(C::SheetCharacteristic, k::Real, λ; kw...)
    root = _newton_root(C, k, λ; kw...)
    (imag(λ) != 0 || (!isnothing(root) && abs(root - λ) < 0.1 * abs(λ))) && return root
    off = _newton_root(C, k, complex(real(λ), 0.02 * abs(real(λ)) + 1e-6); kw...)
    isnothing(root) && return off
    return isnothing(off) || real(off) < real(root) ? root : off
end

function _newton_root(C::SheetCharacteristic, k::Real, λ; iters=40, tol=1e-11)
    λ, edge = ComplexF64(λ), continuum_edge(C)
    if real(λ) <= edge
        λ = complex(0.95edge, imag(λ))
    end
    for _ in 1:iters
        G, dG = characteristic(C, k, λ)
        F = lu!(G; check=false)
        issuccess(F) || return λ                    # exactly singular: a root
        step = 1 / tr(F \ dG)
        isfinite(step) || return nothing
        # stay right of the edge, where Ŵ is defined
        while real(λ - step) <= edge
            step /= 2
            abs(step) < tol && return nothing
        end
        λ -= step
        real(λ) - edge <= 1e-6 * abs(edge) && return nothing
        abs(step) <= tol * (1 + abs(λ)) &&
            return abs(imag(λ)) < 1e-9 * (1 + abs(λ)) ? complex(real(λ)) : λ
    end
    return nothing
end

"""
First guesses of the rightmost roots at `k`: the approximate matrix and the uncoupled local
dynamics.
"""
function sheet_guesses(
    C::SheetCharacteristic,
    u::AbstractVector,
    m::Model,
    p::Parameters,
    k::Real;
    delay_settings=DelaySpectrumSettings(),
    n_guess=6,
)
    M, Ms, τs = field_system(u, m, p, k)
    μ = isempty(τs) ? eigvals(M) : delay_eigen(M, Ms, τs; settings=delay_settings)[1]
    ν = eigvals(C.Jloc)
    rightmost(x, n) =
        sort(filter(z -> imag(z) >= 0, ComplexF64.(x)); by=real, rev=true)[1:min(
            end, max(n, count(z -> real(z) > 0 && imag(z) >= 0, x))
        )]
    # conjugate pairs share a root, so guesses in the upper half plane are enough
    return [rightmost(μ, n_guess); rightmost(ν, 2)]
end

"""
    sheet_eigen(u, m, p, k)

Rightmost characteristic roots (decreasing real part, conjugates included)
and their eigenvectors in the model variables, for a 2D field with conduction
delays: what [`field_eigen`](@ref) returns there.
"""
function sheet_eigen(
    u::AbstractVector,
    m::Model,
    p::Parameters,
    k::Real;
    C=SheetCharacteristic(u, m, p),
    guesses=ComplexF64[],
    kw...,
)
    λs = ComplexF64[]
    for g in [guesses; sheet_guesses(C, u, m, p, k; kw...)]
        λ = sheet_root(C, k, g)
        isnothing(λ) && continue
        λ = complex(real(λ), abs(imag(λ)))
        any(x -> abs(x - λ) <= 1e-7 * (1 + abs(λ)), λs) || push!(λs, λ)
    end
    # no root right of the continuous spectrum: its edge is the slowest decay
    isempty(λs) && push!(λs, complex(continuum_edge(C)))
    sort!(λs; by=real, rev=true)
    λs = reduce(vcat, [imag(λ) == 0 ? [λ] : [λ, conj(λ)] for λ in λs])
    V = reduce(
        hcat,
        [
            svd(characteristic(C, k, real(λ) > continuum_edge(C) ? λ : λ + 1e-9)[1]).V[
                :, end
            ] for λ in λs
        ],
    )
    return λs, V
end

"""
The roots found at each wavenumber in 2D with conduction delays (Im λ ≥ 0, the rightmost
first); each k also starts from the roots of the previous one.
"""
function sheet_dispersion(u::AbstractVector, m::Model, p::Parameters, fs::FieldSettings)
    C = SheetCharacteristic(u, m, p)
    settings = DelaySpectrumSettings(; n_nodes=DELAY_SCAN_NODES[], n_polish=4)
    previous = ComplexF64[]
    return [
        begin
            found = ComplexF64[]
            for g in [previous; sheet_guesses(C, u, m, p, k; delay_settings=settings)]
                λ = sheet_root(C, k, g)
                isnothing(λ) && continue
                λ = complex(real(λ), abs(imag(λ)))
                any(x -> abs(x - λ) <= 1e-7 * (1 + abs(λ)), found) || push!(found, λ)
            end
            sort!(found; by=real, rev=true)
            previous = found[1:min(end, 3)]
            # no root right of the continuous spectrum: its edge is the slowest decay
            isempty(found) ? [complex(continuum_edge(C))] : found
        end for k in fs.ks
    ]
end
