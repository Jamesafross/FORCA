# sheet_equations.jl
# Time simulation of a neural field on a sheet: a square, periodic in both
# directions, or with absorbing edges (edges.jl)
# (`make sim MODE=space` with `field.dimension = 2`).
#
# Same method as the ring (ring_equations.jl). The basis is the product of
# the ring's real Fourier basis in x and in y; Ŵ depends only on |k|, so each
# coefficient of an input obeys its own small linear system. Transforms are
# fast Fourier transforms (sheet_transforms.jl), and time is stepped by the
# method in sheet_steps.jl. A delayed kernel is realised by the
# wave cascades of sheet_transfer (kernels.jl):
#   (σ/c) ż₁ = -(1 + aq) z₁ + ŝ,   (σ/c) ż₂ = -(1 + aq) z₂ + z₁, …
# for four waves a that are fitted to the exact kernel (FITTED_WAVES), or for plane waves
# in a given number of directions, a = i cos θ.
#
# Only the record variables are kept, as Float32, and only the last frames of
# the run; the spatial mean, the range and the size of the target
# mode are kept for the whole run.

"""
    SheetGrid(L, n)

Periodic square of side `L` with `n` × `n` points (`n` even). `axis` is the
[`RingGrid`](@ref) of one side, `N = n²`, and `k[i]` is the wavenumber |k| of
Fourier coefficient `i` (x index runs fastest).

    SheetGrid((Lx, Ly), (nx, ny))

A periodic rectangle, for [`sheet_rhs`](@ref) and [`SheetStepper`](@ref) in scripts, for
example with more points across stripes than along them. `L`, `n` and `axis` are then those
of the x side; `forca sim` uses squares only.
"""
struct SheetGrid
    L::Float64
    n::Int
    N::Int
    axis::RingGrid
    k::Vector{Float64}
    transforms::SheetTransforms
end

SheetGrid(L, n; fields=1) = SheetGrid((L, L), (n, n); fields)
function SheetGrid((Lx, Ly)::Tuple, (nx, ny)::Tuple; fields=1)
    x, y = RingGrid(Lx, nx), RingGrid(Ly, ny)
    return SheetGrid(
        x.L,
        nx,
        nx * ny,
        x,
        [hypot(kx, ky) for ky in y.kcol for kx in x.kcol],
        SheetTransforms(nx, ny; fields),
    )
end

# one delayed or undelayed input on the sheet
struct InputOnSheet
    # 0: no delay
    stages::Int
    # Ŵ of each coefficient (no delay)
    W::Vector{Float64}
    # c/σ
    rate::Float64
    # σ|k| of each coefficient
    q::Vector{Float64}
    # exponent a of each wave (kernel_waves)
    waves::Vector{ComplexF64}
    # stage × wave: ψ̂ is the real part of the weighted sum, times
    weights::Matrix{ComplexF64}
    # this factor for each coefficient (static_correction)
    exact::Vector{Float64}
    # where its states start
    offset::Int
end

n_input_states(inp::InputOnSheet) = 2 * inp.stages * length(inp.waves)

"Whether the delay of an input can only be summed over the stored past: it has no waves."
needs_past(inp::InputOnSheet) = inp.stages > 0 && isempty(inp.waves)
const NEEDS_PAST = "the conduction delays of a kernel given as a formula need delays = :history"

"""
    SheetRHS

Right-hand side `(dy, y, _, t)` of a neural field in 2D, built by
[`sheet_rhs`](@ref). State: every variable on the grid (`N` values each),
then the delay states of each input, `N` Fourier coefficients at a time, in
the order of [`sheet_transfer`](@ref).
"""
struct SheetRHS{P}
    model::Model
    p::P
    g::SheetGrid
    inputs::Vector{InputOnSheet}
    D::Vector{Float64}
    len::Int
    directions::Int
    source::Matrix{Float64}           # N × inputs: on the grid
    source_hat::Matrix{Float64}       #             Fourier coefficients
    psi::Matrix{Float64}
    psi_hat::Matrix{Float64}
    edges::Union{Nothing,AbsorbingEdges}
end

"""
    sheet_rhs(m, p, g::SheetGrid; directions = 0, edges = nothing)

Right-hand side of the field version of model `m` on the 2D grid `g`, with
`directions` plane waves per delayed kernel (0: the four fitted waves of
[`sheet_transfer`](@ref)), damped in the strips of `edges` ([`AbsorbingEdges`](@ref)) if
given.
"""
function sheet_rhs(m::Model, p::Parameters, g::SheetGrid; directions=0, edges=nothing)
    has_delays(m) && error(
        "A 2D simulation does not support discrete delays x(t - tau); its dispersion relation (make instabilities) does",
    )
    field_dimension(m) == 2 || error("Set field.dimension = 2 to simulate in 2D")
    N, off, inputs = g.N, n_variables(m) * g.N, InputOnSheet[]
    for inp in m.inputs
        σ, c = getproperty(p, inp.scale), input_speed(inp, p)
        kernel = input_kernel(inp, p)
        if !is_delayed(kernel, c)
            W = [sheet_transfer(kernel, σ, c, k) for k in g.k]
            push!(
                inputs,
                InputOnSheet(
                    0,
                    W,
                    0.0,
                    Float64[],
                    ComplexF64[],
                    zeros(ComplexF64, 0, 0),
                    Float64[],
                    off,
                ),
            )
        elseif kernel isa OwnKernel
            # summed over the stored past (sheet_history.jl): a delay without waves
            no_waves = (ComplexF64[], zeros(ComplexF64, 0, 0), Float64[])
            push!(inputs, InputOnSheet(1, Float64[], c / σ, σ .* g.k, no_waves..., off))
        else
            waves = kernel_waves(directions)
            w = [s * w for s in sheet_stage_weights(inp.kernel), w in waves.w]
            push!(
                inputs,
                InputOnSheet(
                    sheet_stages(inp.kernel),
                    Float64[],
                    c / σ,
                    σ .* g.k,
                    waves.a,
                    w,
                    static_correction.(inp.kernel, σ .* g.k, directions),
                    off,
                ),
            )
            off += n_input_states(inputs[end]) * N
        end
    end
    ni = length(m.inputs)
    buf() = zeros(N, ni)
    return SheetRHS(
        m,
        p,
        g,
        inputs,
        Float64.(diffusion_coefficients(m, p)),
        off,
        directions,
        buf(),
        buf(),
        buf(),
        buf(),
        edges,
    )
end

function _sheet_sources!(out, y, source!::S, n, ni, N, p::Parameters) where {S}
    in_blocks(N, 4096) do points, _
        u, s = zeros(n), zeros(ni)
        @inbounds for x in points
            for i in 1:n
                u[i] = y[(i - 1) * N + x]
            end
            source!(s, u, p)
            for j in 1:ni
                out[x, j] = s[j]
            end
        end
    end
end

function _sheet_local!(dy, y, psi, rhs!::R, n, ni, N, p::Parameters) where {R}
    in_blocks(N, 4096) do points, _
        u, du, ψ = zeros(n), zeros(n), zeros(ni)
        @inbounds for x in points
            for i in 1:n
                u[i] = y[(i - 1) * N + x]
            end
            for j in 1:ni
                ψ[j] = psi[x, j]
            end
            rhs!(du, u, ψ, p)
            for i in 1:n
                dy[(i - 1) * N + x] = du[i]
            end
        end
    end
end

# one wave of one delayed input; adds its share of ψ to `psi`
function _wave!(dy, y, psi, s, q, a, rate, weights, exact, base, stages, points, N)
    ar, ai = reim(a)
    @inbounds for st in 1:stages
        re, im = base + 2(st - 1) * N, base + (2st - 1) * N
        wr, wi = reim(weights[st])
        if st == 1
            @simd for i in points
                zr, zi, d, b = y[re + i], y[im + i], 1 + ar * q[i], ai * q[i]
                dy[re + i] = rate * (s[i] - d * zr + b * zi)
                dy[im + i] = rate * (-d * zi - b * zr)
            end
        else
            @simd for i in points
                zr, zi, d, b = y[re + i], y[im + i], 1 + ar * q[i], ai * q[i]
                dy[re + i] = rate * (y[re - 2N + i] - d * zr + b * zi)
                dy[im + i] = rate * (y[im - 2N + i] - d * zi - b * zr)
                psi[i] += exact[i] * (wr * zr - wi * zi)
            end
        end
    end
end

function (F::SheetRHS)(dy, y, _, t)
    m, p, g = F.model, F.p, F.g
    N, n, ni = g.N, n_variables(m), length(F.inputs)
    any(needs_past, F.inputs) && error("In 2D, $NEEDS_PAST")
    _sheet_sources!(F.source, y, m.source_iip, n, ni, N, p)
    for (j, inp) in enumerate(F.inputs)
        s, ψ̂ = view(F.source_hat, :, j), view(F.psi_hat, :, j)
        to_fourier!(s, view(F.source, :, j), g.transforms)
        if inp.stages == 0
            ψ̂ .= inp.W .* s
        else
            in_blocks(N, 4096) do points, _
                fill!(view(ψ̂, points), 0.0)
                for (d, a) in enumerate(inp.waves)
                    base = inp.offset + 2 * inp.stages * (d - 1) * N
                    _wave!(
                        dy,
                        y,
                        ψ̂,
                        s,
                        inp.q,
                        a,
                        inp.rate,
                        view(inp.weights, :, d),
                        inp.exact,
                        base,
                        inp.stages,
                        points,
                        N,
                    )
                end
            end
        end
        to_grid!(view(F.psi, :, j), ψ̂, g.transforms)
    end
    _sheet_local!(dy, y, F.psi, m.local_rhs_iip, n, ni, N, p)
    for i in 1:n
        iszero(F.D[i]) && continue
        u = y[((i - 1) * N + 1):(i * N)]
        û = to_fourier!(similar(u), u, g.transforms)
        û .*= g.k .^ 2
        dy[((i - 1) * N + 1):(i * N)] .-= F.D[i] .* to_grid!(u, û, g.transforms)
    end
    absorb!(dy, y, F.edges)
    return dy
end

"Set the delay states of every input to their equilibrium for the current fields in `y`."
function equilibrate_delays!(y, F::SheetRHS)
    any(inp -> inp.stages > 0, F.inputs) || return y
    m, g, N = F.model, F.g, F.g.N
    _sheet_sources!(F.source, y, m.source_iip, n_variables(m), length(F.inputs), N, F.p)
    for (j, inp) in enumerate(F.inputs)
        inp.stages == 0 && continue
        s = to_fourier!(zeros(N), view(F.source, :, j), g.transforms)
        for (d, a) in enumerate(inp.waves)
            z = complex.(s)
            for st in 1:inp.stages
                z ./= 1 .+ a .* inp.q
                re = inp.offset + 2 * (inp.stages * (d - 1) + st - 1) * N
                y[(re + 1):(re + N)] .= real.(z)
                y[(re + N + 1):(re + 2N)] .= imag.(z)
            end
        end
    end
    return y
end

"Full state of the 2D field for the homogeneous steady state `u`."
function homogeneous_field_state(F::SheetRHS, u::AbstractVector)
    y = zeros(F.len)
    y[1:(length(u) * F.g.N)] .= repeat(u; inner=F.g.N)
    return equilibrate_delays!(y, F)
end

"""
    add_field_mode!(y, F::SheetRHS, v, j, a)

Add `a·Re(v e^{i k_j x})` (stripes across x) to the state `y`, where `v` is
an eigenvector of [`field_matrix`](@ref) at k_j = 2πj/L with
`directions = F.directions`.
"""
function add_field_mode!(y, F::SheetRHS, v, j, a)
    g, n = F.g, n_variables(F.model)
    cc, sc = mode_columns(g.axis, j)
    θ = 2π * j / g.L .* g.axis.x
    for i in 1:n
        y[((i - 1) * g.N + 1):(i * g.N)] .+= repeat(
            a .* (real(v[i]) .* cos.(θ) .- imag(v[i]) .* sin.(θ)), g.n
        )
    end
    # delay states: coefficients that are constant in y. A run that stores the past can have
    # fewer than the eigenvector
    for r in (n + 1):min(length(v), length(y) ÷ g.N)
        base = (r - 1) * g.N
        y[base + cc] += a * real(v[r])
        if sc != 0
            y[base + sc] -= a * imag(v[r])
        end
    end
    return y
end
