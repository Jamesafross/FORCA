# ring_equations.jl
# Time simulation of a neural field model on a ring (periodic 1D domain), or
# on a line with absorbing edges (edges.jl),
# with the same kernels, delays and parameters as the stability analysis in
# field.jl (`make sim MODE=space`).
#
# Method (pseudo-spectral, exact in the linear part):
# - every model variable lives on a grid x_j = jL/N;
# - each field input ψ = w ⊗ s (with delays) is LINEAR in its source s, so
#   it is computed mode by mode in a real Fourier basis {1, cos k_m x,
#   sin k_m x}: Ŵ(k, λ) is realised as ż = A(k) z + b ŝ, ψ̂ = c(k)·z
#   (no delays: ψ̂ = Ŵ(k) ŝ). Cos and sin parts obey the same equations
#   because Ŵ depends on k only through k²;
# - diffusion and advection are applied spectrally (-D k², ik C);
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

# The Fourier coefficients of the slope, from those of the function
function _ring_slope!(c, g::RingGrid)
    c[1] = 0.0
    for j in 2:2:(g.N - 2)
        k = g.kcol[j]
        c[j], c[j + 1] = k * c[j + 1], -k * c[j]
    end
    c[g.N] = 0.0          # the slope of the shortest wave is 0 at every point
    return c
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
    # diffusion and advection coefficients, diffusion_matrix and advection_matrices
    D::Matrix{Float64}
    C::Matrix{Float64}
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
function field_rhs(m::Model, p::Parameters, g::RingGrid; edges=nothing)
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
            A1, b, _ = realize(tfs[1])
            nz = size(A1, 1)
            A, cv = zeros(nz, nz, N), zeros(nz, N)
            for c in 1:N
                Ac, bc, cc = realize(tfs[c])
                A[:, :, c] .= Ac
                cv[:, c] .= cc
            end
            push!(ins, InputOnRing(nz, zeros(N), A, b, cv, off))
            off += nz * N
        end
    end
    D, C = Float64.(diffusion_matrix(m, p)), Float64.(advection_matrices(m, p)[1])
    m.advection[2] && error("Model \"$(m.name)\" uses dy, which needs 2D, not a ring")
    nb = max(ni, 1)
    τs = delay_values(m, p)
    return FieldRHS(
        m,
        p,
        g,
        ins,
        D,
        C,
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
    # diffusion and advection, spectrally
    rows(i) = ((i - 1) * N + 1):(i * N)
    for j in 1:n
        any(!iszero, view(F.D, :, j)) || continue
        mul!(F.tmp, g.T, view(y, rows(j)))
        F.tmp .*= g.kcol .^ 2
        mul!(F.tmp2, g.S, F.tmp)
        for i in 1:n
            iszero(F.D[i, j]) || (@views du[rows(i)] .-= F.D[i, j] .* F.tmp2)
        end
    end
    for j in 1:n
        any(!iszero, view(F.C, :, j)) || continue
        mul!(F.tmp, g.T, view(y, rows(j)))
        _ring_slope!(F.tmp, g)
        mul!(F.tmp2, g.S, F.tmp)
        for i in 1:n
            iszero(F.C[i, j]) || (@views du[rows(i)] .+= F.C[i, j] .* F.tmp2)
        end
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
function homogeneous_field_state(F::FieldRHS, u::AbstractVector)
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
