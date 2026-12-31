# sheet_history.jl
# Conduction delays on a sheet summed over the stored past (`delays = :history` of SheetStepper).
#
# The input of each kernel is ψ(x, t) = ∫ w(|x - y|) s(y, t - |x - y|/c) dy. In Fourier space it is, without
# any approximation,
#   ψ̂(k, t) = ∫₀^∞ G(k, τ) ŝ(k, t - τ) dτ,   G(k, τ) = c · 2π r w(r) J₀(k r) at the distance r = cτ.
# This is the method of steps of a solver for delay equations with steps of any size: ŝ is kept at the end of every step,
# and between those times it is the polynomial through the six nearest values, as good as the
# steps themselves. The integral over τ is a sum over Gauss–Legendre points, close enough together for the
# fastest oscillation of J₀ on the grid, so it adds no error of its own. The step size and its error control are
# those of sheet_steps.jl.
#
# Before t = 0 the fields are taken to have been as they are at t = 0, so with a = ŝ - ŝ(0)
#   ψ̂(k, t) = Ŵ(k, 0) ŝ(k, 0) + ∫₀ᵗ G(k, τ) a(k, t - τ) dτ.

const DRIVE_HISTORY = 6             # values of ψ and ŝ that polynomials in time go through
const HISTORY_REACH = 20.0          # in scales of the kernel: it is cut off after that, where e^{-20} = 2e-9
const PANEL_POINTS = 16             # Gauss–Legendre points of a panel,
const PANEL_PHASE = 14.0            # which is so short that k r of the finest wave grows by this much at most

"The Bessel function J₀(z) for z ≥ 0, to about 1e-14."
function bessel_j0(z)
    if z < 30                                                # the average of cos(z sin θ) over θ
        n = ceil(Int, z / 2 + 3cbrt(z) + 20)
        return sum(cos(z * sinpi((i - 0.5) / n)) for i in 1:n) / n
    end
    # the expansion for large z: sqrt(2/πz) Re(e^{i(z - π/4)} Σ aₙ (i/z)ⁿ), aₙ = Π (-(2j-1)²) / (8j)
    term, total = complex(1.0), complex(1.0)
    for n in 1:14
        term *= -(2n - 1)^2 / (8n) * im / z
        total += term
    end
    return sqrt(2 / (π * z)) * real(cis(z - π / 4) * total)
end

"Points and weights of the Gauss–Legendre rule on (0, 1)."
function gauss_legendre(n)
    β = [i / sqrt(4i^2 - 1) for i in 1:(n - 1)]
    x, V = eigen(SymTridiagonal(zeros(n), β))
    return (x .+ 1) ./ 2, V[1, :] .^ 2
end

# 2π r w(r) of the kernels that can have delays
function ring_weight(kind, r, σ)
    return r / σ^2 * exp(-r / σ) * (kind == :wizard_hat ? 2 * (r / 2σ - 1) : 1.0)
end

# G(k, τ) of one input at the points of the sum, times their weights. Short waves need more panels than long ones, so
# every shell (value of |k|) belongs to one of a few classes, with a number of panels each.
struct RingTable
    panels::Vector{Int}                 # of each class
    class_of::Vector{Int}               # of each shell
    G::Vector{Vector{Float64}}          # of each shell: points of the first panel, then of the second, …
    reach::Float64                      # in time
end

const HISTORY_CLASSES = 8

function RingTable(kind, σ, c, shells, points, weights)
    reach = HISTORY_REACH * σ / c
    k_max = maximum(shells)
    panels = [
        ceil(
            Int,
            max(
                HISTORY_REACH * σ * k_max * q / HISTORY_CLASSES / PANEL_PHASE,
                HISTORY_REACH / 4,
            ),
        ) for q in 1:HISTORY_CLASSES
    ]
    class_of = [
        clamp(ceil(Int, HISTORY_CLASSES * k / k_max), 1, HISTORY_CLASSES) for k in shells
    ]
    G = Vector{Vector{Float64}}(undef, length(shells))
    in_blocks(length(shells), 16) do range, _
        for i in range
            panel = reach / panels[class_of[i]]
            G[i] = [
                (
                    r=c * panel * (m - 1 + x);
                    w * panel * c * ring_weight(kind, r, σ) * bessel_j0(shells[i] * r)
                ) for (x, w) in zip(points, weights), m in 1:panels[class_of[i]]
            ][:]
        end
    end
    return RingTable(panels, class_of, G, reach)
end

"""
The past of the sources of a sheet, and what it takes to sum the delayed inputs over it.

`values` holds a = ŝ - ŝ(0) at the end of every step, one row for each time and one column for each coefficient of each
source, so that the sum over the past of a coefficient runs through memory in order. The rows in use are `oldest:newest`; the row
after them is for the step that is being tried.
"""
mutable struct PastSources
    tables::Vector{Union{Nothing,RingTable}}    # of each input with a delay
    start::Matrix{Float64}                      # ŝ at t = 0
    from_start::Matrix{Float64}                 # Ŵ(k, 0) ŝ(k, 0) of each input
    order::Vector{Int}                          # the coefficients, shell by shell,
    first_of::Vector{Int}                       # and where each shell starts there
    points::Vector{Float64}
    weights::Vector{Float64}
    values::Matrix{Float64}
    times::Vector{Float64}
    oldest::Int
    newest::Int
end

function PastSources(F, start, source_of, shells, shell_of)
    m, p, N = F.model, F.p, F.g.N
    points, weights = gauss_legendre(PANEL_POINTS)
    delayed = [inp.stages > 0 for inp in F.inputs]
    tables = Union{Nothing,RingTable}[
        if d
            RingTable(
                inp.kernel,
                getproperty(p, inp.scale),
                input_speed(inp, p),
                shells,
                points,
                weights,
            )
        else
            nothing
        end for (inp, d) in zip(m.inputs, delayed)
    ]
    from_start = zeros(N, length(m.inputs))
    for (j, inp) in enumerate(m.inputs)
        delayed[j] || continue
        σ = getproperty(p, inp.scale)
        from_start[:, j] .=
            [real(sheet_symbol(inp.kernel, σ, Inf, k, 0.0)[1]) for k in F.g.k] .* view(start, :, source_of[j])
    end
    order = sortperm(shell_of)
    first_of = [searchsortedfirst(view(shell_of, order), i) for i in 1:(length(shells) + 1)]
    rows = 203
    return PastSources(
        tables,
        copy(start),
        from_start,
        order,
        first_of,
        points,
        weights,
        zeros(rows, length(start)),
        zeros(rows),
        1,
        1,
    )
end

"Put ŝ at the end of a step that is tried after the last stored time."
function try_source!(P::PastSources, t, ŝ)
    row = P.newest + 1
    P.times[row] = t
    in_blocks(length(ŝ), 4096) do entries, _
        @inbounds for x in entries
            P.values[row, x] = ŝ[x] - P.start[x]
        end
    end
end

"Keep the step that was tried, forget what no kernel reaches any more, and make room for the next one."
function remember!(P::PastSources)
    P.newest += 1
    reach = maximum(T.reach for T in P.tables if T !== nothing)
    while P.newest - P.oldest > 2DRIVE_HISTORY &&
          P.times[P.oldest + DRIVE_HISTORY] < P.times[P.newest] - reach
        P.oldest += 1
    end
    P.newest < size(P.values, 1) && return nothing
    rows, used = size(P.values, 1), P.oldest:P.newest
    values = length(used) > rows ÷ 2 ? zeros(2rows + 1, size(P.values, 2)) : P.values      # a larger table, or the same one from the top
    in_blocks(size(values, 2), 1024) do columns, _
        for x in columns
            copyto!(view(values, 1:length(used), x), P.values[used, x])
        end
    end
    P.times = [P.times[used]; zeros(size(values, 1) - length(used))]
    P.values, P.oldest, P.newest = values, 1, length(used)
    return nothing
end

# How the points of a class share out among the stored times. a(t - τ) is the polynomial through the six nearest values:
# point j gives G[j] * share[q, j] to row first_row[j] + q - 1
struct PointShares
    first_row::Vector{Int}
    share::Matrix{Float64}
    # the panel in which t = 0 lies counts only up to there; G is a polynomial in it. Rows (from `P.oldest`) × points of that panel
    last_panel::Matrix{Float64}
end

function PointShares(P::PastSources, T::RingTable, class)
    rows, t = P.oldest:(P.newest + 1), P.times[P.newest + 1]
    panels = T.panels[class]
    panel = T.reach / panels
    count = min(length(rows), DRIVE_HISTORY)
    function nearest(at)                                     # first row and the values of the polynomials there
        after = searchsortedfirst(view(P.times, rows), at)   # times[after-1] < at ≤ times[after]
        first_one =
            first(rows) - 1 + clamp(after - DRIVE_HISTORY ÷ 2, 1, length(rows) - count + 1)
        near = first_one:(first_one + count - 1)
        ℓ = ntuple(DRIVE_HISTORY) do q
            q > count && return 0.0
            v = 1.0
            for l in near
                l == near[q] || (v *= (at - P.times[l]) / (P.times[near[q]] - P.times[l]))
            end
            return v
        end
        return first_one, ℓ
    end
    whole = min(floor(Int, t / panel), panels)
    first_row, share = zeros(Int, whole * PANEL_POINTS),
    zeros(DRIVE_HISTORY, whole * PANEL_POINTS)
    for m in 1:whole, j in 1:PANEL_POINTS
        i = (m - 1) * PANEL_POINTS + j
        first_row[i], ℓ = nearest(t - panel * (m - 1 + P.points[j]))
        share[:, i] .= ℓ
    end
    last_panel = zeros(whole < panels ? length(rows) : 0, PANEL_POINTS)
    if whole < panels
        part = t / panel - whole
        for (x, w) in zip(P.points, P.weights)
            row, ℓ = nearest(t - panel * (whole + part * x))
            for b in 1:PANEL_POINTS
                value = prod(
                    (part * x - P.points[c]) / (P.points[b] - P.points[c]) for
                    c in 1:PANEL_POINTS if c != b
                )
                last_panel[(row - first(rows) + 1):(row - first(rows) + count), b] .+=
                    ℓ[1:count] .* (part * w * value / P.weights[b])
            end
        end
    end
    return PointShares(first_row, share, last_panel)
end

"ψ̂ of the input `j`, whose source is number `column`, at the end of the step that is tried ([`try_source!`](@ref))."
function sum_over_past!(ψ̂, P::PastSources, j, column)
    T = P.tables[j]::RingTable
    N, now = length(ψ̂), P.newest + 1
    shares = [PointShares(P, T, class) for class in eachindex(T.panels)]
    in_reach = searchsortedfirst(view(P.times, P.oldest:now), P.times[now] - T.reach)
    from = max(P.oldest, P.oldest - 1 + in_reach - DRIVE_HISTORY)      # no older value has a share
    weights = [zeros(0) for _ in 1:Threads.nthreads()]
    sums = [zeros(now + DRIVE_HISTORY) for _ in 1:Threads.nthreads()]
    values, before = P.values, P.from_start
    in_blocks(length(T.G), 32) do range, task
        sum_, w = sums[task], resize!(weights[task], now)
        for i in range
            _row_weights!(sum_, w, T.G[i], shares[T.class_of[i]], P.oldest, from, now)
            for q in P.first_of[i]:(P.first_of[i + 1] - 1)
                x = P.order[q]
                ψ̂[x] =
                    before[x, j] +
                    _weighted_past(w, values, x + (column - 1) * N, from, now)
            end
        end
    end
    return ψ̂
end

function _weighted_past(w, values, c, from, now)
    total = 0.0
    @inbounds @simd for m in from:now
        total += w[m] * values[m, c]
    end
    return total
end

# The weight of every stored time for one shell
function _row_weights!(sum_, w, G, S::PointShares, oldest, from, now)
    fill!(sum_, 0.0)
    share, first_row = S.share, S.first_row
    @inbounds for j in eachindex(first_row)
        g, row = G[j], first_row[j] - 1
        @simd for q in 1:DRIVE_HISTORY
            sum_[row + q] += g * share[q, j]
        end
    end
    if !isempty(S.last_panel)
        off = length(first_row)
        @inbounds for b in 1:PANEL_POINTS, m in axes(S.last_panel, 1)
            sum_[oldest - 1 + m] += G[off + b] * S.last_panel[m, b]
        end
    end
    @inbounds @simd for m in from:now
        w[m] = sum_[m]
    end
end
