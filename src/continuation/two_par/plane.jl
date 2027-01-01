# plane.jl
# forca continue two-par: the onsets of a uniform steady state followed as
# curves in the plane of two parameters, as AUTO follows fold and Hopf curves.
#
#   Turing (static pattern, k > 0), bulk Hopf (k = 0, ω > 0), Turing–Hopf (waves,
#   k > 0, ω > 0) and real (k = 0, ω = 0, a branch point) onsets: the curve where
#   the peak growth rate of that kind of mode is zero, followed with a predictor
#   along its tangent and a corrector across it, in parameters scaled to the box;
#   folds of the uniform state (where it disappears): the curve of F(u, p) = 0
#   with a singular Jacobian, by pseudo-arclength on (u, p) with a bordered test
#   function.
#
# On the curves: where two of them cross (T/H: a Turing–Hopf point, …), where a
# curve ends because its mode changes kind (BT: a Hopf with ω → 0; LS: a Lifshitz
# point, Turing with k → 0; …) or reaches a fold of the uniform state.
#
# Starting points: every onset along the first parameter at the set's value of the
# second (and along the second, and along the first at a few more values of the
# second), found by find_onsets (onset.jl).

const TWO_PAR_LETTERS = Dict(
    :turing => "T",
    :hopf => "H",
    :turing_hopf => "TH",
    :real => "B",
    :fold => "F",
    :pattern_fold => "PF",
)
const LETTER_ORDER = ["T", "TH", "H", "B", "F"]
"Two curves that meet: the name of the codimension-two point."
const CROSSING_NAMES = Dict(
    Set([:turing, :hopf]) => "Turing–Hopf point",
    Set([:turing, :turing_hopf]) => "Turing and wave onsets meet",
    Set([:hopf, :turing_hopf]) => "Hopf and wave onsets meet",
    Set([:fold, :hopf]) => "zero-Hopf (fold meets Hopf)",
    Set([:fold, :turing]) => "fold meets Turing",
    Set([:fold, :turing_hopf]) => "fold meets waves",
    Set([:real, :turing]) => "branch point meets Turing",
    Set([:real, :hopf]) => "branch point meets Hopf",
    Set([:real, :turing_hopf]) => "branch point meets waves",
)

"""
One point of a curve: the two parameter values, the critical wavenumber and frequency, the
uniform state.
"""
struct CurvePoint
    p::NTuple{2,Float64}
    k::Float64
    ω::Float64
    u::Vector{Float64}
end

"""
    OnsetCurve

A curve of onsets in two parameters: its mode `type` (`:turing`, `:hopf`,
`:turing_hopf`, `:real` or `:fold`), its `name` (T1, H1, TH1, B1, F1), its `points`
in order, and how each end stopped (`ends`): "edge" of the box, "closed" (a loop),
"fold" (the uniform state disappears), "BT", "Lifshitz", "becomes Turing",
"becomes Hopf", "lost" or "max_points".
"""
struct OnsetCurve
    type::Symbol
    name::String
    points::Vector{CurvePoint}
    ends::Vector{String}
end

"""
A codimension-two point: short `label`, long `name`, parameters `p`, `k`, `ω`, and the
curves it is on.
"""
struct Codim2Point
    label::String
    name::String
    p::NTuple{2,Float64}
    k::Float64
    ω::Float64
    curves::Vector{String}
end

"""
    TwoParMap

What [`two_parameter_curves`](@ref) found: the parameter `names`, their `ranges`,
the `set` (its two values), the `dimension` of the field (0: as the model is
set; 1 or 2: 1D or 2D), the `curves`, the codimension-two `points` and the
`regions` between the curves: `xs`, `ys` (centres of a grid of cells), `index`
(the region of each cell, row = ys), `names` and `labels` (x, y, name and how to write it:
`:across`, `:turned` or `:arrow`). `warnings` says what may be missing, such as the
bistable region of a pattern that did not turn round. `model` and `params` are those of the
set.
"""
struct TwoParMap
    names::NTuple{2,String}
    ranges::NTuple{2,Tuple{Float64,Float64}}
    set::NTuple{2,Float64}
    dimension::Int
    curves::Vector{OnsetCurve}
    points::Vector{Codim2Point}
    # what grows where, between the curves (see _regions), or nothing
    regions::Union{Nothing,NamedTuple}
    warnings::Vector{String}
    model::Model
    # the parameter values of the set
    params::Parameters
end

# The problem: level, parameter set, the two names and their ranges; X are the parameters
# scaled to [0, 1]
struct _Plane
    L::Level
    p::Parameters
    names::NTuple{2,String}
    lo::NTuple{2,Float64}
    width::NTuple{2,Float64}
    continuous_k::Bool
end
_unscale(P::_Plane, X) = (P.lo[1] + X[1] * P.width[1], P.lo[2] + X[2] * P.width[2])
_scale(P::_Plane, v) = [(v[1] - P.lo[1]) / P.width[1], (v[2] - P.lo[2]) / P.width[2]]
function _params(P::_Plane, X)
    v = _unscale(P, X)
    return set_param(set_param(P.p, P.names[1], v[1]), P.names[2], v[2])
end
_inside(X; tol=1e-9) = all(x -> -tol <= x <= 1 + tol, X)

# The peak of mode `type` at X, the state followed from `u`: (status, growth, probe, state,
# peaks). `near`, the peak at a point close by, lets it look only near that wavenumber: far
# faster than the whole dispersion curve (mode_peaks), which a sheet makes slow. Peaks of
# the other kinds of mode are added by _with_peaks.
function _peak_at(P::_Plane, type, X, u::AbstractVector; near=nothing)
    q = _params(P, X)
    w = _follow_state(P.L, q, u)
    isnothing(w) && return (status=:lost, g=NaN, probe=nothing, u=u, peaks=nothing)
    pr = isnothing(near) ? nothing : _local_peak(P, type, w, q, near)
    if isnothing(pr) || pr === :far
        same = get(
            ranked_peaks(P.L, w, q; continuous_k=P.continuous_k, only=type), type, Probe[]
        )
        # the highest, or the one most like `near`
        unlike(x) = abs(complex(x.growth - near.growth, x.ω - near.ω)) + abs(x.k - near.k)
        pr = if isempty(same)
            nothing
        elseif isnothing(near)
            same[1]
        else
            same[argmin(unlike.(same))]
        end
    end
    (isnothing(pr) || pr === :gone) &&
        return (status=:gone, g=NaN, probe=nothing, u=w, peaks=nothing)
    return (status=:ok, g=pr.growth, probe=pr, u=w, peaks=nothing)
end

# The peak of the mode that is closest to `near` (the Probe of a point close by), also if
# another mode grows faster: a Probe, :gone if the mode there is of another kind now, :far if
# the peak has moved out of the window around its wavenumber or can't be followed
function _local_peak(P::_Plane, type, u::AbstractVector, q, near)
    L, k0 = P.L, near.k
    at(k) = spectra(L, u, q, [k])[1]
    # the Probe has no sign of ω
    unlike(λ) = abs(complex(real(λ), abs(imag(λ))) - complex(near.growth, near.ω))
    closest(λs) = isempty(λs) ? nothing : λs[argmin(unlike.(λs))]
    if type in (:hopf, :real) || isnothing(L.field)
        λ = closest(filter(z -> (_is_complex(z) ? :hopf : :real) == type, at(0.0)))
        return isnothing(λ) ? :gone : Probe(real(λ), type, abs(imag(λ)), 0.0)
    end
    k0 > 0 || return :far
    wanted(λ) = (_is_complex(λ) ? :turing_hopf : :turing) == type
    start = closest(at(k0))
    wanted(start) || return :gone
    # follow the mode away from k0 to both sides, as far as it is clear
    if P.continuous_k
        ks = collect(Base.range(0.6k0, 1.4k0; length=9))
        middle = 5
        ks[middle] = k0
    else
        all_ks = _level_ks(L)
        ks = filter(x -> 0.6k0 <= x <= 1.4k0, all_ks)
        length(ks) >= 3 || return :far
        middle = argmin(abs.(ks .- k0))
    end
    λs = [at(k) for k in ks]
    curve = fill(ComplexF64(NaN), length(ks))
    curve[middle] = λs[middle][argmin(abs.(λs[middle] .- start))]
    for side in (1, -1)
        slopes = fill(ComplexF64(NaN), length(λs[middle]))
        j = findfirst(==(curve[middle]), λs[middle])
        i = middle
        while 1 <= i + side <= length(ks)
            next, slopes = _link_modes(
                at,
                ks[i],
                λs[i],
                slopes,
                ks[i + side],
                λs[i + side];
                one_way=runs_one_way(L),
            )
            next[j] == 0 && break
            j = next[j]
            i += side
            curve[i] = λs[i][j]
        end
    end
    g = [isnan(λ) ? -Inf : real(λ) for λ in curve]
    j = argmax(g)
    1 < j < length(ks) && isfinite(g[j - 1]) && isfinite(g[j + 1]) || return :far
    P.continuous_k || return if wanted(curve[j])
        Probe(g[j], type, abs(imag(curve[j])), ks[j])
    else
        :gone
    end
    f = _on_curve(at, ks, curve, j)
    k = _golden_max(x -> real(f(x)), ks[j - 1], ks[j + 1])
    λ = f(k)
    return wanted(λ) ? Probe(real(λ), type, abs(imag(λ)), k) : :gone
end

# A point's growth rates of every kind of mode (for the crossings with other curves)
function _with_peaks(P::_Plane, X, r)
    return merge(
        r,
        (;
            peaks=mode_peaks(
                P.L, r.u, _params(P, X); continuous_k=P.continuous_k, sign_only=true
            )
        ),
    )
end
