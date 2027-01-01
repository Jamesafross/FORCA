# grid.jl
# The number of points of a field simulation when `simulate_field.n_x = "auto"`
# (the default), and the line that says which grid is used.
#
# Kernels are applied exactly in Fourier space, so the grid only has to
# resolve the activity. How sharp the edges of a pattern get follows from its
# wavelength and, less closely, from the kernels. Final profiles of the
# Turing sets of gap-ii on a ring, compared with 192 points per wavelength:
#   16 points per wavelength    4 to 7 % of the pattern's range
#   48                          1 to 3 % (more at a point on a steep edge)
#   96                          below 1 % (2 % for the narrowest bumps)
# Smooth, weak patterns are within 0.1 % from 12 points per wavelength on.

"Points across the shortest kernel scale that the automatic grid of a ring aims for."
const POINTS_PER_KERNEL = 3
"Fewest and most points per wavelength that this aim can lead to on a ring."
const RING_POINTS_PER_WAVELENGTH = (24, 96)
"Points per wavelength of the automatic grid in 2D, where points are costly."
const SHEET_POINTS_PER_WAVELENGTH = 16
"Fewest and most points per side of the automatic grid in 2D."
const SHEET_POINTS = (48, 192)

"""
    unstable_points(fs, growth, L)

Points on a length `L` that resolve every growing wavenumber: up to twice the
largest one, but no further than the end of the dispersion relation
(`field.k_max`). `growth` holds the growth rates at `fs.ks`; 0 if none is positive.
"""
function unstable_points(fs::FieldSettings, growth, L)
    i = findlast(>(0), growth)
    return isnothing(i) ? 0.0 : min(2fs.ks[i], fs.ks[end]) * L / π
end

# The even number at or above x (grids need one); rounding errors do not add points
next_even(x) = 2 * ceil(Int, x / 2 - 1e-6)

"""
    automatic_ring_points(m, p, fs, growth, k, L)

Points on a ring of length `L` for `n_x = "auto"`: $POINTS_PER_KERNEL across the
shortest kernel scale, but between $(RING_POINTS_PER_WAVELENGTH[1]) and
$(RING_POINTS_PER_WAVELENGTH[2]) per wavelength of the target wavenumber `k`, and
enough for every growing wavenumber ([`unstable_points`](@ref)). If the target
is (nearly) uniform, 2π × the longest kernel scale stands in for the wavelength.
"""
function automatic_ring_points(
    m::Model, p::Parameters, fs::FieldSettings, growth, k::Real, L
)
    scales = _scales(m, p)
    wavelength = 2π / max(k, 1 / maximum(scales))
    fewest, most = RING_POINTS_PER_WAVELENGTH .* (L / wavelength)
    wanted = clamp(POINTS_PER_KERNEL * L / minimum(scales), fewest, most)
    return max(64, next_even(max(wanted, unstable_points(fs, growth, L))))
end

"""
    automatic_sheet_points(fs, growth, k, L)

Points per side of a square of side `L` for `n_x = "auto"`:
$SHEET_POINTS_PER_WAVELENGTH per wavelength of the target wavenumber `k` (or of
the whole side divided by 8, if that is more), and enough for every growing
wavenumber, between $(SHEET_POINTS[1]) and $(SHEET_POINTS[2]). The time of a 2D run
grows with the square of this number, so it is coarser than a ring.
"""
function automatic_sheet_points(fs::FieldSettings, growth, k::Real, L)
    # as many points as resolve 8 times the target wavenumber
    pattern = SHEET_POINTS_PER_WAVELENGTH * max(k * L / 2π, 1)
    wanted = max(pattern, unstable_points(fs, growth, L))
    wanted > SHEET_POINTS[2] &&
        @warn "The 2D grid would need about $(ceil(Int, wanted)) points per side; using $(SHEET_POINTS[2]). Reduce n_wavelengths, or set n_x"
    return next_even(clamp(wanted, SHEET_POINTS...))
end

"""
    describe_grid(shape, m, p, sc, L, N, k)

The line about the grid of a run: points, length, spacing, who chose it, and
how many points fall on a wavelength (of the target `k`) and on the shortest
kernel scale. `shape` is `"ring"`, `"line"` or `"sheet"`.
"""
function describe_grid(shape, m::Model, p::Parameters, sc::AbstractDict, L, N, k::Real)
    σ = minimum(_scales(m, p))
    points = if shape == "sheet"
        @sprintf("%d × %d points on a square of side %.4g", N, N, L)
    elseif shape == "line"
        @sprintf("%d points on an open 1D domain of length %.4g", N, L)
    else
        @sprintf("%d points on a %s of length %.4g", N, shape, L)
    end
    chosen = get(sc, "n_x", "auto") isa Number ? "set by n_x" : "chosen automatically"
    per_wavelength = k > 0 ? @sprintf("%.3g points per wavelength, ", 2π / k * N / L) : ""
    return @sprintf(
        "Grid: %s, spacing %.3g (%s)\n      %s%.2g per shortest kernel scale (%.3g)",
        points,
        L / N,
        chosen,
        per_wavelength,
        σ * N / L,
        σ
    )
end

# What is said when much of a pattern is close to the grid scale
function warn_unresolved(share)
    return share > 0.02 && @warn @sprintf(
        "%.0f%% of the pattern is close to the grid scale: raise simulate_field.n_x. If it stays there, neighbouring points differ at any spacing: compare averages between grids, not the picture",
        100share
    )
end
