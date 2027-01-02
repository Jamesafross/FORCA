# A limit cycle that ends at a SNIC: r' = r(μ - r²), θ' = ω - r cos θ. From the Hopf point at
# μ = 0 come circles of radius √μ with period 2π/√(ω² - μ) and multiplier exp(-2μ · period),
# up to μ = ω², where a saddle-node appears on the circle at x = ω, y = 0.
# The period grows without bound there, which must not be taken for a canard explosion.

ω = 1.5
file = tempname() * ".settings.toml"
write(
    file,
    """
    model = '$(tmp_model("""
    name: snic
    parameters: {mu: 0.5, omega: 1.0}
    variables:
      x: [-2.0, 2.0]
      y: [-2.0, 2.0]
    equations:
      x: x*(mu - x^2 - y^2) - y*(omega - x)
      y: y*(mu - x^2 - y^2) + x*(omega - x)
    record: [x, y]
    """))'
    [continuation]
    param1 = "mu"
    range1 = [-0.5, 3.0]
    """,
)
forca = run_forca(file, "omega=$ω")
@test only(forca_points(forca, "hopf"))["param"] ≈ 0 atol = 1e-6
fold = only(forca_points(forca, "fold"))
@test fold["param"] ≈ ω^2 rtol = 1e-7
@test fold["state"]["x"] ≈ ω rtol = 1e-6

cycle = forca["branches"]["cycle_H1"]
μ, period = cycle["param"], cycle["period"]
@test maximum(period) > 20 * minimum(period)
@test cycle["max"]["x"] ≈ sqrt.(μ) rtol = 1e-3
@test period ≈ 2π ./ sqrt.(ω^2 .- μ) rtol = 1e-2
# further on the multiplier is rounding
far = μ .> 0.5
@test cycle["largest_multiplier"][.!far] ≈ exp.(-2μ .* period)[.!far] rtol = 1e-2
@test all(<(1e-2), cycle["largest_multiplier"][far])
@test all(cycle["stable"])

@test only(forca_points(forca, "snic"))["param"] ≈ ω^2 rtol = 1e-6
@test isempty(forca_points(forca, "homoclinic"))
@test !haskey(cycle, "abrupt_growth")
