# A limit cycle that ends at a homoclinic orbit: x' = y, y' = x - x² - k y (H - μ) with
# H = y²/2 - x²/2 + x³/3, for which H' = -k y² (H - μ). So the curve H = μ is a cycle, stable
# for k > 0, from the Hopf point (1, 0) at μ = -1/6 to the saddle (0, 0) at μ = 0. Where it
# crosses y = 0, x³/3 - x²/2 = μ.
# The period grows without bound there, which must not be taken for a canard explosion.

file = tempname()
write(
    file * ".toml",
    """
    model = '$(tmp_model("""
    name: homoclinic
    parameters: {mu: -0.1, k: 1.0}
    variables:
      x: [-1.0, 2.0]
      y: [-1.0, 1.0]
    expressions:
      H: y^2/2 - x^2/2 + x^3/3
    equations:
      x: y
      y: x - x^2 - k*y*(H - mu)
    record: [x, y]
    """))'
    [continuation]
    param1 = "mu"
    range1 = [-0.5, 0.5]
    """,
)
for k in (1.0, 10.0)
    forca = run_forca(file, "k=$k")
    hopf = only(forca_points(forca, "hopf"))
    @test hopf["param"] ≈ -1 / 6 atol = 1e-6
    @test hopf["omega"] ≈ 1 rtol = 1e-7

    cycle = forca["branches"]["cycle_H1"]
    μ, period = cycle["param"], cycle["period"]
    @test maximum(period) > 3 * minimum(period)
    for side in ("min", "max")
        x = cycle[side]["x"]
        @test x .^ 3 ./ 3 .- x .^ 2 ./ 2 ≈ μ atol = 1e-3
    end
    @test all(cycle["stable"])

    @test only(forca_points(forca, "homoclinic"))["param"] ≈ 0 atol = 1e-5
    @test isempty(forca_points(forca, "snic"))
    @test !haskey(cycle, "abrupt_growth")
end
