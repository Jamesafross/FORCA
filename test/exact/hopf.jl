# Hopf normal form, r' = μr + l₁r³, θ' = ω: a Hopf point at μ = 0, and from it circles of
# radius √(-μ/l₁) with period 2π/ω and multiplier exp(-2μ · 2π/ω), stable for l₁ = -1

ω = 2.0
for l1 in (-1.0, 1.0)
    forca = run_forca("hopf", "omega=$ω", "l1=$l1", "continuation.param2=\"\"")
    point = only(values(forca["points"]))
    @test point["type"] == "hopf"
    @test point["param"] ≈ 0 atol = 1e-6
    @test point["omega"] ≈ ω rtol = 1e-8

    cycle = forca["branches"]["cycle_H1"]
    μ = cycle["param"]
    @test maximum(abs, μ) > 0.99
    @test cycle["max"]["x"] ≈ sqrt.(-μ ./ l1) rtol = 1e-3
    @test cycle["min"]["y"] ≈ -sqrt.(-μ ./ l1) rtol = 1e-3
    @test cycle["period"] ≈ fill(2π / ω, length(μ)) rtol = 1e-5
    @test cycle["largest_multiplier"] ≈ exp.(-2μ .* 2π ./ ω) rtol = 1e-2
    @test all(==(l1 < 0), cycle["stable"])
end
