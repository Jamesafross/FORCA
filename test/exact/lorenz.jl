# Lorenz system: the origin loses its stability at ρ = 1 to x = y = ±√(β(ρ - 1)), z = ρ - 1.
# Both lose theirs at ρ = σ(σ + β + 3)/(σ - β - 1), with frequency √(β(σ + ρ)), to unstable
# cycles that exist below that value

σ, β = 10.0, 8 / 3
ρ = σ * (σ + β + 3) / (σ - β - 1)                       # 24.7368
forca = run_forca("lorenz", "continuation.param2=\"\"")
@test only(forca_points(forca, "branch_point"))["param"] ≈ 1 atol = 1e-6

hopf = forca_points(forca, "hopf")
@test length(hopf) == 2
for h in hopf
    @test h["param"] ≈ ρ rtol = 1e-7
    @test h["omega"] ≈ sqrt(β * (σ + ρ)) rtol = 1e-7
    @test abs(h["state"]["x"]) ≈ sqrt(β * (ρ - 1)) rtol = 1e-7
    @test h["state"]["z"] ≈ ρ - 1 rtol = 1e-7
end
@test sort([sign(h["state"]["x"]) for h in hopf]) == [-1, 1]

pair = forca["branches"]["steady_2"]
@test pair["values"]["z"] ≈ pair["param"] .- 1 rtol = 1e-7
@test pair["values"]["x"] .^ 2 ≈ β .* (pair["param"] .- 1) rtol = 1e-7

# the cycles: below ρ, unstable, and without a bifurcation of their own this close to it
cycles = [b for b in values(forca["branches"]) if b["type"] == "cycle"]
@test length(cycles) == 2
for c in cycles
    @test maximum(c["param"]) < ρ
    @test !any(c["stable"])
    @test c["period"][argmax(c["param"])] ≈ 2π / sqrt(β * (σ + ρ)) rtol = 1e-3
end
@test isempty(forca_points(forca, "branch_point_of_cycles"))

# with longer steps the cycles get to where they end, at homoclinic orbits of the origin: at
# ρ = 13.9266 for these σ and β (Sparrow 1982: 13.926). The period grows without bound there,
# which must not be taken for a canard explosion
function long_steps(n)
    return run_forca(
        "lorenz",
        "continuation.param2=\"\"",
        "continuation.range1=[10.0, 30.0]",
        "continuation.dsmax_po=0.3",
        "continuation.po_mesh=[30, 4]",
        "continuation.max_steps_po=$n",
    )
end
forca = long_steps(100)
ends = forca_points(forca, "homoclinic")
@test length(ends) == 2
@test all(isapprox(e["param"], 13.9266; atol=1e-4) for e in ends)
@test !any(haskey(e, "note") for e in ends)
@test !any(haskey(b, "abrupt_growth") for b in values(forca["branches"]))

# stopped earlier, the last cycle of one branch is still at 14.14: the end is worked out from
# the cycles, and the result says how uncertain it is
ends = forca_points(long_steps(60), "homoclinic")
@test all(isapprox(e["param"], 13.9266; atol=1e-3) for e in ends)
@test any(occursin("uncertain by about", get(e, "note", "")) for e in ends)
