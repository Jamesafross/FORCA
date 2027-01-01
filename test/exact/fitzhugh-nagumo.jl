# FitzHugh–Nagumo, v' = v - v³/3 - w + I, w' = ε(v + a - bw): one steady state for
# b < 1, with Hopf points at v = ±√(1 - εb), where I = (v + a)/b - v + v³/3 and the
# frequency is √(ε - (εb)²)

a, ε = 0.7, 0.08
current(v, b) = (v + a) / b - v + v^3 / 3               # I at the steady state with this v

for b in (0.8, 0.9)
    forca = run_forca(
        "fitzhugh-nagumo", "a=$a", "b=$b", "epsilon=$ε", "continuation.param2=\"\""
    )
    branch = forca["branches"]["steady_1"]
    @test count(q -> q["type"] == "steady", values(forca["branches"])) == 1
    @test collect(extrema(branch["param"])) ≈ [0, 2]
    v = branch["values"]["v"]
    @test branch["values"]["w"] ≈ (v .+ a) ./ b rtol = 1e-7
    @test branch["param"] ≈ current.(v, b) rtol = 1e-7

    v_hopf = sqrt(1 - ε * b)
    hopf = forca_points(forca, "hopf")                  # in order of I: negative v first
    @test length(hopf) == 2
    for (h, v_exact) in zip(hopf, (-v_hopf, v_hopf))
        @test h["param"] ≈ current(v_exact, b) rtol = 1e-7
        @test h["state"]["v"] ≈ v_exact rtol = 1e-7
        @test h["omega"] ≈ sqrt(ε - (ε * b)^2) rtol = 1e-7
    end

    # the Hopf points are on the branch too: there the steady state is neither
    away = abs.(abs.(v) .- v_hopf) .> 1e-6
    @test branch["stable"][away] == (abs.(v) .> v_hopf)[away]
end
