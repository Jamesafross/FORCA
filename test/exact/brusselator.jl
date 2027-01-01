# Brusselator, x' = a - (b + 1)x + x²y, y' = bx - x²y: one steady state (a, b/a), with a Hopf
# point at b = 1 + a² where the frequency is a

for a in (0.8, 1.5)
    forca = run_forca("brusselator", "a=$a", "continuation.param2=\"\"")
    branch = forca["branches"]["steady_1"]
    @test branch["values"]["x"] ≈ fill(a, length(branch["param"])) rtol = 1e-8
    @test branch["values"]["y"] ≈ branch["param"] ./ a rtol = 1e-8
    hopf = only(forca_points(forca, "hopf"))
    @test hopf["param"] ≈ 1 + a^2 rtol = 1e-7
    @test hopf["omega"] ≈ a rtol = 1e-7
    @test branch["stable"] == (branch["param"] .< 1 + a^2)
end
