# Pitchfork normal form, x' = μx + lx³: x = 0, stable for μ < 0, and x = ±√(-μ/l) from μ = 0,
# stable for l = -1 and unstable for l = 1

for l in (-1.0, 1.0)
    forca = run_forca("pitchfork", "l=$l")
    point = only(values(forca["points"]))
    @test point["type"] == "branch_point"
    @test point["param"] ≈ 0 atol = 1e-6
    zero, other = sort(
        collect(values(forca["branches"])); by=b -> maximum(abs, b["values"]["x"])
    )
    @test maximum(abs, zero["values"]["x"]) < 1e-8
    away = abs.(zero["param"]) .> 1e-3
    @test zero["stable"][away] == (zero["param"][away] .< 0)
    x = other["values"]["x"]
    @test minimum(x) < -0.99 && maximum(x) > 0.99       # both halves
    @test -l .* x .^ 2 ≈ other["param"] atol = 1e-6
    @test all(==(l < 0), other["stable"][abs.(x) .> 0.05])
end
