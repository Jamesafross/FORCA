# Saddle-node normal form, x' = μ - x²: x = ±√μ, stable for x > 0, with a fold at μ = 0

forca = run_forca("fold")
fold = only(values(forca["points"]))
@test fold["type"] == "fold"
@test fold["param"] ≈ 0 atol = 1e-8
@test fold["state"]["x"] ≈ 0 atol = 1e-4

branch = only(values(forca["branches"]))
μ, x = branch["param"], branch["values"]["x"]
@test minimum(x) < -0.99 && maximum(x) > 0.99           # both halves
@test x .^ 2 ≈ μ atol = 1e-6
@test all(branch["stable"][abs.(x) .> 1e-3] .== (x[abs.(x) .> 1e-3] .> 0))
