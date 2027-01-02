# An isola of limit cycles: in polar coordinates r' = r (1 - μ² - (r² - 2)²), θ' = 1. The cycles
# have r² = 2 ± √(1 - μ²) and period 2π: a closed branch with folds at μ = ±1, the larger ones
# stable, with Floquet multiplier exp(-8π r² (r² - 2)). The only steady state, r = 0, is stable
# and has no Hopf point, so nothing leads to the cycles but a simulation.

file = tempname() * ".settings.toml"
write(
    file,
    """
    model = '$(tmp_model("""
    name: isola
    parameters: {mu: 0.3}
    variables:
      x: [-2.0, 2.0]
      y: [-2.0, 2.0]
    expressions:
      s: x^2 + y^2
      grow: 1 - mu^2 - (s - 2)^2
    equations:
      x: grow*x - y
      y: x + grow*y
    record: [x, y]
    """))'
    [continuation]
    param1 = "mu"
    range1 = [-2.0, 2.0]
    [simulate]
    t_end = 100.0
    """,
)
function continue_cycles(overrides...)
    cfg = load_config(file; overrides=collect(String, overrides), results_root=mktempdir())
    found = redirect_stdout(() -> run_continue(cfg, :all), devnull)
    return results_dict(found), sprint(Forca.describe_branches, found)
end

# no search, and a search where there are no cycles
@test !any(startswith("cycle"), keys(continue_cycles()[1]["branches"]))
forca, text = continue_cycles(
    "continuation.search_cycles=1", "continuation.range=[1.5, 2.0]"
)
@test !any(startswith("cycle"), keys(forca["branches"]))
@test occursin("None found", text) && occursin("There can be more", text)

# at the set (mu = 0.3), and at three values of which two have cycles, on the same isola
for how in ("continuation.from=set", "continuation.search_cycles=4")
    local forca, text = continue_cycles(how)
    @test filter(startswith("cycle"), collect(keys(forca["branches"]))) == ["cycle_C1"]
    cycle = forca["branches"]["cycle_C1"]
    @test cycle["closed"] && cycle["from"] == "simulation"
    @test occursin("An isola", text) && isempty(forca["warnings"])

    μ, s = cycle["param"], cycle["max"]["x"] .^ 2
    @test μ[1] == μ[end] && s[1] == s[end]
    @test maximum(abs, μ .^ 2 .+ (s .- 2) .^ 2 .- 1) < 5e-3
    @test maximum(s) > 2.99 && minimum(s) < 1.01          # all the way round
    @test all(≈(2π; rtol=1e-6), cycle["period"])
    clear = abs.(s .- 2) .> 0.05
    @test cycle["stable"][clear] == (s .> 2)[clear]
    near = abs.(s .- 2) .< 0.5                             # further on it is too small to compare
    grows = log.(cycle["largest_multiplier"])
    @test maximum(abs, (grows .+ 8π .* s .* (s .- 2))[near]) < 0.5

    folds = forca_points(forca, "fold_of_cycles")
    @test [q["param"] for q in folds] ≈ [-1, 1] rtol = 1e-7
    @test [q["max"]["x"] for q in folds] ≈ [√2, √2] rtol = 1e-3
    @test length(
        filter(q -> q["branch"] == "cycle_C1", collect(values(forca["points"])))
    ) == 2
end
