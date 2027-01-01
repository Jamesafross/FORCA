# Steady states and their stability (src/stability/steady_states.jl)

@testset "steady states" begin
    m = load_model(tmp_model(FOLD_MODEL))
    @test sort(first.(find_steady_states(m, model_params(m; mu=1.0)))) ≈ [-1.0, 1.0]
    @test isempty(find_steady_states(m, model_params(m; mu=-1.0)))
    # the neural mass model: rates stay positive, residual vanishes
    m = model("gap-ii")
    p = model_params(m)
    states = find_steady_states(m, p)
    @test !isempty(states)
    for u in states
        @test u[1] > 0 && u[3] > 0
        @test maximum(abs, rhs(u, m, p)) < 1e-8
    end
end

# Values below were computed independently (Python) for the original code.
@testset "mass Hopf (neural-field.toml)" begin
    cfg = load_config(GAP_II)
    m, p = cfg["_model"], model_params(cfg)
    evs = locate_events(mass_level(m), p, "etaI", (-20.0, -10.0); n=60)
    h = filter(e -> e.type == :hopf, evs)
    @test length(h) == 1
    @test h[1].param ≈ -14.0206 atol = 1e-3
    @test h[1].ω ≈ 3.9914 atol = 1e-2
end
