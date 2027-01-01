# Sets whose 2D pattern does not move (src/explore/static_sets.jl)

@testset "sets that stay static" begin
    g = SheetGrid(20.0, 24)
    m, k, ts = sheet_model("gap-ii"), 3 * 2π / g.L, collect(0.0:0.25:60.0)
    run(f) = made_up_run(f, m, g, ts; λ=complex(0.1))
    outcome(f) = Forca.window_outcome(run(f), 50.0)[1]
    @test outcome((x, y, t) -> 0.1 * cos(k * x)) == "static"
    @test outcome((x, y, t) -> 0.1 * cos(k * x - 0.5t)) == "moves"
    @test outcome((x, y, t) -> 0.1 * sin(0.7t)) == "moves"
    @test outcome((x, y, t) -> 1e-3 * exp(0.1t) * cos(k * x)) == "unfinished"
    # grows too slowly for "developing", but is not at rest either
    @test outcome((x, y, t) -> 0.05 * exp(0.01t) * cos(k * x)) == "unfinished"
    # still at the unstable starting state
    @test outcome((x, y, t) -> 0.0) == "unfinished"
    @test outcome((x, y, t) -> 0.2) == "uniform"
    shape, size = pattern_change(
        run((x, y, t) -> 0.1 * exp(0.01t) * cos(k * x)); window=60.0
    )
    @test shape < 1e-5
    @test size ≈ 0.4 rtol = 0.01

    # the monitor keeps the last frames only and can end the run
    cfg = load_config(
        GAP_II;
        results_root=mktempdir(),
        overrides=[
            "model=gap-ii-conductance",
            "etaE=0.5",
            "etaI=0.5",
            "kappavI=0.4",
            "field.dimension=2",
            "field.k_max=4.0",
            "field.n_k=20",
            "sample.n=4",
            "simulate_space.n_x=16",
            "simulate_space.n_wavelengths=2",
            "simulate_space.directions=2",
        ],
    )
    looks = Float64[]
    look(res) = (push!(looks, res.sol.t[end]); length(looks) == 3)
    res = simulate_space(
        cfg["_model"],
        model_params(cfg),
        field_settings(cfg),
        sim_settings(cfg; t_end=100.0, save_every=0.5);
        verbose=false,
        monitor=(; every=10.0, frames=5, stop=look),
    )
    @test looks ≈ [10, 20, 30] && res.trace.t[end] ≈ 30 && res.sol.t ≈ [0; 20:2:30]

    # sorts the turing sets of a search and saves the static ones; this one has no turing
    # mode
    root = cfg["_results_root"]
    file = joinpath(root, "neural-field", "sample", "sets_by_regime.toml")
    save_regime_sets(
        file, Dict("turing" => [Dict("etaE" => 0.5)], "static" => [Dict("etaE" => 9.0)])
    )
    checks = run_static(cfg)
    @test only(checks).outcome == "error"
    # an old list of static sets is replaced
    @test collect(keys(load_regime_sets(file))) == ["turing"]
    @test startswith(readlines(joinpath(dirname(file), "static.csv"))[2], "1,,error")
    set_field_dimension!(cfg["_model"], 1)
    @test_throws ErrorException run_static(cfg)
end
