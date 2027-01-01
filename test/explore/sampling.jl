# Sampling parameter space (src/explore)

@testset "regimes and sampling" begin
    m = model("gap-ii")
    p = model_params(m)
    r = regime(mass_level(m), p)
    @test r.n_states >= 1
    names, X, res = sample_regimes(mass_level(m), p, Dict("etaI" => (-20.0, 0.0)); n=8)
    @test names == ["etaI"] && size(X) == (8, 1) && length(res) == 8
    @test all(x -> -20 <= x <= 0, X)
    groups = group_by_regime(names, X, res)
    @test sum(length, values(groups)) == 8 &&
        all(d -> haskey(d, "etaI"), groups[res[1].label])
    kept = group_by_regime(names, X, res; keep=[res[1].label])
    @test collect(keys(kept)) == [res[1].label]
    path = save_regime_sets(joinpath(mktempdir(), "sets.toml"), groups)
    @test load_regime_sets(path) == groups
    # simulate_space.set: pick a set by label and number from the newest file
    root = mktempdir()
    cfgs = load_config(GAP_II; results_root=root)
    save_regime_sets(
        joinpath(root, "neural-field__sample.n=8", "sample", "sets_by_regime.toml"), groups
    )
    lab = res[1].label
    vals, l, k, f = pick_regime_set(cfgs, "$lab:1")
    @test l == lab && k == 1 && vals == groups[lab][1] && isfile(f)
    @test_throws ErrorException pick_regime_set(cfgs, "nolabel:1")
    @test_throws ErrorException pick_regime_set(cfgs, "$lab:999")
end

@testset "failed sets are counted and explained" begin
    # a Greek letter where the message is cut
    for n in 110:125
        message = Forca._short_error(ErrorException("x"^n * "τ is negative"))
        @test length(message) == 120
    end

    # half of the range is negative delays, which are refused
    m = load_model(tmp_model("""
           name: delayed
           parameters: {tau: 1.0, r: 1.0}
           variables:
             x: [0.1, 3.0]
           equations:
             x: r*x*(1 - x(t - tau))
           """))
    p = model_params(m)
    names, X, res = @test_logs (:warn, r"4 of 8 sets failed.*Negative delay") sample_regimes(
        mass_level(m), p, Dict("tau" => (-1.0, 1.0)); n=8
    )
    @test [r.label == "error" for r in res] == (X[:, 1] .< 0)
    @test_logs sample_regimes(mass_level(m), p, Dict("tau" => (0.1, 1.0)); n=4)

    @test_logs (:warn, r"Skipped: this") Forca._try(() -> error("no"), "this")
    @test_throws InterruptException Forca._try(() -> throw(InterruptException()), "this")
end
