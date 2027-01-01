# what the user hears when a calculation fails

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

@testset "a PDE's parameter outside the range of its continuation" begin
    m = model("brusselator-turing")
    settings = ContinuationSettings(; ds=0.002, dsmax=0.02, max_steps=60)
    space = SpaceSettings(; points=12, max_patterns=0)
    run(b) =
        explore_space(m, model_params(m; b); param1=:b, range1=(2.8, 3.4), settings, space)
    found = @test_logs (:info, r"b = 2.5 is outside its range") match_mode = :any run(2.5)
    @test length(found.homogeneous) == 1
    @test extrema(found.homogeneous[1].param) == (2.8, 3.4)
end
