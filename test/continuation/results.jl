# A bifurcation diagram as a dictionary and as one JSON file (src/continuation/results.jl)

@testset "results as a dictionary and JSON" begin
    # steady states and cycles: x² + y² = μ, period 2π
    cfg = load_config(
        joinpath(ROOT, "examples", "params", "hopf.toml");
        results_root=mktempdir(),
        overrides=["continuation.param2="],
    )
    d = check_results(run_continuation(cfg))
    @test isequal(load_results(results_dir(cfg, "continuation")), d)
    @test d["kind"] == "steady-state" &&
        d["param_name"] == "mu" &&
        d["parameters"]["omega"] == 1.0
    h = d["points"]["H1"]
    @test length(d["points"]) == 1 &&
        h["type"] == "hopf" &&
        abs(h["param"]) < 1e-6 &&
        h["omega"] ≈ 1 &&
        collect(keys(h["state"])) == ["x", "y"]
    s = only(b for b in values(d["branches"]) if b["type"] == "steady")
    @test s["stable"][argmin(s["param"])] && !s["stable"][argmax(s["param"])]
    c = d["branches"]["cycle_H1"]
    @test c["from"] == "H1" && all(c["stable"][2:end])
    @test c["max"]["x"][end] ≈ sqrt(c["param"][end]) rtol = 1e-3
    @test c["period"][end] ≈ 2π rtol = 1e-4
    # two parameters: the folds of the cusp, 27h² = 4r³
    d = check_results(
        run_continuation(
            load_config(
                joinpath(ROOT, "examples", "params", "cusp.toml"); results_root=mktempdir()
            ),
        ),
    )
    @test d["param2_name"] == "r" &&
        d["curve_points"]["CP1"]["type"] == "cusp" &&
        abs(d["curve_points"]["CP1"]["param"]) + abs(d["curve_points"]["CP1"]["param2"]) <
        1e-3
    # one curve, through both folds of the hysteresis loop
    @test only(d["curves"]).first == "F1" &&
        d["curves"]["F1"]["points"] == ["F1", "F2"] &&
        d["curve_points"]["CP1"]["on"] == ["F1"]
    @test all(
        isapprox(27h^2, 4r^3; atol=1e-3) for c in values(d["curves"]) for
        (h, r) in zip(c["param"], c["param2"])
    )
    # numbers that JSON does not have
    odd = Forca._Dict(
        "a" => [1.0, NaN, Inf], "b" => -Inf, "c" => [true, false], "d" => Any[]
    )
    @test isequal(load_results(save_results(odd, tempname())), odd)
    @test_throws "No " load_results(mktempdir())
end
