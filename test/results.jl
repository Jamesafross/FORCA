# A bifurcation diagram as a dictionary and as one JSON file (src/results.jl)

# what every diagram has, whatever made it, and the file reads back as the same dictionary
function check_results(res)
    d = results_dict(res)
    @test all(
        haskey(d, key) for key in (
            "format",
            "kind",
            "model",
            "variables",
            "parameters",
            "param_name",
            "param_range",
            "branches",
            "points",
            "curves",
            "curve_points",
        )
    )
    names = [b["name"] for b in d["branches"]]
    @test allunique(names) && allunique(q["name"] for q in d["points"])
    for b in d["branches"]
        n = length(b["param"])
        @test n > 0 && length(b["stable"]) == n && b["stable"] isa Vector{Bool}
        for key in ("values", "max", "min", "mean"), v in values(get(b, key, Dict()))
            @test length(v) == n
        end
        @test b["type"] == "steady" ||
            b["from"] == "set" ||
            b["from"] in [q["name"] for q in d["points"]]
    end
    @test all(q["branch"] in names for q in d["points"])
    @test all(length(c["param"]) == length(c["param2"]) > 0 for c in d["curves"])
    file = joinpath(mktempdir(), "results.json")
    @test save_results(res, file) == file
    @test isequal(load_results(file), d) && isequal(load_results(dirname(file)), d)
    # strict JSON: no NaN or Infinity outside strings
    @test !occursin(r"NaN|Infinity|[:,\[]-?Inf", read(file, String))
    return d
end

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
    h = only(d["points"])
    @test (h["name"], h["type"]) == ("H1", "hopf") &&
        abs(h["param"]) < 1e-6 &&
        h["omega"] ≈ 1 &&
        collect(keys(h["state"])) == ["x", "y"]
    s = only(b for b in d["branches"] if b["type"] == "steady")
    @test s["stable"][argmin(s["param"])] && !s["stable"][argmax(s["param"])]
    c = only(b for b in d["branches"] if b["type"] == "cycle")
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
    @test d["param2_name"] == "r" && any(
        q -> q["type"] == "CP" && abs(q["param"]) + abs(q["param2"]) < 1e-3,
        d["curve_points"],
    )
    @test all(
        isapprox(27h^2, 4r^3; atol=1e-3) for c in d["curves"] for
        (h, r) in zip(c["param"], c["param2"])
    )
    # numbers that JSON does not have
    odd = Forca._Dict(
        "a" => [1.0, NaN, Inf], "b" => -Inf, "c" => [true, false], "d" => Any[]
    )
    @test isequal(load_results(save_results(odd, tempname())), odd)
    @test_throws "No " load_results(mktempdir())
end
