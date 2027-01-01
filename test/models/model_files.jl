# Model files: what they may say, and the exact Jacobians (src/models)

@testset "model files" begin
    m = load_model(tmp_model(FOLD_MODEL))
    @test n_variables(m) == 1
    @test user_parameters(m) == [:mu]
    p = model_params(m)
    @test rhs([0.5], m, p) ≈ [0.75]
    @test jacobian([0.5], m, p) ≈ reshape([-1.0], 1, 1)
    @test model_params(m; mu=2.0).mu == 2.0
    @test_throws ErrorException model_params(m; nu=2.0)
    # unknown names and disallowed functions are refused
    @test_throws ErrorException load_model(
        tmp_model(replace(FOLD_MODEL, "mu - x^2" => "mu - y^2"))
    )
    @test_throws ErrorException load_model(
        tmp_model(replace(FOLD_MODEL, "mu - x^2" => "run(x)"))
    )
    @test_throws ErrorException load_model(
        tmp_model(replace(FOLD_MODEL, "  x: mu - x^2" => ""))
    )
    # expressions are substituted in order
    m2 = load_model(
        tmp_model(
            FOLD_MODEL * "expressions:\n  sq: x^2\n  twice: 2*sq\n" |>
            s -> replace(s, "mu - x^2" => "mu - twice"),
        ),
    )
    @test rhs([1.5], m2, model_params(m2)) ≈ [1.0 - 4.5]
    # variable shorthand: bare name (default range), just a range, or a mapping
    m3 = load_model(tmp_model("""
    parameters:
      a: 1.0
    variables:
      x:
      y: [-2.0, 2.0]
      r:
        range: [0.1, 10.0]
        positive: true
    equations:
      x: a - x
      y: x - y
      r: 1 - r
    """))
    @test [v.range for v in m3.variables] == [(-10.0, 10.0), (-2.0, 2.0), (0.1, 10.0)]
    @test m3.variables[3].positive && m3.variables[3].log_scale
    # every example and project model loads, and is found by name
    for d in Forca.model_dirs(), f in readdir(d)
        endswith(f, ".yaml") || continue
        @test load_model(joinpath(d, f)) isa Model
        @test Forca.resolve_model_path(splitext(f)[1], pwd()) == joinpath(d, f)
    end
    @test any(
        d -> endswith(d, joinpath("example-neural-field", "models")), Forca.model_dirs()
    )
    # projects in a folder of your own: found by name, results where those of Forca's
    # own projects go
    mktempdir() do dir
        mkpath(joinpath(dir, "mine", "models"))
        mkpath(joinpath(dir, "mine", "params"))
        write(joinpath(dir, "mine", "models", "my-fold.yaml"), FOLD_MODEL)
        params = joinpath(dir, "mine", "params", "my-params.toml")
        write(params, "model = \"../models/my-fold.yaml\"\n")
        @test isnothing(Forca.CLI.find_params("my-params"))
        @test Forca.CLI.results_root(params) == joinpath(dir, "mine", "params", "results")
        withenv("FORCA_PROJECTS" => dir) do
            @test Forca.CLI.find_params("my-params") == params
            @test Forca.resolve_model_path("my-fold", pwd()) ==
                joinpath(dir, "mine", "models", "my-fold.yaml")
            @test Forca.CLI.results_root(params) == joinpath(ROOT, "results")
            withenv("FORCA_RESULTS" => joinpath(dir, "out")) do
                @test Forca.CLI.results_root(params) ==
                    Forca.CLI.results_root(GAP_II) ==
                    joinpath(dir, "out")
            end
        end
    end
end

@testset "exact Jacobians" begin
    for name in ("nogap", "gap-ii", "gap-all", "gap-ii-conductance")
        m = model(name)
        p = model_params(m)
        u = 0.1 .+ rand(n_variables(m))
        J = jacobian(u, m, p)
        h = 1e-6
        Jfd = reduce(
            hcat,
            [
                (
                    rhs(u .+ h .* (1:n_variables(m) .== j), m, p) .-
                    rhs(u .- h .* (1:n_variables(m) .== j), m, p)
                ) ./ 2h for j in 1:n_variables(m)
            ],
        )
        @test maximum(abs, J .- Jfd) < 1e-6 * (1 + maximum(abs, J))
    end
end
