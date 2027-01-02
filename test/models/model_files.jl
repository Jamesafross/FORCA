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
    models = Forca.CLI.model_files()
    for (name, file) in models
        @test load_model(file) isa Model
        @test model_file(name) == file
    end
    @test allunique(first.(models)) && allunique(first.(Forca.CLI.param_files()))
    @test joinpath(ROOT, "examples", "fold", "fold.yaml") in last.(models)
    @test NF in Forca.model_dirs()
    # projects in a folder of your own: found by name, results where those of Forca's
    # own projects go. With the files side by side, or in models/ and params/ with plain
    # names, as in Forca 0.1
    for (model, settings) in (
        ("my-fold.yaml", "my-params.settings.yaml"),
        ("my-fold.model.yaml", "my-params.settings.toml"),
        (joinpath("models", "my-fold.yaml"), joinpath("params", "my-params.toml")),
    )
        mktempdir() do dir
            model, params = joinpath.(dir, "mine", (model, settings))
            mkpath.(dirname.((model, params)))
            write(model, FOLD_MODEL)
            named = relpath(model, dirname(params))
            write(
                params,
                endswith(params, ".yaml") ? "model: $named\n" : "model = \"$named\"\n",
            )
            # not settings of Forca
            write(joinpath(dir, "mine", "Project.toml"), "")
            write(joinpath(dir, "mine", "bank.toml"), "")
            write(joinpath(dir, "mine", "bank.yaml"), "")
            write(joinpath(dir, "mine", "notes.yaml"), "a: 1\n")
            @test isnothing(Forca.CLI.find_params("my-params"))
            @test Forca.CLI.results_root(params) == joinpath(dirname(params), "results")
            withenv("FORCA_PROJECTS" => dir) do
                names = first.(Forca.CLI.param_files())
                @test "my-params" in names && !any(in(names), ("Project", "bank", "notes"))
                @test Forca.CLI.find_params("my-params") == params
                @test model_file("my-fold") == model
                # a model is a file with settings too, whether it has any or not
                @test Forca.CLI.find_params("my-fold") == model
                cfg = load_config(params)
                @test cfg["_model"].file == model
                @test basename(dirname(Forca._results_path(cfg, "check"))) == "my-params"
                @test occursin("my-fold", sprint(Forca.list_models))
                # yours come before an example of the same name
                mine = joinpath(
                    dirname(model), replace(basename(model), "my-fold" => "fold")
                )
                write(mine, FOLD_MODEL)
                @test model_file("fold") == mine
                @test Forca.CLI.results_root(params) == joinpath(ROOT, "results")
                withenv("FORCA_RESULTS" => joinpath(dir, "out")) do
                    @test Forca.CLI.results_root(params) ==
                        Forca.CLI.results_root(GAP_II) ==
                        joinpath(dir, "out")
                end
            end
        end
    end
end

@testset "where the examples were in earlier versions" begin
    old(parts...) = joinpath(ROOT, parts...)
    fold = old("examples", "models", "fold.yaml")
    @test load_model(fold).name == "fold"
    @test model_file(fold) == model_file("fold")
    @test Forca.CLI.find_params(old("examples", "params", "fold.toml")) ==
        settings_file("fold")
    @test load_config(
        old("projects", "example-neural-field", "params", "neural-field.toml")
    )["_source"] == GAP_II
    @test Forca.CLI.find_params(
        old("projects", "example-epidemic", "epidemic-2d.settings.toml")
    ) == settings_file("epidemic-2d")
    @test model_file(old("projects", "example-neural-field", "gap-ii.model.yaml")) ==
        model_file("gap-ii")
    # before the settings were in the model file
    @test model_file(old("examples", "fold", "fold.model.yaml")) == model_file("fold")
    @test Forca.CLI.find_params(old("examples", "fold", "fold.settings.toml")) ==
        model_file("fold")
    @test Forca.CLI.moved_file(old("params", "default.toml")) == settings_file("default")
    # a file remembered by `forca use`, also one whose name has changed since
    @test Forca.CLI.current_params(
        Dict(
            "params" => old("projects", "example-epidemic", "params", "epidemic-sheet.toml")
        ),
    ) == settings_file("epidemic-2d")
    # a wrong path is still an error, also when Forca has a model of that name
    @test_throws ErrorException model_file("../models/fold.yaml")
    @test_throws ErrorException model_file(old("examples", "models", "missing.yaml"))
    # your bank, left behind in params/
    mktempdir() do dir
        file = mkpath(joinpath(dir, "params")) * "/bank.local.toml"
        write(file, "[x]\nmodel = \"gap-ii.yaml\"\n")
        @test haskey(load_bank(joinpath(dir, "bank.local.yaml")), "x")
    end
    @test Forca.CLI.old_folders(NF) == [
        old("projects", "example-neural-field"),
        old("projects", "example-neural-field", "params"),
    ]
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
