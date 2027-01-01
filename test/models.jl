# Model files, kernels, and the parameter file (src/models)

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

@testset "project defaults: excitation reaches further than inhibition" begin
    longer(p, lo, hi) =
        min(lo(p["sigmaEE"]), lo(p["sigmaIE"])) >= max(hi(p["sigmaEI"]), hi(p["sigmaII"]))
    for project in readdir(joinpath(ROOT, "projects"); join=true)
        for f in files_in(joinpath(project, "models"))
            p = model_params(load_model(f))
            hasproperty(p, :sigmaEE) &&
                @test min(p.sigmaEE, p.sigmaIE) > max(p.sigmaEI, p.sigmaII)
        end
        # no draw from a search can break it either
        for f in files_in(joinpath(project, "params")), section in ("sample", "sim_sample")
            endswith(f, ".toml") && !startswith(basename(f), "bank") || continue
            ranges = get(get(Forca.TOML.parsefile(f), section, Dict()), "ranges", Dict())
            haskey(ranges, "sigmaEE") && @test longer(ranges, first, last)
        end
    end
end

@testset "kernels against their integrals" begin
    # Ŵ(k, λ) = 2 ∫₀^∞ w(x) e^{-λx/c} cos(kx) dx, by Simpson's rule
    function integral(f, b; n=20000)
        h = b / n
        weight(i) =
            if i in (0, n)
                1
            elseif isodd(i)
                4
            else
                2
            end
        return h / 3 * sum(weight(i) * f(i * h) for i in 0:n)
    end
    w(kind, x, σ) =
        if kind == :exponential
            exp(-x / σ) / 2σ
        else
            (x / σ - 1) * exp(-x / σ) / σ
        end
    for kind in (:exponential, :wizard_hat),
        (σ, c, k, λ) in ((1.3, 0.5, 0.9, 0.1 + 0.4im), (0.7, 2.0, 3.0, 0.2 - 1.0im))

        exact = 2integral(x -> w(kind, x, σ) * exp(-λ * x / c) * cos(k * x), 45σ)
        @test Forca.evaluate_transfer(kernel_transfer(kind, σ, c, k), λ) ≈ exact atol = 1e-9
    end
end

@testset "kernels" begin
    for kind in (:exponential, :wizard_hat), k in (0.0, 0.7, 2.0)
        tf = kernel_transfer(kind, 1.3, 0.5, k)
        A, b, c = realize(tf...)
        for λ in (0.3 + 0.2im, -0.1 + 1.5im)
            @test dot(c, (λ * I - A) \ b) ≈ Forca.evaluate_transfer(tf, λ)
        end
        # no delays: the number equals the delayed transfer at λ = 0
        @test kernel_transfer(kind, 1.3, Inf, k) ≈ Forca.evaluate_transfer(tf, 0.0)
    end
    @test kernel_weight(:exponential) == 1.0 && kernel_weight(:wizard_hat) == 0.0
end

@testset "general default parameter file" begin
    cfg = load_config(joinpath(ROOT, "params", "default.toml"))
    @test startswith(cfg["_model"].file, joinpath(ROOT, "examples"))
    @test only(find_steady_states(cfg["_model"], model_params(cfg))) ≈ [1.0, 1.5] atol =
        1e-8
    # every parameter it names belongs to its model
    names = String.(cfg["_model"].parameter_names)
    @test issubset(
        [
            cfg["continuation"]["param1"],
            cfg["continuation"]["param2"],
            cfg["sweep"]["param3"],
        ],
        names,
    )
    @test issubset(
        union(keys(cfg["sample"]["ranges"]), keys(cfg["sim_sample"]["ranges"])), names
    )
end

@testset "parameter file and overrides" begin
    cfg = load_config(GAP_II; results_root=mktempdir())
    p0 = model_params(cfg)
    @test cfg["_model"].name == "gap-ii"
    cfg2 = load_config(
        GAP_II; overrides=["kappavI=$(p0.kappavI + 0.25)", "continuation.range1=[-1.0,1.0]"]
    )
    @test model_params(cfg2).kappavI ≈ p0.kappavI + 0.25
    @test cfg2["continuation"]["range1"] == [-1.0, 1.0]
    @test_throws ErrorException load_config(GAP_II; overrides=["notaparameter=1"])
    # one of the sampling ranges, the others as in the file
    cfg4 = load_config(
        GAP_II; overrides=["sample.ranges.etaE=[2,4]", "sample.ranges.c=5,8"]
    )
    @test cfg4["sample"]["ranges"] ==
        merge(cfg["sample"]["ranges"], Dict("etaE" => [2, 4], "c" => [5, 8]))
    # model swap and kernel override from the command line
    cfg3 = load_config(
        GAP_II; overrides=["model=gap-all", "field.kernel=gaussian", "c=inf"]
    )
    @test cfg3["_model"].name == "gap-all"
    @test all(i -> i.kernel == :gaussian, cfg3["_model"].inputs)
    @test model_params(cfg3).weight_PsiEE == 1.0
    # gap-ii asks for non-negative kernels, so no wizard hat
    @test_throws ErrorException load_config(GAP_II; overrides=["field.kernel=wizard_hat"])
    m2 = model("gap-ii")
    @test_throws ErrorException set_kernel!(m2, "wizard_hat"; input="PsiEE")
    @test m2.inputs[1].kernel == :exponential
    # any other model takes every kernel, however many sources its inputs have
    @test model("delayed-neural-field").inputs[1].kernel == :wizard_hat
    text = read(joinpath(NF, "models", "gap-ii.yaml"), String)
    free = load_model(tmp_model(replace(text, r"\n  nonnegative_kernels.*" => "")))
    @test m2.nonnegative_kernels && !free.nonnegative_kernels
    @test all(i -> i.kernel == :wizard_hat, set_kernel!(free, "wizard_hat").inputs)
    @test_throws ErrorException load_model(
        tmp_model(
            replace(text, "nonnegative_kernels: true" => "nonnegative_kernels: maybe")
        ),
    )
    # params_used.toml reproduces the run
    dir = results_dir(cfg2, "test")
    again = load_config(joinpath(dir, "params_used.toml"))
    @test model_params(again) == model_params(cfg2)
end

@testset "parameter file in a folder with = in its name" begin
    file = joinpath(
        mkpath(joinpath(mktempdir(), "rabbits-foxes__m=1.2")), "params_used.toml"
    )
    cp(
        joinpath(ROOT, "projects", "example-rabbits-foxes", "params", "rabbits-foxes.toml"),
        file,
    )
    cfg = redirect_stdout(
        () -> Forca.config_from_args([file, "model=rabbits-foxes", "m=0.3"]), devnull
    )
    @test cfg["_source"] == file && model_params(cfg).m == 0.3
end
