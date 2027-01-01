# Parameter files, overrides and defaults (src/models/config.jl)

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

@testset "parameter files of Forca 0.1" begin
    file = joinpath(mktempdir(), "old.toml")
    write(
        file,
        """
        model = "gap-ii"
        [simulate_field]
        t_end = 1.0
        n_x = 32
        [simulate_space]
        t_end = 3.0
        [field_scan]
        n1 = 7
        """,
    )
    cfg = load_config(file; overrides=["simulate_field.k=1.5"])
    @test cfg["simulate_space"] == Dict("t_end" => 3.0, "n_x" => 32, "k" => 1.5)
    @test cfg["instabilities"] == Dict("n1" => 7)
    @test !haskey(cfg, "simulate_field") && !haskey(cfg, "field_scan")
    for (old, new) in ("mass" => "point", "field" => "space")
        @test Forca.level_from_config(cfg, old).name ==
            Forca.level_from_config(cfg, new).name
    end
    @test_throws "point" Forca.level_from_config(cfg, "line")
    @test simulate_field === simulate_space && run_field === run_instabilities
end
