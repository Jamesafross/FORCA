# The bank of parameter sets (src/explore/bank.jl)

@testset "rounded sampling and the set bank" begin
    names, X = draw_sets(Dict("a" => (0.02, 1.0), "b" => (-3.0, 5.0)); n=50, decimals=2)
    @test names == ["a", "b"]
    @test all(x -> round(x; digits=2) == x, X)
    @test all(0.02 .<= X[:, 1] .<= 1.0) && all(-3.0 .<= X[:, 2] .<= 5.0)
    _, Xr = draw_sets(Dict("a" => (0.0, 1.0)); n=20, decimals=-1)
    @test any(x -> round(x; digits=3) != x, Xr)

    dir = mktempdir()
    pf = joinpath(dir, "p.settings.yaml")
    cp(GAP_II, pf)
    cfg = load_config(pf; overrides=["etaE=2.5"], results_root=joinpath(dir, "results"))
    e = bank_add!(cfg; name="first", note="a note")
    @test bank_file(cfg) == joinpath(dir, "bank.local.yaml") && isfile(bank_file(cfg))
    @test shared_bank_file(cfg) == joinpath(dir, "bank.yaml") &&
        !isfile(shared_bank_file(cfg))
    @test e["parameters"]["etaE"] == 2.5 && e["note"] == "a note" && !isempty(e["label"])
    @test_throws ErrorException bank_add!(cfg; name="first")
    @test_throws ErrorException bank_add!(cfg; name="bad name")
    # same set, another name
    @test_throws ErrorException bank_add!(cfg; name="second")
    # only 0.0 and 0.01 possible
    _, Xd = draw_sets(Dict("a" => (0.0, 0.01)); n=30, decimals=2)
    @test size(Xd, 1) == 2
    @test keeps_label("hopf+turing", ["turing"]) &&
        keeps_label("short_wave+turing_hopf", ["turing", "turing_hopf"])
    @test !keeps_label("hopf+short_wave", ["turing", "turing_hopf"]) &&
        keeps_label("hopf", String[])
    # regroup an existing samples.csv with another keep
    sdir = joinpath(dir, "results", "p", "sample")
    mkpath(sdir)
    write(
        joinpath(sdir, "samples.csv"),
        "a,b,label,n_states,n_stable,growth,omega,k\n0.1,0.2,hopf+turing,1,0,0.1,0.2,1\n0.3,0.4,hopf,1,0,0.1,0.2,0\n0.5,0.6,turing,1,0,0.1,0,1\n",
    )
    gcfg = load_config(
        pf; overrides=["sample.keep=[turing]"], results_root=joinpath(dir, "results")
    )
    groups = run_regroup(gcfg)
    @test sort(collect(keys(groups))) == ["hopf+turing", "turing"] &&
        groups["turing"][1]["b"] == 0.6
    @test isfile(joinpath(sdir, "sets_by_regime.yaml")) &&
        load_regime_sets(joinpath(sdir, "sets_by_regime.yaml"))["hopf+turing"][1]["a"] ==
          0.1
    cfg2 = load_config(pf; overrides=["kappavI=0.3"], results_root=joinpath(dir, "results"))
    use_bank_entry!(cfg2, "first")
    # the override still applies
    @test model_params(cfg2).etaE == 2.5 && model_params(cfg2).kappavI == 0.3
    @test occursin("first", sprint(io -> list_bank(cfg2; io)))
    @test_throws ErrorException bank_entry(cfg2, "missing")
    # shared examples: read, never written; a run of one is recorded in your bank
    save_bank(
        joinpath(dir, "bank.yaml"),
        Dict(
            "example" => Dict{String,Any}(
                "model" => relpath(model_file("gap-ii"), dir),
                "label" => "x",
                "note" => "",
                "parameters" => Dict("etaE" => 1.25),
                "runs" => Any[],
            ),
        ),
    )
    shared_before = read(joinpath(dir, "bank.yaml"), String)
    @test bank_entry(cfg2, "example")[2] == joinpath(dir, "bank.yaml")
    @test_throws ErrorException bank_add!(cfg; name="example")
    Forca.bank_record_run!(
        cfg2,
        "example",
        Dict{String,Any}("end_state" => "steady", "n_x" => 64, "t_end" => 10.0),
    )
    @test read(joinpath(dir, "bank.yaml"), String) == shared_before
    @test length(load_bank(bank_file(cfg2))["example"]["runs"]) == 1
    # your copy now shadows it
    @test !occursin("[example]", sprint(io -> list_bank(cfg2; io)))
    # a renamed shared set: the old name still works, and the runs recorded under it
    # move to the new one
    renamed = load_bank(joinpath(dir, "bank.yaml"))
    renamed["example-new"] = merge(
        pop!(renamed, "example"), Dict("old_names" => ["example"])
    )
    save_bank(joinpath(dir, "bank.yaml"), renamed)
    @test current_set_name(cfg2, "example") == "example-new" &&
        current_set_name(cfg2, "first") == "first"
    use_bank_entry!(cfg2, "example")
    @test model_params(cfg2).etaE == 1.25
    listed = sprint(io -> list_bank(cfg2; io))
    @test occursin("example-new", listed) && !occursin("example ", listed)
    Forca.bank_record_run!(
        cfg2,
        "example",
        Dict{String,Any}("end_state" => "steady", "n_x" => 128, "t_end" => 10.0),
    )
    mine = load_bank(bank_file(cfg2))
    @test !haskey(mine, "example") &&
        [r["n_x"] for r in mine["example-new"]["runs"]] == [64, 128]
    # your own set that has the old name but other values stays yours
    save_bank(
        bank_file(cfg2),
        merge(
            mine,
            Dict(
                "example" => merge(
                    deepcopy(mine["example-new"]),
                    Dict("parameters" => Dict("etaE" => 7.0)),
                ),
            ),
        ),
    )
    @test current_set_name(cfg2, "example") == "example" &&
        bank_entry(cfg2, "example")[1]["parameters"]["etaE"] == 7.0
    save_bank(bank_file(cfg2), mine)
    # import an old bank file (e.g. a bank.toml with your own sets) into your bank
    old = joinpath(mktempdir(), "old.toml")
    save_bank(
        old,
        Dict(
            "mine" => Dict{String,Any}(
                "model" => "../models/gap-ii.yaml",
                "label" => "y",
                "note" => "n",
                "parameters" => Dict("etaE" => 3.5),
                "runs" => Any[],
            ),
        ),
    )
    @test bank_import!(cfg2, old) == ["mine"]
    use_bank_entry!(cfg2, "mine")
    @test model_params(cfg2).etaE == 3.5 && cfg2["_model"].name == "gap-ii"
    # the project's shared bank loads and its sets are usable
    nfcfg = load_config(settings_file("neural-field-turing"))
    for (name, entry) in load_bank(shared_bank_file(nfcfg))
        c = deepcopy(nfcfg)
        use_bank_entry!(c, name)
        # each set brings its own model
        @test c["_model"].name == Forca.CLI.short_name(entry["model"])
    end
end

@testset "your bank of Forca 0.1, in TOML" begin
    # next to the settings file, or left behind in params/
    for place in (".", "params")
        dir = mktempdir()
        write(joinpath(dir, "a.settings.yaml"), "model: gap-ii\n")
        cfg = load_config(joinpath(dir, "a.settings.yaml"); results_root=dir)
        set = Dict{String,Any}(
            "model" => "../models/gap-ii.yaml",
            "label" => "hopf",
            "note" => "kept",
            "parameters" => Dict("etaE" => 3.5),
            "runs" => Any[],
        )
        gone = merge(set, Dict("model" => "../models/deleted.yaml", "note" => "model gone"))
        old = normpath(joinpath(dir, place, "bank.local.toml"))
        save_bank(old, Dict("mine" => set, "lost" => gone))
        before = read(old, String)
        file = bank_file(cfg)
        @test file == joinpath(dir, "bank.local.yaml") && !isfile(file)
        @test bank_entry(cfg, "mine")[1]["parameters"] == Dict("etaE" => 3.5)
        # says where they are
        @test occursin(old, sprint(io -> list_bank(cfg; io)))
        # the first run that is saved brings all of them along, and the old file stays
        run = Dict{String,Any}("end_state" => "hopf", "n_x" => 64, "t_end" => 10.0)
        Forca.bank_record_run!(cfg, "mine", run)
        @test read(old, String) == before
        now = load_bank(file)
        @test only(now["mine"]["runs"]) == run && now["mine"]["note"] == "kept"
        @test now["lost"]["note"] == "model gone"
        @test basename(now["lost"]["model"]) == "deleted.yaml"
        use_bank_entry!(cfg, "mine")
        @test model_params(cfg).etaE == 3.5
    end
    # a shared bank, and a file that the settings name, stay as they are
    dir = mktempdir()
    write(joinpath(dir, "a.settings.yaml"), "model: gap-ii\nbank:\n  file: own.toml\n")
    write(joinpath(dir, "bank.toml"), "[x]\nmodel = \"gap-ii.yaml\"\n")
    cfg = load_config(joinpath(dir, "a.settings.yaml"); results_root=dir)
    @test shared_bank_file(cfg) == joinpath(dir, "bank.toml")
    save_bank(bank_file(cfg), Dict("y" => Dict("note" => "n")))
    @test Forca.TOML.parsefile(joinpath(dir, "own.toml")) ==
        Dict("y" => Dict("note" => "n"))
end
