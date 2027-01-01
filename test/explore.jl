# Sampling parameter space and the bank of parameter sets (src/explore)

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
    # simulate_field.set: pick a set by label and number from the newest file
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

@testset "rounded sampling and the set bank" begin
    names, X = draw_sets(Dict("a" => (0.02, 1.0), "b" => (-3.0, 5.0)); n=50, decimals=2)
    @test names == ["a", "b"]
    @test all(x -> round(x; digits=2) == x, X)
    @test all(0.02 .<= X[:, 1] .<= 1.0) && all(-3.0 .<= X[:, 2] .<= 5.0)
    _, Xr = draw_sets(Dict("a" => (0.0, 1.0)); n=20, decimals=-1)
    @test any(x -> round(x; digits=3) != x, Xr)

    dir = mktempdir()
    pf = joinpath(dir, "p.toml")
    cp(GAP_II, pf)
    cfg = load_config(pf; overrides=["etaE=2.5"], results_root=joinpath(dir, "results"))
    e = bank_add!(cfg; name="first", note="a note")
    @test bank_file(cfg) == joinpath(dir, "bank.local.toml") && isfile(bank_file(cfg))
    @test shared_bank_file(cfg) == joinpath(dir, "bank.toml") &&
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
    @test isfile(joinpath(sdir, "sets_by_regime.toml")) &&
        load_regime_sets(joinpath(sdir, "sets_by_regime.toml"))["hopf+turing"][1]["a"] ==
          0.1
    cfg2 = load_config(pf; overrides=["kappavI=0.3"], results_root=joinpath(dir, "results"))
    use_bank_entry!(cfg2, "first")
    # the override still applies
    @test model_params(cfg2).etaE == 2.5 && model_params(cfg2).kappavI == 0.3
    @test occursin("first", sprint(io -> list_bank(cfg2; io)))
    @test_throws ErrorException bank_entry(cfg2, "missing")
    # shared examples: read, never written; a run of one is recorded in your bank
    save_bank(
        joinpath(dir, "bank.toml"),
        Dict(
            "example" => Dict{String,Any}(
                "model" => relpath(
                    joinpath(
                        ROOT,
                        "projects",
                        "example-neural-field",
                        "models",
                        "gap-ii.yaml",
                    ),
                    dir,
                ),
                "label" => "x",
                "note" => "",
                "parameters" => Dict("etaE" => 1.25),
                "runs" => Any[],
            ),
        ),
    )
    shared_before = read(joinpath(dir, "bank.toml"), String)
    @test bank_entry(cfg2, "example")[2] == joinpath(dir, "bank.toml")
    @test_throws ErrorException bank_add!(cfg; name="example")
    Forca.bank_record_run!(
        cfg2,
        "example",
        Dict{String,Any}("end_state" => "steady", "n_x" => 64, "t_end" => 10.0),
    )
    @test read(joinpath(dir, "bank.toml"), String) == shared_before
    @test length(load_bank(bank_file(cfg2))["example"]["runs"]) == 1
    # your copy now shadows it
    @test !occursin("[example]", sprint(io -> list_bank(cfg2; io)))
    # a renamed shared set: the old name still works, and the runs recorded under it
    # move to the new one
    renamed = load_bank(joinpath(dir, "bank.toml"))
    renamed["example-new"] = merge(
        pop!(renamed, "example"), Dict("old_names" => ["example"])
    )
    save_bank(joinpath(dir, "bank.toml"), renamed)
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
    nfcfg = load_config(joinpath(NF, "params", "neural-field-turing.toml"))
    for (name, entry) in load_bank(shared_bank_file(nfcfg))
        c = deepcopy(nfcfg)
        use_bank_entry!(c, name)
        # each set brings its own model
        @test c["_model"].name == first(splitext(basename(entry["model"])))
    end
end
