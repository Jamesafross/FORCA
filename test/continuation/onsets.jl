# Exact onsets of instabilities along a line (src/continuation/onset.jl)

@testset "exact onsets from a set" begin
    # Hopf normal form and fold: known answers, to 10 digits
    m = model("hopf")
    p = model_params(m; mu=-0.3)
    os = find_onsets(mass_level(m), p, "mu", zeros(n_variables(m)), (-1.0, 1.0); n_steps=20)
    @test length(os) == 1 &&
        os[1].type == :hopf &&
        os[1].unstable_above &&
        isempty(os[1].others)
    @test abs(os[1].param) < 1e-10

    m = load_model(tmp_model(FOLD_MODEL))
    p = model_params(m)
    os = find_onsets(mass_level(m), p, "mu", [1.0], (-1.0, 2.0); n_steps=20)
    @test length(os) == 1 && os[1].type == :fold && abs(os[1].param) < 1e-8

    # a Turing–Hopf onset: the solved point satisfies Re λ = 0 at a maximum over
    # continuous k
    cfg = load_config(
        joinpath(NF, "params", "neural-field-shunting.toml"); overrides=["etaE=0.4"]
    )
    m, p = cfg["_model"], model_params(cfg)
    L = field_level(m, field_settings(cfg))
    states = Forca.level_states(L, p)
    u = states[argmin([Forca.level_probe(L, u, p).growth for u in states])]
    o = first(
        filter(
            o -> o.type == :turing_hopf,
            find_onsets(L, p, "etaE", u, (0.2, 0.6); n_steps=20),
        ),
    )
    @test o.param ≈ 0.3126 atol = 5e-3
    pv = Forca.set_param(p, "etaE", o.param)
    growth(k) = real(dispersion(o.state, m, pv, FieldSettings([k]))[1])
    @test abs(growth(o.k)) < 1e-9
    @test growth(o.k) > growth(o.k - 1e-3) && growth(o.k) > growth(o.k + 1e-3)
    # the same onset on a k grid twice as fine
    L2 = field_level(m, field_settings(m, p; n_k=400))
    o2 = first(
        filter(
            o -> o.type == :turing_hopf,
            find_onsets(L2, p, "etaE", u, (0.2, 0.6); n_steps=20),
        ),
    )
    @test o2.param ≈ o.param atol = 1e-9
end

@testset "make onset from the bank" begin
    dir = mktempdir()
    pf = joinpath(dir, "shunting.toml")
    write_param_file(
        load_config(
            joinpath(NF, "params", "neural-field-shunting.toml"); overrides=["etaE=0.4"]
        ),
        pf,
    )
    cfg = load_config(pf; results_root=joinpath(dir, "results"))
    bank_add!(cfg; name="waves")
    cfg = load_config(
        pf;
        overrides=[
            "onset.set=bank:waves",
            "onset.vary=etaE",
            "onset.n_steps=20",
            "onset.range=[0.2,0.6]",
        ],
        results_root=joinpath(dir, "results"),
    )
    os = run_onset(cfg)
    @test any(o -> o.type == :turing_hopf && isapprox(o.param, 0.3126; atol=5e-3), os)
    out = joinpath(results_dir(cfg, "onset"))
    @test length(readlines(joinpath(out, "onsets.csv"))) == length(os) + 1
    @test model_params(load_config(joinpath(out, "onset_etaE.toml"))).etaE == os[1].param
    @test_throws ErrorException Forca.onset_settings(
        load_config(pf; overrides=["onset.varry=etaE"])
    )
end

@testset "exact onsets use the dimension of the field" begin
    onset(dim) = begin
        cfg = load_config(
            joinpath(NF, "params", "neural-field-shunting.toml");
            overrides=[
                "field.dimension=$dim", "etaE=0.4", "field.k_max=4.0", "field.n_k=30"
            ],
        )
        m, p, L, u = load_set(cfg, "onset")
        m,
        p,
        only(
            filter(
                o -> o.type == :turing_hopf,
                find_onsets(L, p, "etaE", u, (0.25, 0.5); n_steps=4),
            ),
        )
    end
    _, _, line = onset(1)
    m, p, sheet = onset(2)
    @test line.param ≈ 0.311884888 atol = 1e-8
    @test sheet.param ≈ 0.4544272712 atol = 1e-8
    # λ = iω solves the sheet's exact characteristic equation there
    C = Forca.SheetCharacteristic(sheet.state, m, Forca.set_param(p, "etaE", sheet.param))
    G, _ = Forca.characteristic(C, sheet.k, complex(0.0, sheet.ω))
    @test minimum(svdvals(G)) < 1e-8 * maximum(svdvals(G))
end

@testset "onsets where the steady state changes fast" begin
    # near etaE = -2 the uniform state climbs steeply, and the branch takes steps that
    # Newton cannot follow at once
    cfg = load_config(
        joinpath(NF, "params", "neural-field-sweep.toml");
        overrides=["continuation.set=bank:hysteresis", "field.n_k=60"],
    )
    m, p, L, u = Forca.load_set(cfg, "continuation")
    br = only(Forca.steady_branches(L, p, "etaE", (-10.0, 15.0)))
    found = sort([(o.param, o.type) for o in br.onsets])
    @test last.(found) == [:turing, :hopf, :hopf, :turing]
    @test first.(found) ≈ [-2.2024783, -2.0175133, 0.5765344, 3.4078186] atol = 1e-5
    # the cycles between the two Hopf points end where they meet the second one, not in a
    # false bifurcation of the steady state
    H2 = only(q for q in Forca.named_points([br]) if q.name == "H2")
    c = Forca.follow_cycle(L, p, "etaE", (-10.0, 15.0), H2, br)
    @test all(c.high .> c.low) && minimum(c.values) > -2.0176
    @test [e.type for e in c.events] == [:fold] && isapprox(c.events[1].value, 0.68; atol=2e-3)
    @test c.shrank && isempty(Forca._cycle_warning(c, "etaE", (-10.0, 15.0)))
    # the same in two parameters: every curve reaches the edge of the box, and the regions
    # beside the steep part have names
    map = two_parameter_curves(
        L, p, u, ("etaE", "sigmaIE"), (-10.0, 15.0), (1.5, 8.0); patterns=false
    )
    @test all(c -> all(==("edge"), c.ends), map.curves)
    @test all(
        c -> all(q -> any(isapprox.(q.p[2], (1.5, 8.0); atol=1e-9)), c.points[[1, end]]),
        map.curves,
    )
    @test !("uniform state gone" in map.regions.names) &&
        "Bulk oscillation" in map.regions.names
end
