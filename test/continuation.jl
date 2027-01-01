# forca continue, forca onset, and static patterns (src/continuation)

@testset "continuation" begin
    m = load_model(tmp_model(FOLD_MODEL))
    res = explore(
        m,
        model_params(m);
        param1="mu",
        range1=(-1.0, 1.0),
        settings=ContinuationSettings(n_seeds=3, periodic_orbits=false, max_steps=400),
    )
    # a fold is reported as a fold (LP), not as a branch point
    sps = [sp for br in res.equilibria for sp in br.specialpoint if sp.type in (:fold, :bp)]
    @test !isempty(sps) && all(sp -> sp.type == :fold && abs(sp.param) < 1e-3, sps)
    # ... while a pitchfork stays a branch point
    m = load_model(joinpath(MODELS, "pitchfork.yaml"))
    res = explore(
        m,
        model_params(m);
        param1="mu",
        range1=(-1.0, 1.0),
        settings=ContinuationSettings(n_seeds=3, periodic_orbits=false, max_steps=400),
    )
    sps = [sp for br in res.equilibria for sp in br.specialpoint if sp.type in (:fold, :bp)]
    @test !isempty(sps) && all(sp -> sp.type == :bp && abs(sp.param) < 1e-3, sps)
    # Hopf point of the neural mass model, found by BifurcationKit too
    cfg = load_config(GAP_II)
    m, p = cfg["_model"], model_params(cfg)
    res = explore(
        m,
        set_param(p, :etaI, -15.0);
        param1="etaI",
        range1=(-20.0, -10.0),
        settings=ContinuationSettings(n_seeds=1, periodic_orbits=false, max_steps=300),
    )
    hopfs = [
        sp.param for br in res.equilibria for sp in br.specialpoint if sp.type == :hopf
    ]
    @test any(h -> isapprox(h, -14.0206; atol=1e-3), hopfs)
end

@testset "XPP-style diagram data" begin
    m = load_model(joinpath(MODELS, "hopf.yaml"))
    res = explore(
        m,
        model_params(m);
        param1="mu",
        range1=(-1.0, 1.0),
        param2="l1",
        range2=(-1.0, 1.0),
        settings=ContinuationSettings(
            n_seeds=2, po_mesh=(20, 4), max_steps_po=60, max_steps_codim2=100
        ),
    )
    dir = mktempdir()
    save_continuation(res, dir)
    d = diagram_data(dir, DiagramSettings(y="x"))
    @test d.param1 == "mu" && d.param2 == "l1"
    # the focus is stable for mu < 0 and unstable for mu > 0
    @test any(sg -> sg.stable && all(<=(1e-6), sg.x), d.segments)
    @test any(sg -> !sg.stable && all(>=(-1e-6), sg.x), d.segments)
    @test any(q -> q.label == "HB" && abs(q.x) < 1e-4, d.points)
    # supercritical: stable cycles of amplitude √mu, drawn at max and min
    o = only(d.orbits)
    @test any(o.stable)
    @test maximum(o.y) ≈ 1.0 atol = 0.05
    @test minimum(o.y) ≈ -1.0 atol = 0.05
    amp = diagram_data(dir, DiagramSettings(y="x", orbits="amplitude"))
    @test all(>=(0), only(amp.orbits).y)
    @test any(q -> q.label == "GH", d.points2)
    @test_throws ErrorException diagram_data(dir, DiagramSettings(y="z"))
end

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

@testset "static patterns: branch, folds, stability" begin
    # one population, u' = -u + w ⊗ f(u): weakly nonlinear theory says which way the
    # pattern branches off
    ring = load_model(tmp_model("""
    name: ring
    parameters:
      beta: 1.0
      h: 0.0
      A: -8.0   # Ŵ < 0 for this kernel, so A < 0 excites wavelengths near 2π sigma
      sigma: 1.0
    variables:
      u: [-3.0, 3.0]
    equations:
      u: -u + A*Psi
    field:
      inputs:
        Psi:
          source: 1/(1 + exp(-beta*(u - h)))
          kernel: wizard_hat
          scale: sigma
    record: [u]
    """))
    W(k) = -8.0 * kernel_transfer(:wizard_hat, 1.0, Inf, k)
    outcomes = map((0.0, 1.5)) do h
        p = model_params(ring; h, beta=0.9)
        L = field_level(ring, field_settings(ring, p; k_max=6.0, n_k=60))
        o = only(
            filter(o -> o.type == :turing, find_onsets(L, p, "beta", [0.0], (0.2, 1.0)))
        )
        # f and its derivatives at u = 0 (the uniform state: the kernel is balanced)
        f = 1 / (1 + exp(o.param * h))
        f1 = o.param * f * (1 - f)
        f2, f3 = o.param^2 * f * (1 - f) * (1 - 2f) / 2,
        o.param^3 * f * (1 - f) * (1 - 6f + 6f^2) / 6
        @test f1 * W(o.k) ≈ 1 atol = 1e-8
        cubic = 0.75 * f3 + f2^2 * W(2o.k) / (1 - f1 * W(2o.k))
        br = follow_pattern(
            ring,
            p,
            "beta",
            o.param,
            o.k,
            o.state,
            (0.2, 0.9);
            unstable_above=o.unstable_above,
            scale=0.05,
        )
        @test br.subcritical == (cubic > 0)
        # the branch solves the equations, and its tangent spectrum has the sliding mode
        q = br.points[end]
        @test maximum(
            abs,
            pattern_residual(
                ring,
                Forca.set_param(p, "beta", q.param),
                HalfWave(o.k, size(q.U, 1) - 1),
                q.U,
            ),
        ) < 1e-9
        pattern_stability!(br, L, p)
        (; br, cubic, p)
    end
    @test sort([x.cubic > 0 for x in outcomes]) == [false, true]
    for x in outcomes
        r = bistable_ranges(x.br)
        if !x.br.subcritical
            @test isempty(r)
            continue
        end
        @test length(r) == 1 && r[1][2] == x.br.onset && r[1][1] == only(x.br.folds)
        # simulate inside the range: the pattern stays, and the same shape made small
        # dies out
        β = (r[1][1] + r[1][2]) / 2
        q = argmin(q -> abs(q.param - β), filter(q -> q.growth < 0, x.br.points))
        pv, H = Forca.set_param(x.p, "beta", q.param), size(q.U, 1) - 1
        F = field_rhs(ring, pv, RingGrid(2π / x.br.k, 2H))
        u0 = q.U[[1:(H + 1); H:-1:2], 1]
        stay, die = (
            Forca.ODE.solve(
                Forca.ODE.ODEProblem(F, a .* u0, (0.0, 5000.0)),
                Forca.ODE.Tsit5();
                reltol=1e-8,
                abstol=1e-10,
            ).u[end] for a in (1.05, 0.05)
        )
        @test maximum(abs, stay .- u0) < 1e-3 * maximum(abs, u0)
        @test maximum(abs, die) < 1e-3 * maximum(abs, u0)
    end
end
