# forca continue two-par: onset curves in two parameters

@testset "two-par: Turing curve of a neural field" begin
    # u' = -u + A w ⊗ f(u) with a balanced kernel: u = 0 is the uniform state, and it
    # loses stability to a static pattern where β f (1 - f) A W(k_c) = 1, f = 1/(1 +
    # exp(βh))
    ring = load_model(tmp_model("""
    name: ring
    parameters:
      beta: 0.7
      h: 0.75
      A: -8.0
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
    p = model_params(ring)
    L = field_level(ring, field_settings(ring, p; k_max=6.0, n_k=60))
    map = two_parameter_curves(L, p, [0.0], ("beta", "h"), (0.2, 0.9), (0.0, 1.5))
    turing = only(c for c in map.curves if c.type == :turing)
    @test length(turing.points) > 10 && all(==("edge"), turing.ends)
    for q in turing.points
        β, h = q.p
        f = 1 / (1 + exp(β * h))
        @test β * f * (1 - f) * -8.0 * kernel_transfer(:wizard_hat, 1.0, Inf, q.k) ≈ 1 atol =
            1e-7
    end
    # from one edge of the box to another
    @test any(
        q ->
            isapprox(q.p[2], 0.0; atol=1e-9) ||
            isapprox(q.p[2], 1.5; atol=1e-9) ||
            isapprox(q.p[1], 0.2; atol=1e-9),
        turing.points[[1, end]],
    )
    @test map.set == (0.7, 0.75) && map.names == ("beta", "h")
    # the fold of the static patterns, where the onset is subcritical (large h): the same as
    # following the pattern row by row; it ends on the Turing curve where the onset turns
    # supercritical
    p2 = Forca.set_param(p, "h", 2.0)
    sub = two_parameter_curves(L, p2, [0.0], ("beta", "h"), (0.2, 1.2), (0.0, 2.5))
    fold = only(filter(c -> c.type == :pattern_fold, sub.curves))
    @test "meets Turing" in fold.ends
    # the regions: past the Turing curve the uniform state grows into a pattern; between it
    # and the fold, both are stable
    @test issubset(["Turing", "Bistability", "Uniform state"], sub.regions.names)
    @test size(sub.regions.index) == (length(sub.regions.ys), length(sub.regions.xs)) &&
        all(>(0), sub.regions.index)
    @test isempty(sub.warnings)
    # a box too narrow to reach the fold: no saddle-node curve, a warning, and no claim that
    # only the uniform state is stable
    onset(c) = c.points[argmin([abs(q.p[2] - 1.5) for q in c.points])].p
    T, F = onset(only(filter(c -> c.type == :turing, sub.curves))), onset(fold)
    gap = T[1] - F[1]
    narrow = two_parameter_curves(
        L,
        merge(p, (beta=T[1], h=T[2])),
        [0.0],
        ("beta", "h"),
        (T[1] - 0.2gap, T[1] + 0.2gap),
        (T[2] - 0.02, T[2] + 0.02),
    )
    @test !any(c -> c.type == :pattern_fold, narrow.curves) &&
        occursin("had not turned round", only(narrow.warnings))
    @test "Perhaps bistable" in narrow.regions.names &&
        !("Uniform state" in narrow.regions.names)
    @test occursin("\nWarning: T1: ", sprint(Forca.describe_two_par, narrow))
    dt = only(q for q in sub.points if q.label == "DT")
    @test 1.0 < dt.p[2] < 1.5
    # above, the Turing curve has turned back: no onset in the row
    low = filter(q -> q.p[2] < 1.6, fold.points)
    @test length(low) > 5
    for q in low[[2, cld(end, 2), end]]
        β, h = q.p
        os = filter(
            o -> o.type == :turing,
            Forca.find_onsets(
                L, Forca.set_param(p, "h", h), "beta", [0.0], (0.2, 3.0); n_steps=80
            ),
        )
        o = os[argmin([abs(o.param - β) for o in os])]
        br = follow_pattern(
            ring,
            Forca.set_param(p, "h", h),
            "beta",
            o.param,
            o.k,
            o.state,
            (0.2, 3.0);
            unstable_above=o.unstable_above,
            scale=0.05,
        )
        @test any(f -> isapprox(f, β; atol=1e-6), br.folds)
    end
end

@testset "two-par from the command: Hopf curve and a cusp" begin
    dir = mktempdir()
    # the Hopf normal form with a second parameter: Hopf at μ = a
    write(
        joinpath(dir, "m.yaml"),
        """
name: m
parameters: {mu: -0.5, a: 0.0}
variables:
  x: [-1.0, 1.0]
  y: [-1.0, 1.0]
equations:
  x: (mu - a)*x - y - x^3
  y: x + (mu - a)*y - y^3
""",
    )
    write(joinpath(dir, "p.toml"), "model = \"m.yaml\"\n[steady_states]\nn_starts = 20\n")
    cfg = load_config(
        joinpath(dir, "p.toml");
        results_root=joinpath(dir, "results"),
        overrides=[
            "continuation.vary=mu,a",
            "continuation.range=[-1,1]",
            "continuation.range2=[-0.4,0.4]",
        ],
    )
    map = only(run_two_par(cfg))
    h = only(map.curves)
    @test h.type == :hopf &&
        h.name == "H1" &&
        all(q -> isapprox(q.p[1], q.p[2]; atol=1e-8), h.points)
    @test extrema(q.p[2] for q in h.points) == (-0.4, 0.4)
    @test Set(map.regions.names) == Set(["Steady state stable", "Oscillation (Hopf)"])
    rg = map.regions
    @test all(
        rg.names[rg.index[i, j]] == (x > y ? "Oscillation (Hopf)" : "Steady state stable")
        for (i, y) in enumerate(rg.ys), (j, x) in enumerate(rg.xs) if abs(x - y) > 0.03
    )
    out = results_dir(cfg, "continue-two-par")
    d = check_results(map)
    @test isequal(load_results(out), d) &&
        d["param2_name"] == "a" &&
        collect(keys(d["curves"])) == ["H1"] &&
        length(only(d["regions"])["region"]) == length(only(d["regions"])["param2"])
    @test all(
        f -> isfile(joinpath(out, f)),
        ("curves.csv", "points.csv", "summary.txt", "regions.csv"),
    )
    @test length(readlines(joinpath(out, "curves.csv"))) == length(h.points) + 1
    @test_throws ErrorException run_two_par(
        load_config(
            joinpath(dir, "p.toml");
            overrides=["continuation.vary=mu", "continuation.param2=mu"],
            results_root=dir,
        ),
    )

    # the cusp: x' = h + r x - x³ has folds on 27 h² = 4 r³, which meet at h = r = 0
    write(
        joinpath(dir, "cusp.yaml"),
        """
name: cusp
parameters: {h: 0.0, r: 1.0}
variables:
  x: [-3.0, 3.0]
equations:
  x: h + r*x - x^3
""",
    )
    write(
        joinpath(dir, "cusp.toml"),
        "model = \"cusp.yaml\"\n[continuation]\nvary = \"h,r\"\nrange = [-2.0, 2.0]\nrange2 = [-1.0, 2.0]\n",
    )
    map = only(
        run_two_par(
            load_config(joinpath(dir, "cusp.toml"); results_root=joinpath(dir, "results"))
        ),
    )
    fold = only(map.curves)
    @test fold.type == :fold &&
        all(q -> isapprox(27q.p[1]^2, 4q.p[2]^3; atol=1e-7), fold.points)
    @test extrema(q.p[1] for q in fold.points)[1] < -1 &&
        extrema(q.p[1] for q in fold.points)[2] > 1      # both folds, through the cusp
    cusp = only(q for q in map.points if q.label == "CP")
    @test all(abs.(cusp.p) .< 1e-3)
end

@testset "region numerals: fixed, and the same in the app" begin
    numeral, order = Forca.region_numerals([
        "Bulk oscillation", "Turing", "Zebra", "Apple", "Uniform state"
    ])
    @test numeral["Uniform state"] == "I" &&
        numeral["Turing"] == "III" &&
        numeral["Bulk oscillation"] == "V"
    @test numeral["Apple"] == "VIII" && numeral["Zebra"] == "IX"
    @test order == ["Uniform state", "Turing", "Bulk oscillation", "Apple", "Zebra"]
    app = read(joinpath(pkgdir(Forca), "app", "diagram.py"), String)
    table = match(r"REGION_NUMERALS = \{(.*?)\}"s, app).captures[1]
    @test Dict(m[1] => m[2] for m in eachmatch(r"\"([^\"]+)\": \"([IVX]+\??)\"", table)) ==
        Dict(Forca.REGION_NUMERALS)
end
