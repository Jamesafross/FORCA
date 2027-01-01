# Onset curves in two parameters (src/continuation/two_par)

@testset "two-par: Turing curve of a neural field" begin
    # u' = -u + A w ⊗ f(u) with a balanced kernel: u = 0 is the uniform state, and it
    # loses stability to a static pattern where β f (1 - f) A W(k_c) = 1, f = 1/(1 +
    # exp(βh))
    ring = load_model(RING_MODEL)
    p = model_params(ring; beta=0.7, h=0.75)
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

@testset "two parameters along a line" begin
    line = ParameterLine((:a, :b), (0.0, 1.0), (2.0, 5.0))
    p = LinkedParameters((a=0.5, b=9.0, c=3.0), line)
    q = Forca.set_param(p, "a", 1.0)
    @test (q.a, q.b, q.c) == (1.0, 3.0, 3.0) && merge(p, (c=Inf,)).b == 9.0
    @test Forca._nearest_on_line(line, (1.0, 3.0)) == (1.0, true)
    v, on = Forca._nearest_on_line(line, (1.0, 5.0))
    @test v == 1.5 && !on
    @test_throws "does not move" ParameterLine((:a, :b), (1.0, 0.0), (1.0, 2.0))

    dir = mktempdir()
    # a Hopf point at a + 2b = 0, with cycles of radius sqrt(a + 2b)
    write(
        joinpath(dir, "h.yaml"),
        """
name: h
parameters: {a: -1.0, b: 0.0}
variables:
  x: [-1.5, 1.5]
  y: [-1.5, 1.5]
equations:
  x: (a + 2*b)*x - y - x*(x^2 + y^2)
  y: x + (a + 2*b)*y - y*(x^2 + y^2)
record: [x]
""",
    )
    write(
        joinpath(dir, "h.toml"),
        "model = \"h.yaml\"\n[continuation]\nvary = \"a,b\"\ndsmax_po = 0.05\nmax_steps_po = 60\n",
    )
    run_h(ov...) = run_continue(
        load_config(
            joinpath(dir, "h.toml");
            overrides=collect(ov),
            results_root=joinpath(dir, "results"),
        ),
        :all,
    )
    # b = (a + 1)/4: a + 2b = 0 at a = -1/3
    found = run_h("continuation.line=[-1.0,0.0,1.0,0.5]")
    f = only(found.followed)
    @test f.point.name == "H1"
    @test f.point.onset.param ≈ -1 / 3 atol = 1e-7
    @test found.set == -1.0 && found.set_on_line
    c = f.cycle
    @test maximum(c.values) > 0
    @test all(isapprox.(c.high[:, 1] .^ 2, 1.5 .* c.values .+ 0.5; atol=5e-3))
    out = results_dir(
        load_config(
            joinpath(dir, "h.toml");
            overrides=["continuation.line=[-1.0,0.0,1.0,0.5]"],
            results_root=joinpath(dir, "results"),
        ),
        "continue-all",
    )
    @test read(joinpath(out, "line.csv"), String) == "a,b\n-1.0,0.0\n1.0,0.5\n"
    @test occursin("b = 0.166667", read(joinpath(out, "summary.txt"), String))
    @test !run_h("continuation.line=[-1.0,0.5,1.0,0.5]").set_on_line
    @test_throws "four numbers" run_h("continuation.line=[1.0,2.0]")
    @test_throws "two parameters" run_h(
        "continuation.line=[-1.0,0.0,1.0,0.5]", "continuation.vary=a"
    )

    # the range of a kernel, conduction delays and all: the onset is where the peak growth
    # is zero at both values, and a line along one parameter is the same as moving that one
    # alone
    ring(ov...) = load_config(
        joinpath(NF, "params", "neural-field-turing.toml");
        overrides=["continuation.set=bank:stripes", "continuation.from=T1", ov...],
        results_root=dir,
    )
    slanted = run_continue(
        ring("continuation.vary=etaE,sigmaIE", "continuation.line=[2.0,4.0,9.0,7.5]"),
        :pattern,
    )
    d = check_results(slanted)
    @test all(q["param2"] ≈ 4 + (q["param"] - 2) / 2 for q in values(d["points"]))
    t = only(filter(f -> f.point.name == "T1", slanted.followed)).point.onset
    m, p, L, _ = Forca.load_set(ring(), "continuation")
    here = merge(p, (etaE=t.param, sigmaIE=second_value(slanted.line, t.param)))
    @test here.sigmaIE ≈ 4 + (t.param - 2) / 2
    @test abs(Forca.mode_peaks(L, t.state, here; continuous_k=true)[:turing].growth) < 1e-7
    along = steady_branches(
        L,
        LinkedParameters(
            p, ParameterLine((:etaE, :sigmaIE), (2.0, p.sigmaIE), (9.0, p.sigmaIE))
        ),
        "etaE",
        (2.0, 9.0),
    )
    alone = steady_branches(L, p, "etaE", (2.0, 9.0))
    @test [o.param for b in along for o in b.onsets] ≈ [o.param for b in alone for o in b.onsets]
end

@testset "curves in two parameters do not jump or get lost (Wilson–Cowan)" begin
    # The fold curve used to jump to its other half next to the cusp, and was lost where
    # Newton ran away and its linear equations became singular
    cfg = load_config(joinpath(ROOT, "examples", "params", "wilson-cowan.toml"))
    m, defaults = cfg["_model"], Forca.continuation_settings(cfg)
    settings = Forca.setproperties(defaults; periodic_orbits=false)
    curves(change) = explore(
        m,
        model_params(m; change...);
        param1="P",
        range1=(0.0, 2.5),
        param2="Q",
        range2=(-2.0, 1.0),
        settings,
    )
    cusps = Float64[]
    for change in ((Q=0.3,), (Q=-0.5,), (c3=16.0,), (c1=17.0,), (c2=10.5,))
        r = curves(change)
        c = only(r.folds)
        @test only(r.hopfs) isa Any
        @test count(s -> s.type == :cusp, c.specialpoint) == 1
        # both halves are followed to the end of the range
        @test all(s.param ≈ -2.0 for s in c.specialpoint if s.type == :endpoint)
        push!(cusps, only(s.param for s in c.specialpoint if s.type == :cusp))
        gaps = hypot.(diff(c.P), diff(c.param))
        @test maximum(gaps) < 3 * settings.dsmax
    end
    # the cusp in (P, Q) does not depend on the Q the curve was found at
    @test cusps[1] ≈ cusps[2] atol = 1e-4
end
