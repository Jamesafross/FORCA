# forca continue pattern | cycle | all (src/continuation/branches.jl)

@testset "limit cycles and their multipliers" begin
    # Hopf normal form with a fifth-order term: r' = r (μ + r² - r⁴), so cycles have r² = (1
    # ± √(1 + 4μ))/2, a fold at μ = -1/4, and multiplier exp(2π (2r² - 4r⁴))
    dir = mktempdir()
    write(
        joinpath(dir, "m.yaml"),
        """
name: m
parameters: {mu: -0.1}
variables:
  x: [-1.5, 1.5]
  y: [-1.5, 1.5]
equations:
  x: mu*x - y + x*(x^2 + y^2) - x*(x^2 + y^2)^2
  y: x + mu*y + y*(x^2 + y^2) - y*(x^2 + y^2)^2
record: [x]
""",
    )
    write(
        joinpath(dir, "m.toml"),
        "model = \"m.yaml\"\n[continuation]\nparam1 = \"mu\"\nrange1 = [-0.4, 0.4]\ndsmax_po = 0.02\nmax_steps_po = 150\n",
    )
    cfg = load_config(joinpath(dir, "m.toml"); results_root=joinpath(dir, "results"))
    found = run_continue(cfg, :all)
    f = only(found.followed)
    @test f.point.name == "H1" && abs(f.point.onset.param) < 1e-8
    c = f.cycle
    @test only(e.value for e in c.events if e.type == :fold) ≈ -0.25 atol = 1e-3
    @test !any(e -> e.type in (:pd, :ns), c.events)
    for i in eachindex(c.values)
        s = c.high[i, 1]^2
        s > 0.01 || continue
        @test c.values[i] ≈ s^2 - s atol = 2e-3
        @test c.multiplier[i] ≈ exp(2π * (2s - 4s^2)) rtol = 0.05
    end
    d = check_results(found)
    @test collect(keys(d["points"])) == ["H1", "LPC1"] &&
        d["points"]["LPC1"]["branch"] == "cycle_H1"
    out = results_dir(cfg, "continue-all")
    @test isequal(load_results(out), d)
    @test all(
        isfile(joinpath(out, x)) for
        x in ("summary.txt", "points.csv", "steady.csv", "cycle_H1.csv")
    )
    @test_throws "There is no T1" run_continue(
        load_config(
            joinpath(dir, "m.toml"); overrides=["continuation.from=T1"], results_root=dir
        ),
        :all,
    )
    @test_throws ErrorException run_continue(cfg, :pattern)
end

@testset "limit cycles that end with an infinite period" begin
    # Morris–Lecar, class I: the cycles end on the fold of the steady states at I = 39.96
    # when potassium is slow, on a saddle when it is fast
    file = joinpath(ROOT, "examples", "params", "morris-lecar.toml")
    function last_event(phi)
        change = ["gCa=4.0", "V3=12.0", "V4=17.4", "phi=$phi"]
        cfg = load_config(
            file;
            overrides=[
                ["parameters.$c" for c in change];
                [
                    "continuation.vary=I",
                    "continuation.range=[0, 150]",
                    "continuation.dsmax_po=1.0",
                    "continuation.po_mesh=[30, 4]",
                ]
            ],
            results_root=mktempdir(),
        )
        found = run_continue(cfg, :all)
        folds = [f.point.onset.param for f in found.followed if f.point.onset.type == :fold]
        return found, folds, [f.cycle for f in found.followed if !isnothing(f.cycle)]
    end
    found, folds, cycles = last_event(0.06667)
    e = cycles[1].events[end]
    @test e.type == :snic && e.value in folds && isapprox(e.value, 39.96; atol=0.02)
    @test isempty(Forca.branch_warnings(found))
    # subcritical: unstable from the very first cycle on
    @test !any(Forca.is_stable(cycles[1])[1:5])
    found, folds, cycles = last_event(0.23)
    e = cycles[1].events[end]
    @test e.type == :homoclinic &&
        [q.type for q in cycles[1].events] == [:fold, :homoclinic] &&
        Forca.is_stable(cycles[1])[end]
    @test minimum(abs.(folds .- e.value)) > 1
end

@testset "bifurcations of limit cycles in continue steady-state" begin
    # Rössler: the period doubling at a = 0.10964 (BifurcationKit's own detection by
    # bisection gives the same)
    m = load_model(tmp_model("""
    name: roessler
    parameters: {a: 0.05, b: 0.2, c: 5.7}
    variables:
      x: [-1.0, 1.0]
      y: [-1.0, 1.0]
      z: [0.0, 1.0]
    equations:
      x: -y - z
      y: x + a*y
      z: b + z*(x - c)
    record: [x, z]
    """))
    res = explore(
        m,
        model_params(m);
        param1="a",
        range1=(-0.1, 0.15),
        settings=Forca.ContinuationSettings(dsmax=0.01, dsmax_po=0.05, max_steps_po=150),
    )
    c = only(res.orbits).branch
    e = only(c.events)
    @test e.type == :pd && isapprox(e.value, 0.10964; atol=1e-4)
    @test all(Forca.is_stable(c) .== (c.values .< e.value))
    # a branch stops where the cycles have shrunk to nothing, also if the solver comes back
    @test Forca._before_shrinking([0.1, 0.5, 0.2, 1e-12, 0.1, 0.5]) == 3
    @test Forca._before_shrinking([0.1, 0.5, 0.2]) == 3
    # ... or steps over the Hopf point, to the same cycles half a period on
    sizes = [1.0, 0.9, 0.5, 0.2, 0.4, 0.9]
    @test Forca._before_shrinking(sizes, j -> j == 4) == 4
    @test Forca._before_shrinking(sizes, j -> j == 1) == 6        # a large cycle is not
    circle(r, from) = (t=(0:20) ./ 20; (t, r .* [cospi.(2t .+ from) sinpi.(2t .+ from)]'))
    @test Forca._opposite(circle(0.2, 0), circle(0.3, 1))
    @test !Forca._opposite(circle(0.2, 0), circle(0.3, 0.1))
    @test Forca._before_shrinking([0.0, 0.0]) == Forca._before_shrinking(Float64[]) == 0
    # turns that only the mesh makes are not folds
    @test Forca._turns([0, 1, 2, 1.9999, 2.1, 3, 2, 1], falses(8)) == [6]
end

@testset "bulk states with conduction delays" begin
    # the Hopf of the field at k = 0 and the one of the ordinary model with extra delay
    # variables are the same
    cfg = load_config(
        joinpath(NF, "params", "neural-field-turing.toml");
        overrides=["continuation.set=bank:stripes"],
    )
    m, p, L, u = Forca.load_set(cfg, "continuation")
    o = only(filter(o -> o.type == :hopf, find_onsets(L, p, "etaE", u, (0.5, 5.0))))
    b, q = bulk_model(m, p), Forca.set_param(p, "etaE", o.param)
    x = Forca._bulk_state(m, q, o.state)
    @test length(x) > length(o.state) && maximum(abs, Forca.rhs(x, b, q)) < 1e-8
    J = Forca.jacobian(x, b, q)
    δ = 1e-6
    J2 = reduce(
        hcat,
        [
            (
                Forca.rhs(x .+ δ .* (1:length(x) .== j), b, q) .-
                Forca.rhs(x .- δ .* (1:length(x) .== j), b, q)
            ) ./ 2δ for j in eachindex(x)
        ],
    )
    @test J ≈ J2 rtol = 1e-5
    λ = argmax(real, Forca.eigvals(J))
    @test abs(real(λ)) < 1e-6 && isapprox(abs(imag(λ)), o.ω; rtol=1e-6)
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

@testset "forca continue pattern" begin
    dir = mktempdir()
    write(
        joinpath(dir, "ring.yaml"),
        """
name: ring
parameters: {beta: 0.5, h: 1.5, A: -8.0, sigma: 1.0}
variables:
  u: [-3.0, 3.0]
equations:
  u: -u + A*Psi
field:
  inputs:
    Psi: {source: 1/(1 + exp(-beta*(u - h))), kernel: wizard_hat, scale: sigma}
record: [u]
""",
    )
    write(
        joinpath(dir, "ring.toml"),
        "model = \"ring.yaml\"\n[field]\nk_max = 6.0\nn_k = 60\n[continuation]\nvary = \"beta\"\nrange = [0.2, 0.9]\nn_wavelengths = 3\n",
    )
    cfg = load_config(joinpath(dir, "ring.toml"); results_root=joinpath(dir, "results"))
    found = run_continue(cfg, :pattern)
    d = check_results(found)
    pattern = d["branches"]["pattern_T1"]
    @test pattern["from"] == "T1" &&
        haskey(pattern, "profile") &&
        any(q -> q["type"] == "fold_of_patterns", values(d["points"]))
    f = only(filter(f -> !isnothing(f.pattern), found.followed))
    o = f.point.onset
    s = 1 / (1 + exp(o.param * 1.5))
    @test f.point.name == "T1" && isapprox(
        o.param * s * (1 - s) * -8.0 * kernel_transfer(:wizard_hat, 1.0, Inf, o.k),
        1;
        atol=1e-8,
    )
    alone = follow_pattern(
        found.model,
        model_params(cfg),
        "beta",
        o.param,
        o.k,
        o.state,
        (0.2, 0.9);
        unstable_above=true,
        scale=0.05,
    )
    @test f.pattern.subcritical == alone.subcritical &&
        all(isapprox.(f.pattern.folds, alone.folds; atol=1e-5))
    out = results_dir(cfg, "continue-pattern")
    @test all(
        isfile(joinpath(out, x)) for
        x in ("summary.txt", "pattern_T1.csv", "profile_T1.csv")
    )
    @test occursin("on a ring of 3 wavelengths", read(joinpath(out, "summary.txt"), String))
    # a range that ends just before the fold: the branch comes back into it with the same
    # stable patterns
    fold = f.pattern.folds[1]
    edge = f.pattern.subcritical ? o.param + 0.9 * (fold - o.param) : NaN
    @test f.pattern.subcritical
    cut = follow_pattern(
        found.model,
        model_params(cfg),
        "beta",
        o.param,
        o.k,
        o.state,
        (edge, 0.9);
        unstable_above=true,
        scale=0.05,
    )
    @test cut.folds[1] ≈ fold atol = 1e-5
    @test maximum(q -> q.param, cut.points) > 0.9
    @test isempty(f.pattern.warning) && isempty(Forca.branch_warnings(found))
    # a range far short of the fold: the turn is missed, and the run says so
    gap = o.param - fold
    ends = "[$(o.param - 0.2gap), $(o.param + 0.2gap)]"
    short = run_continue(
        load_config(
            joinpath(dir, "ring.toml");
            overrides=["continuation.range=$ends"],
            results_root=joinpath(dir, "short"),
        ),
        :all,
    )
    q = only(filter(f -> !isnothing(f.pattern), short.followed)).pattern
    @test isempty(q.folds) && occursin("had not turned round", q.warning)
    text = read(
        only(
            p for (d, _, fs) in walkdir(joinpath(dir, "short")) for
            p in joinpath.(d, fs) if basename(p) == "summary.txt"
        ),
        String,
    )
    @test occursin("\nWarning: T1: the pattern was still unstable", text)
    # so does a branch stopped by the step limit
    few = follow_pattern(
        found.model,
        model_params(cfg),
        "beta",
        o.param,
        o.k,
        o.state,
        (0.2, 0.9);
        unstable_above=true,
        scale=0.05,
        max_steps=4,
    )
    @test isempty(few.folds) && occursin("--max-steps-pattern", few.warning)
    # another wavenumber has a later onset
    other = run_continue(
        load_config(
            joinpath(dir, "ring.toml");
            overrides=["continuation.k=$(1.2 * o.k)"],
            results_root=dir,
        ),
        :pattern,
    )
    @test only(filter(f -> !isnothing(f.pattern), other.followed)).point.onset.param >
        o.param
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

@testset "limit cycles on the lower side of a Hopf point (Wilson–Cowan)" begin
    # Small cycles there: started towards the Hopf point the branch fell back onto the
    # steady state
    cfg = load_config(joinpath(ROOT, "examples", "params", "wilson-cowan.toml"))
    e = cfg["continuation"]
    res = explore(
        cfg["_model"],
        model_params(cfg);
        param1="P",
        range1=Tuple(Float64.(e["range1"])),
        settings=Forca.continuation_settings(cfg),
    )
    c = only(res.orbits).branch
    # the trace of the Jacobian is zero there
    @test maximum(c.values) ≈ 1.8793 atol = 2e-3
    # by direct integration: rest below, cycles above
    @test c.events[end].type == :homoclinic && 1.0675 < c.events[end].value < 1.069
    @test all(Forca.is_stable(c))
    i = argmin(abs.(c.values .- 1.5))
    # largest E at P = 1.5, direct integration
    @test c.high[i, 1] ≈ 0.2823 atol = 1e-3
end

@testset "steady-state branches do not jump at a fold (Wilson–Cowan)" begin
    # Near the lower fold a step could converge to the upper steady state: the branch then
    # crossed the gap and reported Hopf points that are not there
    cfg = load_config(joinpath(ROOT, "examples", "params", "wilson-cowan.toml"))
    m, settings = cfg["_model"], Forca.continuation_settings(cfg)
    kinds(b) = [s.type for s in b.specialpoint if s.type != :endpoint]
    # how often a branch passes the parameter value P
    passes(b, P) =
        count(i -> (b.param[i] - P) * (b.param[i + 1] - P) < 0, 1:(length(b) - 1))
    for (change, bifurcations) in (
        (Q=0.0,) => [:fold, :fold, :hopf],
        (Q=-0.5,) => [:fold, :fold, :hopf],
        (Q=-0.2,) => [:fold, :fold, :hopf],
        (Q=0.2,) => [:fold, :fold, :hopf, :hopf],
        (Q=-1.0,) => [:fold, :fold, :hopf],
        (c2=11.0,) => [:fold, :fold, :hopf],
        (c1=15.0,) => [:fold, :fold, :hopf, :hopf],
        # the eigenvalues become complex within the step that crosses the second fold
        (c3=12.5,) => [:fold, :fold, :hopf],
    )
        p = model_params(m; change...)
        b = only(Forca.equilibrium_branches(m, p, "P", (0.0, 2.5); settings))
        @test kinds(b) == bifurcations
        steps = [
            Forca._step_length([b.sol[i + 1].x; b.sol[i + 1].p], [b.sol[i].x; b.sol[i].p])
            for i in 1:(length(b.sol) - 1)
        ]
        @test maximum(steps) < 3 * settings.dsmax
        # as many steady states as a search without continuation finds
        for P in (0.3, 0.95, 1.06, 1.3, 2.2)
            found = find_steady_states(m, Forca.set_param(p, "P", P))
            @test passes(b, P) == length(found)
        end
    end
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

@testset "no jumps at large steps, and sharp turns are followed" begin
    # At these steps a jump can be shorter than the step, so its length does not show it
    cfg = load_config(joinpath(ROOT, "examples", "params", "wilson-cowan.toml"))
    m = cfg["_model"]
    settings = Forca.setproperties(Forca.continuation_settings(cfg); dsmax=0.1)
    for (change, n_hopf) in ((Q=0.0,) => 1, (Q=-0.5,) => 1, (Q=-0.1,) => 1, (Q=0.4,) => 2)
        p = model_params(m; change...)
        b = only(Forca.equilibrium_branches(m, p, "P", (0.0, 2.5); settings))
        @test count(s -> s.type == :fold, b.specialpoint) == 2
        @test count(s -> s.type == :hopf, b.specialpoint) == n_hopf
    end

    turning(equation) = load_model(tmp_model("""
                           name: turning
                           parameters:
                             a: 0.5
                           variables:
                             x: [-3.0, 3.0]
                           equations:
                             x: $equation
                           """))
    # folds much sharper than a step, at the steps of the example
    settings = Forca.continuation_settings(cfg)
    for (equation, folds) in (
        "a + 0.01*x - x^3" => [-3.849e-4, 3.849e-4],
        "a - 20*sqrt(x^2 + 1e-4)" => [0.2],
        "a + tanh(x/0.01) - 2*x" => [-0.93709, 0.93709],
    )
        t = turning(equation)
        b = only(Forca.equilibrium_branches(t, model_params(t), "a", (-2.0, 2.0); settings))
        @test sort([s.param for s in b.specialpoint if s.type == :fold]) ≈ folds rtol = 1e-3
    end
end

@testset "no bifurcation is lost in a step with two, or at the edge of the range" begin
    cfg = load_config(joinpath(ROOT, "examples", "params", "wilson-cowan.toml"))
    m = cfg["_model"]
    for (change, bifurcations) in (
        # a fold and a Hopf point 3e-6 apart
        (aE=1.25,) =>
            [:fold => 1.021253, :fold => 0.866652, :hopf => 0.866655, :hopf => 1.550403],
        # a Hopf point in the last step
        (c2=15.0,) =>
            [:fold => 1.094395, :fold => 0.979877, :hopf => 0.980197, :hopf => 2.473974],
        # a fold close to the lower edge: the last step went across to another branch
        (Q=-1.4,) => [:fold => 1.056588, :fold => 0.029790, :hopf => 0.730787],
    )
        for step in (0.02, 0.1)
            settings = Forca.ContinuationSettings(; ds=0.01, dsmax=step, max_steps=2000)
            p = model_params(m; change...)
            b = only(Forca.equilibrium_branches(m, p, "P", (0.0, 2.5); settings))
            found = [s for s in b.specialpoint if s.type != :endpoint]
            @test [s.type for s in found] == first.(bifurcations)
            @test [s.param for s in found] ≈ last.(bifurcations) atol = 1e-5
            # a steady state is listed with each of them
            @test all(
                s -> maximum(abs, rhs(s.x, m, set_param(p, "P", s.param))) < 1e-7, found
            )
            @test all(s -> s.idx <= length(b), found)
        end
    end
end

@testset "a branch that stops inside the range says so" begin
    # a corner: no step leads round it
    m = load_model(tmp_model("""
           name: corner
           parameters:
             a: 0.5
           variables:
             x: [-2.0, 2.0]
           equations:
             x: a - 5*abs(x)
           """))
    branches(settings) =
        Forca.equilibrium_branches(m, model_params(m), "a", (-1.0, 1.0); settings)
    from_here = ContinuationSettings(; n_seeds=1)
    b = @test_logs (:warn, r"stopped at a = .*continuation.dsmin=1.0e-6") match_mode = :any begin
        branches(from_here)
    end
    stop(bs) = minimum(minimum(x.param) for x in bs)
    @test 0 <= stop(b) < 0.02
    # smaller steps come closer
    closer = Forca.setproperties(from_here; dsmin=1e-7)
    @test stop(branches(closer)) < stop(b)
    # a largest step below the initial one is possible
    short = Forca.setproperties(from_here; dsmax=0.005)
    @test length(first(branches(short))) > length(first(b))
end

@testset "cycles between two Hopf points are followed from one to the other" begin
    # They used to jump onto the steady state some way before the second Hopf point
    cfg = load_config(
        joinpath(ROOT, "examples", "params", "wilson-cowan.toml"); overrides=["c1=15"]
    )
    settings = Forca.continuation_settings(cfg)
    r = explore(cfg["_model"], model_params(cfg); param1="P", range1=(0.0, 2.5), settings)
    hopfs = sort([o.from.param for o in r.orbits])
    @test length(hopfs) == 2
    for o in r.orbits
        ends = extrema(o.branch.values)
        @test ends[1] ≈ hopfs[1] atol = 2e-3
        @test ends[2] ≈ hopfs[2] atol = 2e-3
        @test isempty(o.branch.events)
    end
end
