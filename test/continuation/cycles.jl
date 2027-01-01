# Limit cycles (src/continuation/cycles.jl)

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
    # a multiplier crosses 1 if it was below: next to a Hopf point it only leaves 1
    function crossings(multiplier)
        n = length(multiplier)
        swings = (zeros(n, 1), ones(n, 1))
        return Forca._cycle_events(
            collect(range(0, 1, n)),
            ones(n),
            swings...,
            [[x] for x in multiplier],
            falses(n),
        )[2]
    end
    leaving, through = [1.00004, 1.00008, 1.00012, 1.001, 1.01],
    [0.9, 0.99995, 1.00015, 1.1]
    @test isempty(crossings(leaving)) && isempty(crossings(reverse(leaving)))
    @test only(crossings(through)).type == only(crossings(reverse(through))).type == :bp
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
