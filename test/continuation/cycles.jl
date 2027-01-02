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
    # at a SNIC and at a homoclinic orbit the period grows without bound, but not the size of
    # the cycles: that is no canard explosion, and no abrupt growth of any other kind
    @test isempty(cycles[1].abrupt)
    # subcritical: unstable from the very first cycle on
    @test !any(Forca.is_stable(cycles[1])[1:5])
    # ordinary cycles: the mesh stays as it is
    @test cycles[1].refined == 0 && !cycles[1].coarse
    found, folds, cycles = last_event(0.23)
    e = cycles[1].events[end]
    @test e.type == :homoclinic &&
        [q.type for q in cycles[1].events] == [:fold, :homoclinic] &&
        Forca.is_stable(cycles[1])[end]
    @test isempty(cycles[1].abrupt)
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

@testset "cycles that grow abruptly" begin
    # FitzHugh–Nagumo: next to each Hopf point the cycles grow from small to large while I
    # changes by less than 1e-6 (a canard explosion). Perturbations of a cycle there grow by
    # up to 1e10 and shrink again, and rounding made period doublings out of that.
    # z and y, which stay 0, give multipliers known from an integral along the cycle too.
    m = load_model(tmp_model("""
    name: canard
    parameters: {I: 0.0}
    variables:
      v: [-3.0, 3.0]
      w: [-3.0, 3.0]
      z: [0.0, 0.0]
      y: [0.0, 0.0]
    equations:
      v: v - v^3/3 - w + I + z
      w: 0.08*(v + 0.7 - 0.8*w) + y
      z: (1 - v^2 - 0.3)*z + y
      y: -0.1*y
    record: [v]
    """))
    p, range_ = model_params(m), (0.0, 2.0)
    settings = Forca.ContinuationSettings(; po_mesh=(80, 4))
    br = only(Forca.equilibrium_branches(m, p, "I", range_; settings))
    i, other = findall(q -> q.type == :hopf, br.specialpoint)
    messages, c = Test.collect_test_logs() do
        return cycles_from_hopf(m, p, "I", br, i, range_; settings)
    end
    @test isempty(messages)
    @test all(i -> occursin("in the canard explosion", c.notes[i]), 1:2)
    # the model is the same with v, w, I and their opposites about I = a/b = 0.875
    @test [e.type for e in c.events] == [:fold, :fold]
    @test sum(e.value for e in c.events) ≈ 1.75 rtol = 1e-7
    @test c.events[1].value ≈ 0.3241785225 rtol = 1e-7     # on a mesh of 320 intervals
    # the fold is where the multiplier is 1, not where the error of the mesh turns I round
    @test c.events[1].high[1] - c.events[1].low[1] ≈ 2.760 rtol = 0.01
    @test c.shrank && abs(c.values[end] - br.specialpoint[other].param) < 0.01
    # both are named. AUTO has max v from -0.115 to 1.597 within 1e-6 of the lower one.
    lower, upper = c.abrupt
    @test lower.canard && upper.canard
    @test lower.value ≈ 0.3241785 atol = 1e-6
    @test upper.value ≈ 1.4258215 atol = 1e-6
    @test c.high[lower.from, 1] < 0.1 && c.high[lower.to, 1] > 1.4
    text = Forca.describe_abrupt(upper, c, "I", ["v"])
    @test occursin("canard explosion at I = 1.42582: min v from", text)

    # the multipliers of cycles on both sides of the fold
    o = Forca.opts_po(range_, settings, 4)
    po = Forca.BK.continuation(
        br,
        i,
        Forca.BK.ContinuationPar(o; ds=(-o.ds), max_steps=60),
        Forca.BK.Collocation(settings.po_mesh...; meshadapt=true);
        normC=Forca.norminf,
    )
    for j in 20:5:60
        cycle = Forca.BK.get_periodic_orbit(po, j)
        t, x = collect(cycle.t), Matrix(cycle.u)
        along(f) = sum(diff(t) .* (f.(x[1, 1:(end - 1)]) .+ f.(x[1, 2:end])) ./ 2)
        # their logarithms: of the cycle itself, of z and of y
        exact = [along(v -> 1 - v^2 - 0.08 * 0.8), along(v -> 0.7 - v^2), -0.1 * t[end]]
        μ = floquet_multipliers(m, Forca.set_param(p, "I", po.sol[j].p), t, x)
        @test all(z -> imag(z) == 0 && real(z) > 0, μ)
        @test log.(abs.(μ)) ≈ sort(exact; rev=true) atol = 0.05
    end
end

@testset "a fold where the parameter hardly changes" begin
    # the parameter turns round at cycle 6, a multiplier goes through 1 between 3 and 4
    values, swing = [1, 0.5, 1e-7, 5e-8, 2e-8, 0, 0.5, 1], collect(1.0:8)
    @test Forca._abrupt_growth(values, swing, 6) == 3:6
    @test isempty(Forca._abrupt_growth(values, swing, 2))
    @test isempty(Forca._abrupt_growth(values, 1 .+ swing ./ 1000, 6))
    at(i, type) = (i, Forca.CycleEvent(type, 0.1, [0.0], [1.0]))
    abrupt(i) = Forca._abrupt_growth(values, swing, i)
    function joined(others...)
        found = Forca._join_folds([at(6.0, :fold)], [others...], abrupt)
        return [(i, e.type) for (i, e) in sort(found; by=first)]
    end
    @test joined(at(3.5, :bp)) == [(3.5, :fold)]
    # not one where the parameter is different, nor another bifurcation
    @test joined(at(1.5, :bp)) == [(1.5, :bp), (6.0, :fold)]
    @test joined(at(3.5, :ns)) == [(3.5, :ns), (6.0, :fold)]
end

@testset "folds of cycles are solved for" begin
    # r' = r (μ + r² - r⁴) again: the fold is at μ = -1/4, r² = 1/2, also with long steps
    m = load_model(tmp_model("""
    name: fold-of-cycles
    parameters: {mu: -0.1}
    variables:
      x: [-1.5, 1.5]
      y: [-1.5, 1.5]
    equations:
      x: mu*x - y + x*(x^2 + y^2) - x*(x^2 + y^2)^2
      y: x + mu*y + y*(x^2 + y^2) - y*(x^2 + y^2)^2
    """))
    settings = Forca.ContinuationSettings(; dsmax_po=0.1)
    res = explore(m, model_params(m); param1="mu", range1=(-0.4, 0.4), settings)
    c = only(res.orbits).branch
    e = only(c.events)
    @test e.type == :fold && isempty(c.notes) && isempty(c.abrupt)
    @test e.value ≈ -0.25 rtol = 1e-7
    @test e.high[1] ≈ √0.5 rtol = 1e-3                     # the largest at a point of the mesh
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
        c, other = o.branch, only(filter(!=(o.from.param), hopfs))
        @test c.values[1] ≈ o.from.param atol = 2e-3
        # the last step can go over the second Hopf point, so the branch ends a little before
        # it, still with a small cycle: where its size² goes to 0 linearly is the Hopf point
        @test c.shrank
        (v, w), (a, b) = c.values[(end - 1):end], (c.high .- c.low)[(end - 1):end, 1] .^ 2
        @test w + b * (w - v) / (a - b) ≈ other atol = 5e-4
        @test isempty(o.branch.events)
    end
end

@testset "a mesh too coarse for a canard explosion" begin
    # Morris–Lecar, class I, with very slow potassium: on 30 intervals the solver turns back
    # in the explosion next to the Hopf point at I = 125.3
    file = joinpath(ROOT, "examples", "params", "morris-lecar-class1.toml")
    function last_cycles(most)
        change = [
            "parameters.phi=0.005",
            "continuation.vary=I",
            "continuation.range=[110, 150]",
            "continuation.dsmax_po=0.3",
            "continuation.max_steps_po=200",
            "continuation.po_mesh_max=$most",
        ]
        cfg = load_config(file; overrides=change, results_root=mktempdir())
        found = run_continue(cfg, :all)
        return found, only(f.cycle for f in found.followed if !isnothing(f.cycle))
    end
    found, c = last_cycles(0)
    @test c.coarse && c.refined == 0
    @test !any(a -> a.canard, c.abrupt)
    @test any(occursin("too coarse", w) for w in Forca.branch_warnings(found))
    @test occursin("too coarse", results_dict(found)["branches"]["cycle_H1"]["note"])

    found, c = last_cycles(160)
    @test !c.coarse && c.refined > 30
    @test only(c.abrupt).canard && isapprox(only(c.abrupt).value, 127.74506; rtol=1e-6)
    @test [e.type for e in c.events] == [:fold]
    @test !any(occursin("too coarse", w) for w in Forca.branch_warnings(found))
    @test results_dict(found)["branches"]["cycle_H1"]["mesh_intervals"] == c.refined
end

@testset "long steps do not turn the solver round" begin
    # Morris–Lecar, class I, with slow potassium. With the direction from the last two cycles,
    # which are on different meshes, the solver came back from I = 41.7 to the Hopf point.
    file = joinpath(ROOT, "examples", "params", "morris-lecar-class1.toml")
    change = ["parameters.phi=0.02", "continuation.vary=I", "continuation.po_mesh_max=0"]
    cfg = load_config(file; overrides=change, results_root=mktempdir())
    c = only(f.cycle for f in run_continue(cfg, :all).followed if !isnothing(f.cycle))
    @test [e.type for e in c.events] == [:fold, :snic]
end
