# Cycles of twice the period and the Lyapunov exponent, on the Rössler system.

@testset "period doublings are followed" begin
    m = load_model(joinpath(pkgdir(Forca), "examples", "models", "roessler.yaml"))
    p = model_params(m)
    settings = Forca.ContinuationSettings(;
        n_seeds=5, dsmax=0.1, dsmax_po=0.2, max_steps_po=60, period_doublings=2
    )
    res = explore(m, p; param1="a", range1=(0.0, 0.16), settings)
    H1, PD1, PD2 = Forca._named_orbits(res)
    @test [q.name for q in (H1, PD1, PD2)] == ["H1", "PD1", "PD2"]
    @test [q.parent for q in (H1, PD1, PD2)] == ["", "H1", "PD1"]
    # the values that shooting (a separate Python code, Runge–Kutta of order 8) gives
    pd(q) = only(e.value for e in q.cycle.events if e.type == :pd)
    @test pd(H1) ≈ 0.109638936 atol = 1e-6
    @test pd(PD1) ≈ 0.142997250 atol = 1e-6
    @test pd(PD2) ≈ 0.152048474 atol = 1e-6
    # each branch starts at the doubling, with twice the period, and is stable up to its own
    for (q, r) in ((H1, PD1), (PD1, PD2))
        c, d = q.cycle, r.cycle
        @test d.values[1] == pd(q)
        i = argmin(abs.(c.values .- pd(q)))
        @test d.period[1] ≈ 2 * c.period[i] rtol = 0.02
        @test all(Forca.is_stable(d) .== (d.values .< pd(r)))
        @test c.low[i, 1] ≈ d.low[1, 1] rtol = 0.05
    end
    @test occursin("not followed", only(values(PD2.cycle.notes)))
    # a stable cycle of the branch is where a simulation goes
    c = PD1.cycle
    i = argmin(abs.(c.values .- 0.125))
    s = simulate(m, Forca.set_param(p, "a", c.values[i]), [1.0, 1.0, 0.0], (0.0, 1500.0))
    x = s[1, s.t .> 1400]
    @test maximum(x) ≈ c.high[i, 1] rtol = 2e-3
    @test minimum(x) ≈ c.low[i, 1] rtol = 2e-3

    d = results_dict(res)
    @test d["points"]["PD1"]["branch"] == "cycle_H1"
    @test d["branches"]["cycle_PD1"]["from"] == "PD1"
    @test d["branches"]["cycle_PD2"]["period"][1] ≈ 23.93 atol = 0.01
    @test haskey(d["points"]["PD3"], "note")
    text = sprint(io -> summarize(res; io))
    @test occursin("from PD1: period doubling at a = 0.142997 (PD2)", text)

    # only marked
    marked = Forca.ContinuationSettings(;
        n_seeds=5, dsmax=0.1, dsmax_po=0.2, period_doublings=0
    )
    q = only(
        Forca._named_orbits(explore(m, p; param1="a", range1=(0.0, 0.13), settings=marked))
    )
    @test pd(q) ≈ 0.109638936 atol = 1e-6
end

@testset "cycles of twice the period that join the first ones again" begin
    # a rises to 0.13 at mu = 0 and falls again, so the period doubles and halves
    dir = mktempdir()
    write(
        joinpath(dir, "bubble.yaml"),
        """
name: bubble
parameters: {mu: 0.0, b: 0.2, c: 5.7}
variables:
  x: [-1.0, 1.0]
  y: [-1.0, 1.0]
  z: [0.0, 1.0]
equations:
  x: -y - z
  y: x + (0.13 - 2*mu^2)*y
  z: b + z*(x - c)
record: [x]
""",
    )
    write(
        joinpath(dir, "bubble.toml"),
        "model = \"bubble.yaml\"\n[continuation]\nparam1 = \"mu\"\nrange1 = [-0.3, 0.2]\nn_seeds = 5\ndsmax_po = 0.1\n",
    )
    cfg = load_config(joinpath(dir, "bubble.toml"); results_root=joinpath(dir, "results"))
    found = run_continue(cfg, :cycle)
    cycles = named_cycles(found)
    at = √((0.13 - 0.109638936) / 2)
    first_ = cycles[1].cycle
    pds = [e.value for e in first_.events if e.type == :pd]
    @test pds ≈ [-at, at] atol = 1e-5
    d = only(values(first_.doubled))
    @test d.shrank && d.values[[1, end]] == pds
    @test all(Forca.is_stable(d)) && isempty(d.events)
    @test occursin("the other end", only(values(first_.notes)))
    # the first cycles are unstable between the two
    inside = pds[1] .< first_.values .< pds[2]
    @test all(Forca.is_stable(first_) .== .!inside)
    out = Forca.results_dir(cfg, "continue-cycle")
    @test isfile(joinpath(out, "cycle_PD1.csv"))
    @test occursin(
        "From PD1, on the cycles from H1:", read(joinpath(out, "summary.txt"), String)
    )
end

@testset "Lyapunov exponent" begin
    m = load_model(joinpath(pkgdir(Forca), "examples", "models", "roessler.yaml"))
    p, u0 = model_params(m), [1.0, 1.0, 0.0]
    λ(a; t_end=1000.0) = lyapunov_exponent(m, Forca.set_param(p, "a", a), u0; t_end)
    # the steady state (the eigenvalue of its Jacobian), a cycle, and chaos (the published
    # value is 0.0714)
    q = Forca.set_param(p, "a", -0.1)
    u = argmin(u -> abs(u[1]), find_steady_states(m, q))
    @test λ(-0.1) ≈ maximum(real, Forca.eigvals(Forca.jacobian(u, m, q))) atol = 5e-3
    @test abs(λ(0.12)) < 2e-3
    @test λ(0.2; t_end=5000.0) ≈ 0.0714 atol = 0.005
    @test occursin("chaos", Forca._describe_lyapunov(0.07, 1000.0))
    @test occursin("no chaos", Forca._describe_lyapunov(1e-4, 1000.0))
end
