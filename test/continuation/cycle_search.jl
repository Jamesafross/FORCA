# Limit cycles found by simulation (src/continuation/cycle_search.jl). The isolas are in
# test/exact/isola.jl and test/auto/neural-mass.

@testset "what a simulation settles on" begin
    # r' = r (μ - r²), θ' = 1
    m = load_model(tmp_model("""
    name: m
    parameters: {mu: 1.0}
    variables:
      x: [-1.5, 1.5]
      y: [-1.5, 1.5]
    equations:
      x: mu*x - y - x*(x^2 + y^2)
      y: x + mu*y - y*(x^2 + y^2)
    record: [x]
    """))
    settle(p) = settle_on_cycle(m, p, [0.1, 0.2]; t_end=100.0)
    what, times, states = settle(m.defaults)
    @test what == :cycle && times[1] == 0
    @test times[end] ≈ 2π rtol = 1e-6
    @test vec(sum(abs2, states; dims=1)) ≈ ones(length(times)) rtol = 1e-5
    @test settle(merge(m.defaults, (; mu=-1.0)))[1] == :steady
    # x' = x² + 1 runs away in a finite time
    away = load_model(tmp_model("""
    name: away
    parameters: {a: 1.0}
    variables:
      x: [-1.0, 1.0]
    equations:
      x: x^2 + a
    """))
    @test settle_on_cycle(away, away.defaults, [0.0]; t_end=100.0)[1] == :lost
    # chaos repeats nothing
    lorenz = model("lorenz")
    @test settle_on_cycle(
        lorenz, merge(lorenz.defaults, (; rho=28.0)), [1.0, 1.0, 20.0]; t_end=100.0
    )[1] == :unsettled
    # a cycle that passes its mean twice in a period is not taken for half of it
    roessler = model("roessler")
    period(a) = settle_on_cycle(
        roessler, merge(roessler.defaults, (; a)), [1.0, 1.0, 0.0]; t_end=1000.0
    )[2][end]
    @test 1.9 < period(0.125) / period(0.1) < 2.1           # a period doubling at 0.1096
end

@testset "a branch of cycles entered in the middle" begin
    # a subcritical Hopf point at μ = 0 and a fold of cycles at μ = -1/4: see cycles.jl
    file = tempname() * ".toml"
    path = tmp_model("""
    name: m
    parameters: {mu: -0.1}
    variables:
      x: [-1.5, 1.5]
      y: [-1.5, 1.5]
    equations:
      x: mu*x - y + x*(x^2 + y^2) - x*(x^2 + y^2)^2
      y: x + mu*y + y*(x^2 + y^2) - y*(x^2 + y^2)^2
    record: [x]
    """)
    write(
        file,
        """
        model = '$path'
        [continuation]
        param1 = "mu"
        range1 = [-0.4, 0.4]
        [simulate]
        t_end = 200.0
        initial = [1.0, 0.0]
        """,
    )
    function continue_from(from, more...)
        cfg = load_config(
            file; overrides=["continuation.from=$from", more...], results_root=mktempdir()
        )
        return run_continue(cfg, :cycle)
    end
    # the whole branch of H1, from the Hopf point round the fold to the edge of the range
    found = continue_from("set", "continuation.search_starts=1")
    name, c = only(found.searched)
    @test name == "C1" && !c.closed && !c.shrank && c.found_at == -0.1
    @test isnothing(only(found.followed).cycle)             # H1 itself was not asked for
    @test c.values[1] ≈ 0 atol = 1e-3
    @test c.values[end] ≈ 0.4 atol = 1e-6
    @test only(c.events).type == :fold
    @test only(c.events).value ≈ -0.25 rtol = 1e-6
    swing = c.high[:, 1]
    @test maximum(abs, c.values .- (swing .^ 4 .- swing .^ 2)) < 2e-3
    clear = abs.(swing .- sqrt(0.5)) .> 0.02                # not right at the fold
    @test Forca.is_stable(c)[clear] == (swing .> sqrt(0.5))[clear]
    @test isempty(Forca.branch_warnings(found))
    d = check_results(found)
    @test d["branches"]["cycle_C1"]["closed"] == false
    @test d["branches"]["cycle_C1"]["found_at"] == -0.1

    # with H1 followed as well, the simulated cycle is on a known branch
    found = continue_from("H1,set", "continuation.search_cycles=2")
    @test isempty(found.searched) && !isnothing(only(found.followed).cycle)
    @test found.search.values ≈ [-0.1, -0.2, 0.2] && found.search.cycle >= 2
    @test occursin("None found", sprint(Forca.describe_branches, found))

    @test_throws "outside the range" continue_from("set", "continuation.range=[0.1, 0.2]")
end

@testset "a simulated cycle on a branch that ends at a homoclinic orbit" begin
    # H = y²/2 - x²/2 + x³/3 = μ is a cycle, from the Hopf point at -1/6 to the saddle at 0:
    # see test/exact/homoclinic.jl
    m = load_model(tmp_model("""
    name: homoclinic
    parameters: {mu: -0.1}
    variables:
      x: [-1.0, 2.0]
      y: [-1.0, 1.0]
    equations:
      x: y
      y: x - x^2 - y*(y^2/2 - x^2/2 + x^3/3 - mu)
    record: [x]
    """))
    found, search = search_cycles(
        m,
        m.defaults,
        "mu",
        (-0.5, 0.5),
        CycleBranch[];
        values=[-0.1],
        starts=(q, n, seed) -> [[1.3, 0.0]],
        t_end=400.0,
    )
    c = only(found)
    @test search.cycle == 1 && isempty(search.notes)
    @test !c.closed && c.events[end].type == :homoclinic
    @test c.events[end].value ≈ 0 atol = 1e-8
    other = c.period[1] > c.period[end] ? length(c.values) : 1
    # the steps end a little before the Hopf point
    @test c.shrank_back && other == 1
    @test c.values[1] ≈ -1 / 6 atol = 5e-3
    @test isempty(Forca._cycle_warning(c, "mu", (-0.5, 0.5)))
end

@testset "where cycles cannot be searched for" begin
    search(name) = run_continue(
        load_config(
            settings_file(name);
            overrides=["continuation.search_cycles=2"],
            results_root=mktempdir(),
        ),
        :all,
    )
    @test_throws "delays" search("hutchinson")
    @test_throws "PDE" search("brusselator-turing")
end
