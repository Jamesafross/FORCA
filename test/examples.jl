# Every example parameter file and project, and the make commands (examples/, projects/)

@testset "example parameter files" begin
    for f in reduce(
        vcat,
        [
            files_in(joinpath(d, "params")) for d in
            (joinpath(ROOT, "examples"), readdir(joinpath(ROOT, "projects"); join=true)...)
        ],
    )
        (endswith(f, ".toml") && !startswith(basename(f), "bank")) || continue
        cfg = load_config(f)
        m, p = cfg["_model"], model_params(cfg)
        # (a file that only sets up simulations has no [continuation])
        e = get(cfg, "continuation", Dict{String,Any}())
        for key in ("param1", "param2")
            haskey(e, key) && @test e[key] in String.(m.parameter_names)
        end
    end
    # Brusselator: the one steady state is (a, b/a)
    cfg = load_config(joinpath(ROOT, "examples", "params", "brusselator.toml"))
    st = find_steady_states(cfg["_model"], model_params(cfg))
    @test length(st) == 1
    @test only(st) ≈ [1.0, 1.5] atol = 1e-8
    # predator–prey: extinction, prey only and coexistence at x = d/(b - d)
    cfg = load_config(joinpath(ROOT, "examples", "params", "predator-prey.toml"))
    st = find_steady_states(cfg["_model"], model_params(cfg))
    @test length(st) == 3 && any(u -> isapprox(u[1], 0.4 / 0.6; atol=1e-8), st)
end

@testset "example projects" begin
    # rabbits and foxes: both live on at R = m/(ab), F = (r/a)(1 - R/K); the foxes die
    # out at m = abK
    cfg = load_config(
        joinpath(ROOT, "projects", "example-rabbits-foxes", "params", "rabbits-foxes.toml")
    )
    m, p = cfg["_model"], model_params(cfg)
    @test reduce(vcat, find_steady_states(m, p)) ≈ [0.0, 0.0, 0.2, 0.4, 1.0, 0.0] atol =
        1e-8
    e = cfg["continuation"]
    res = explore(
        m,
        p;
        param1=e["param1"],
        range1=Tuple(e["range1"]),
        settings=Forca.continuation_settings(cfg),
    )
    points = [
        sp for br in res.equilibria for
        sp in br.specialpoint if sp.type in (:bp, :fold, :hopf)
    ]
    @test length(points) == 2 &&
        all(sp -> sp.type == :bp && isapprox(sp.param, 1.0; atol=1e-4), points)
    start = Forca.initial_state(m, p, cfg["simulate"])
    ending(death) = simulate(m, set_param(p, :m, death), start, (0.0, 200.0)).u[end]
    @test ending(0.2) ≈ [0.2, 0.4] atol = 1e-5
    @test ending(1.2) ≈ [1.0, 0.0] atol = 1e-5

    # in a wood of length L: rabbits from L = π√(D/r), on the grid 2(n + 1) sin(π / 2(n
    # + 1)); foxes from L = 4.945
    cfg = load_config(
        joinpath(
            ROOT,
            "projects",
            "example-rabbits-foxes-space",
            "params",
            "rabbits-foxes-space.toml",
        ),
    )
    m, p = cfg["_model"], model_params(cfg)
    e = cfg["continuation"]
    wood(points) = Forca.explore_space(
        m,
        p;
        param1=e["param1"],
        range1=Tuple(e["range1"]),
        settings=Forca.continuation_settings(cfg),
        space=Forca.SpaceSettings(; points, max_patterns=0),
    )
    res = wood(60)
    @test length(res.homogeneous) == 3
    near(L, tol) = count(t -> isapprox(t.param, L; atol=tol), res.turing_points)
    @test near(2 * 61 * sin(π / (2 * 61)), 1e-3) == 2 && near(4.945, 2e-3) == 2
    @test occursin(
        "branch point at L = 3.141", sprint(io -> Forca.summarize_space(res; io))
    )
    # no branch stops half way on a finer grid
    @test all(
        br -> minimum(br.param) ≈ 2.0 && maximum(br.param) ≈ 8.0, wood(120).homogeneous
    )
    function peaks(L; t_end=100.0)
        U = Forca.simulate_space(
            m, set_param(p, :L, L), merge(cfg["simulate"], Dict("t_end" => t_end))
        ).sol.u[end]
        return maximum(U[1:60]), maximum(U[61:120])
    end
    @test maximum(abs, peaks(2.5)) < 1e-6                    # too small for both
    # large enough for rabbits only
    rabbits, foxes = peaks(4.7; t_end=400.0)
    @test rabbits > 0.6 && abs(foxes) < 1e-6
    @test peaks(5.2; t_end=400.0)[2] > 0.04                # and for foxes
    # coat patterns: they grow while Dv (b - a)/(a + b) - (a + b)² > 2√Dv (a + b), i.e.
    # b < 1.5588
    cfg = load_config(
        joinpath(ROOT, "projects", "example-coat-patterns", "params", "coat-patterns.toml")
    )
    m, p = cfg["_model"], model_params(cfg)
    even(q) = only(find_steady_states(m, q))
    growth(b) = (
        q=set_param(p, :b, b);
        Forca.field_probe(even(q), m, q, Forca.field_settings(cfg)).growth
    )
    @test even(p) ≈ [1.1, 1.0 / 1.1^2] atol = 1e-8
    # it is the spreading that makes the pattern
    @test real(leading_eigenvalue(even(p), m, p)) < 0 && growth(1.0) > 0
    @test growth(1.555) > 0 && growth(1.5595) < 0
    skin = Forca.simulate_space(
        m,
        set_param(p, :L, 20.0),
        merge(cfg["simulate"], Dict("t_end" => 60.0));
        space=Forca.SpaceSettings(points=20),
    )
    @test maximum(skin.sol.u[end][1:400]) - minimum(skin.sol.u[end][1:400]) > 1
    # an epidemic moves into a place where nobody is immune at speed 2√(D g (R0 - 1));
    # that speed is reached slowly, from below
    cfg = load_config(
        joinpath(ROOT, "projects", "example-epidemic", "params", "epidemic.toml")
    )
    m, p = cfg["_model"], set_param(model_params(cfg), :L, 9.0)
    run = Forca.simulate_space(
        m,
        p,
        merge(cfg["simulate"], Dict("t_end" => 2.0));
        space=Forca.SpaceSettings(points=450),
        run=Forca.space_run_settings(cfg),
    )
    x = run.coords
    function front(t)
        I = Forca.grid_values(run.G, run.sol(t), :I)
        i = findlast(>(0.01), I)
        return x[i] + (I[i] - 0.01) / (I[i] - I[i + 1]) * (x[i + 1] - x[i])
    end
    exact = 2 * sqrt(p.D * p.g * (p.R0 - 1))
    @test 0.98exact < front(2.0) - front(1.0) < exact
    # with immunity in stages the same steady state starts to oscillate
    cfg = load_config(
        joinpath(ROOT, "projects", "example-epidemic", "params", "epidemic-waves.toml")
    )
    m, p = cfg["_model"], model_params(cfg)
    stays = only(filter(u -> u[2] > 1e-4, find_steady_states(m, p)))
    @test stays[1:2] ≈ [1 / p.R0, (1 - 1 / p.R0) / (1 + p.g * p.T)] atol = 1e-8
    @test real(leading_eigenvalue(stays, m, p)) ≈ 0.2828 atol = 1e-3
    @test Forca.space_grid(m, p; dimensions=2, points=10).n_points == 100
    # `initial` as one number, for a model of one variable
    fold = load_model(joinpath(MODELS, "fold.yaml"))
    @test Forca.initial_state(fold, model_params(fold), Dict("initial" => 0.9)) == [0.9]
    # as typed after --initial
    @test Forca.initial_setting(Dict("initial" => "0.1,0.8")) == [0.1, 0.8]
    @test_throws ErrorException Forca.initial_setting(Dict("initial" => "steadystate"))
end

@testset "command line" begin
    @test Forca.main(["help"]) === nothing
    out = mktempdir()
    cd(out) do
        cfg = Forca.config_from_args([GAP_II, "simulate.t_end=20.0"])
        sol = run_simulation(cfg)
        @test sol.t[end] ≈ 20.0
        @test isfile(
            joinpath(
                out,
                "results",
                "neural-field__simulate.t_end=20.0",
                "simulate",
                "timeseries.csv",
            ),
        )
        # an override whose value is a .toml path is not the parameter file
        cfg2 = Forca.config_from_args([GAP_II, "simulate_field.sets_file=some/sets.toml"])
        @test cfg2["simulate_field"]["sets_file"] == "some/sets.toml"
        @test cfg2["_model"].name == cfg["_model"].name
        # unknown [simulate_field] settings are refused
        @test_throws ErrorException Forca.field_sim_settings(
            Forca.config_from_args([GAP_II, "simulate_field.n_points=64"])
        )
    end
end
