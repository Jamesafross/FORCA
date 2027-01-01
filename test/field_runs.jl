# Field simulations from settings, on a ring and on a sheet: starts, edges, grid, saving

@testset "simulate, save and read back a sheet" begin
    # thesis kernels: the fastest mode has k > 0
    cfg = load_config(
        joinpath(NF, "params", "neural-field-shunting.toml");
        results_root=mktempdir(),
        overrides=[
            "field.dimension=2",
            "field.k_max=4.0",
            "field.n_k=20",
            "simulate_field.n_x=16",
            "simulate_field.t_end=20.0",
            "simulate_field.save_every=0.5",
            "simulate_field.perturb=eigenvector",
            "simulate_field.n_wavelengths=2",
            "simulate_field.directions=4",
        ],
    )
    res, summary = run_field_simulation(cfg)
    @test res isa SheetRun && res.g.n == 16 && res.sol.t[end] ≈ 20.0
    # kicked along the exact linear mode: grows as the dispersion relation says
    @test summary.growth_measured ≈ summary.lambda_re atol = 1e-6
    back = read_field_run(cfg, results_dir(cfg, "simulate_field"))
    @test back.sol.t ≈ res.sol.t && back.sol.u == res.sol.u && back.trace.t ≈ res.trace.t
    @test_throws ErrorException Forca.record_slot(res, "UEE")
end

@testset "one set at several values" begin
    small = [
        "simulate_field.t_end=20",
        "simulate_field.save_every=1",
        "simulate_field.n_x=16",
        "simulate_field.domain_length=20",
        "c=inf",
    ]
    for dimension in (1, 2)
        dir = mktempdir()
        cfg = load_config(
            GAP_II;
            overrides=[
                "field.dimension=$dimension",
                "compare.vary=etaI",
                "compare.values=[-13,-14]",
                "compare.show=[RI]",
                small...,
            ],
            results_root=dir,
        )
        runs = run_compare(cfg)
        @test [r.value for r in runs] == [-13.0, -14.0] && all(r -> r.followed, runs)
        # the same grid for all, and the values really differ
        @test runs[1].res.g.L == runs[2].res.g.L == 20
        @test runs[1].res.u != runs[2].res.u
        file = only(
            joinpath(d, "compare.csv") for (d, _, fs) in walkdir(dir) if "compare.csv" in fs
        )
        @test startswith(readline(file), "etaI,label") &&
            endswith(readline(file), "RI_min,RI_max") &&
            countlines(file) == 3
    end
    config(overrides...; dir=mktempdir()) =
        load_config(GAP_II; overrides=[overrides..., small...], results_root=dir)
    # with a quantity shown first, the runs are still classified by a variable
    dir = mktempdir()
    runs = run_compare(
        config("compare.vary=etaI", "compare.values=[-13,-14]", "compare.show=[syncI]"; dir)
    )
    @test runs[1].res.model.record == [:RE, :syncI]
    @test all(r -> all(x -> 0 <= x <= 1, Forca.shown_range(r.res, 2)), runs)
    # c = Inf: no factor changes it
    @test_throws ErrorException run_compare(config("compare.vary=c"))
    @test_throws ErrorException run_compare(
        config("compare.vary=etaI,etaE", "compare.values=[1,2]")
    )
    @test_throws ErrorException run_compare(
        load_config(
            GAP_II; overrides=["compare.vary=nope", "compare.values=[1,2]", small...]
        ),
    )
    @test_throws ErrorException run_compare(
        load_config(
            GAP_II; overrides=["compare.vary=etaI", "compare.values=[1,1]", small...]
        ),
    )
end

@testset "several parameters, one at a time" begin
    dir = mktempdir()
    cfg = load_config(
        GAP_II;
        results_root=dir,
        overrides=[
            "field.dimension=2",
            "compare.vary=etaI,etaE,c",
            "compare.factors=[1.1,1]",
            "compare.values_for.c=[5]",
            "simulate_field.t_end=5",
            "simulate_field.save_every=1",
            "simulate_field.n_x=16",
            "simulate_field.domain_length=20",
            "c=inf",
        ],
    )
    m, p = cfg["_model"], model_params(cfg)
    rows = run_compare(cfg)
    # two values each, the set's own one always among them
    @test [r.name for r in rows] == ["etaI", "etaI", "etaE", "etaE", "c", "c"]
    @test Set(r.value for r in rows if r.name == "etaI") ==
        Set([p.etaI, round(1.1 * p.etaI, sigdigits=6)])
    @test [r.value for r in rows if r.name == "c"] == [5.0, Inf]
    folder = only(d for (d, _, fs) in walkdir(dir) if "overview.csv" in fs)
    @test countlines(joinpath(folder, "overview.csv")) == 7
    @test all(
        isfile(joinpath(folder, name, "compare.csv")) for name in ("etaI", "etaE", "c")
    )
    # the run of the set itself is shared, and is what a run on its own gives
    fs, sc = Forca.field_settings(cfg), Forca.field_sim_settings(cfg)
    base = only(compare_field(m, p, fs, sc, "etaI", [p.etaI])).res
    again = compare_field(m, p, fs, sc, "etaE", [p.etaE, p.etaE + 1]; base)
    @test again[1].res === base && again[2].res !== base
    # the set's own value joins the list of a parameter, but not the values asked for
    # directly
    @test Forca.compared_values(
        Dict("values_for" => Dict("etaI" => [1, 2])), "etaI", 1.5
    ) == [1.0, 1.5, 2.0]
    @test Forca.compared_values(Dict("values" => [2, 1]), "etaI", 1.5) == [2.0, 1.0]
    names = Forca.compared_parameters(m, p, "all")
    @test "etaI" in names && !("c" in names)
end

@testset "starting values of a field simulation" begin
    for dimension in (1, 2), start in ("A=0,K=3", Dict("A" => 0, "K" => 3.0))
        cfg = load_config(
            GAP_II;
            overrides=[
                "model=$SLOW_MODEL", "field.dimension=$dimension", "c=inf", "field.k_max=4"
            ],
        )
        m, p = cfg["_model"], model_params(cfg)
        sc = sim_settings(
            cfg;
            t_end=1.0,
            save_every=1.0,
            n_x=16,
            domain_length=20.0,
            perturb="random",
            amplitude=0.01,
            start=start,
        )
        append!(m.record, [:K, :A])
        res = simulate_field(m, p, field_settings(cfg), sc; verbose=false)
        first_frame(name) =
            if res isa SheetRun
                res.sol.u[1][:, findfirst(==(name), m.record)]
            else
                res.sol.u[1][((variable_index(m, name) - 1) * 16 + 1):(variable_index(m, name) * 16)]
            end
        @test all(==(0), first_frame(:A))
        @test all(x -> 2.8 < x < 3.2, first_frame(:K)) && !allequal(first_frame(:K))
        # not named: the steady state
        @test all(x -> isapprox(x, res.u[1]; rtol=0.06), first_frame(:RE))
    end
    m = model(SLOW_MODEL)
    u = find_steady_states(m, model_params(m))[1]
    @test Forca.starting_state(m, u, "") === u
    for bad in ("B=0", "A", "A=x", "K=0")
        @test_throws ErrorException Forca.starting_state(m, u, bad)
    end
end

@testset "a front: the middle starts in another steady state" begin
    for dimension in (1, 2)
        cfg = load_config(GAP_II; overrides=["field.dimension=$dimension", "field.k_max=4"])
        use_bank_entry!(cfg, "front")
        m, p, fs = cfg["_model"], model_params(cfg), field_settings(cfg)
        states = find_steady_states(m, p)
        @test length(states) == 3
        base = sim_settings(
            cfg;
            t_end=1.0,
            save_every=1.0,
            n_x=32,
            domain_length=40.0,
            perturb="none",
            which_state=1,
        )
        run(settings...) = simulate_field(
            m, p, fs, merge(base, Dict{String,Any}(settings...)); verbose=false
        )
        res = run("patch_state" => 3, "patch_width" => 0.5)
        N = res isa SheetRun ? res.g.N : 32
        RE = res isa SheetRun ? res.sol.u[1][:, 1] : res.sol.u[1][1:N]
        inside = count(x -> isapprox(x, states[3][1]; rtol=1e-4), RE)
        @test inside + count(x -> isapprox(x, states[1][1]; rtol=1e-4), RE) == N
        @test isapprox(inside / N, dimension == 1 ? 0.5 : π / 16; atol=0.05)
        @test run("patch_state" => "highest", "patch_width" => 0.5).sol.u[1] == res.sol.u[1]
        # the state of the rest
        @test_throws ErrorException run("patch_state" => 1)
        @test_throws ErrorException run("patch_state" => 4)
        @test_throws ErrorException run("patch_state" => 3, "patch_width" => 1.5)
    end
end

@testset "absorbing edges" begin
    for dimension in (1, 2)
        cfg = load_config(
            GAP_II; overrides=["field.dimension=$dimension", "field.k_max=4", "c=inf"]
        )
        use_bank_entry!(cfg, "front")
        m, p, fs = cfg["_model"],
        set_param(model_params(cfg), "c", Inf),
        field_settings(cfg)
        u = find_steady_states(m, p)[1]
        L, N = dimension == 1 ? (30.0, 120) : (16.0, 32)
        base = sim_settings(
            cfg; t_end=4.0, save_every=1.0, n_x=N, domain_length=L, perturb="none"
        )
        run(settings...) = simulate_field(
            m,
            p,
            fs,
            merge(base, Dict{String,Any}("boundary" => "absorbing", settings...));
            state=u,
            verbose=false,
        )
        e = Forca.absorbing_edges(
            u, m, p, Dict("boundary" => "absorbing"), L, N; dims=dimension
        )
        @test isapprox(e.width, 5 * p.sigmaIE; atol=L / N)
        @test length(e.inside) == N^dimension &&
            all(==(1), e.keep[e.inside]) &&
            all(iszero, e.pull[e.inside])
        @test minimum(e.keep) < 1e-12
        # the uniform steady state is still one, strips included
        G = if dimension == 1
            Forca.RingGrid(Forca.enlarged(e, L, N)...)
        else
            Forca.SheetGrid(Forca.enlarged(e, L, N)...)
        end
        F = dimension == 1 ? field_rhs(m, p, G; edges=e) : sheet_rhs(m, p, G; edges=e)
        y = Forca.homogeneous_field_state(F, u)
        @test maximum(abs, F(zero(y), y, nothing, 0.0)) < 1e-8
        # every kind of start; only the domain is returned
        for perturb in ("random", "eigenvector", "cos")
            res = run("perturb" => perturb)
            @test string(res.sol.retcode) == "Success" && res.g.L == L
            @test length(res.sol.u[end]) ==
                (dimension == 1 ? N * n_variables(m) : N^2 * length(m.record))
        end
        @test_throws ErrorException run("boundary" => "open")
        @test_throws ErrorException run("edge_width" => -1.0)
        dimension == 2 && continue
        # a pulse leaves on the right: it comes back on a ring, and not on a line, which
        # agrees with a ring 4 times as long
        function pulse(L_total, n_total, x0, edges)
            H = Forca.RingGrid(L_total, n_total)
            f, x = field_rhs(m, p, H; edges), H.x .- x0
            z = Forca.homogeneous_field_state(f, u)
            z[1:n_total] .+= 0.05 .* exp.(-(x .- 0.9L) .^ 2)
            sol = Forca.ODE.solve(
                Forca.ODE.ODEProblem(f, z, (0.0, 20.0)),
                Forca.ODE.Tsit5();
                abstol=1e-9,
                reltol=1e-7,
                saveat=1.0,
            )
            first_point = findfirst(>=(-1e-9), x)
            return reduce(
                hcat, [s[first_point:(first_point + N - 1)] .- u[1] for s in sol.u]
            )
        end
        endless = pulse(4L, 4N, 1.5L, nothing)
        error_of(X) = maximum(abs, (X .- endless)[1:(N ÷ 2), :])
        @test error_of(pulse(G.L, G.N, e.width, e)) <
            0.05 * error_of(pulse(L, N, 0.0, nothing))
    end
end

@testset "synchrony and phase of a population" begin
    shown = ["RI", "syncI", "phaseI"]
    for dimension in (1, 2)
        cfg = load_config(
            GAP_II; overrides=["field.dimension=$dimension", "c=inf", "field.k_max=4"]
        )
        m, p = cfg["_model"], model_params(cfg)
        sc = sim_settings(
            cfg;
            t_end=2.0,
            save_every=1.0,
            n_x=16,
            domain_length=20.0,
            perturb="random",
            amplitude=0.1,
            show=shown,
        )
        options = Forca.field_plot_options!(m, sc)
        append!(m.record, setdiff([:VI], m.record))
        res = simulate_field(m, p, field_settings(cfg), sc; verbose=false)
        values(r, name) =
            if r isa SheetRun
                Float64.(r.sol.u[end][:, Forca.record_slot(r, name)])
            else
                collect(Forca._grid_field(r, r.sol.u[end], Forca.field_index(m, name)))
            end
        W = π * p.tauI .* values(res, :RI) .+ im .* values(res, :VI)
        Z = (1 .- conj.(W)) ./ (1 .+ conj.(W))
        @test values(res, :syncI) ≈ abs.(Z) rtol = 1e-5
        @test cis.(values(res, :phaseI)) ≈ cis.(angle.(Z)) rtol = 1e-5
        dir = mktempdir()
        Forca.save_field_run(res, dir; options...)
        back = read_field_run(cfg, dir)
        @test values(back, :syncI) ≈ values(res, :syncI) rtol = 1e-5
        @test values(back, :phaseI) ≈ values(res, :phaseI) rtol = 1e-5
    end
    m = model("gap-ii")
    @test Forca.shown_variables(m, "syncE,RE") == [:syncE, :RE]
    @test_throws ErrorException Forca.shown_variables(m, "syncX")
    @test Forca.find_quantity(m, :phaseE).cyclic &&
        Forca.find_quantity(m, :syncE).range == (0.0, 1.0)
    @test_throws ErrorException Forca.field_index(m, :syncE)      # not recorded
    wrong(section) = @test_throws ErrorException load_model(tmp_model(FOLD_MODEL * section))
    ok = load_model(tmp_model(FOLD_MODEL * "\nquantities:\n  twice: 2*x\n"))
    @test Forca.quantity_function(ok, ok.quantities[1])([1.5], [0.0]) == 3.0
    wrong("\nquantities:\n  x: 2*x\n")
    wrong("\nquantities:\n  twice: 2*nothere\n")
    wrong("\nquantities:\n  twice:\n    value: 2*x\n    rnge: [0, 1]\n")
    wrong("\nquantities:\n  twice:\n    value: 2*x\n    range: [1, 0]\n")
end

@testset "automatic grid" begin
    m = model("gap-ii")
    p = model_params(m; sigmaEE=2.0, sigmaIE=4.0, sigmaEI=1.0, sigmaII=0.5)
    fs, quiet = Forca.FieldSettings([0.0, 0.25, 0.5, 5.0]), [-1.0, 1.0, -1.0, -1.0]
    points(k, L; growth=quiet, p=p) = Forca.automatic_ring_points(m, p, fs, growth, k, L)
    # three points across the shortest kernel, within 24 to 96 per wavelength
    @test points(2π / 10, 100.0) == 600
    @test points(0.25, 100.0) == Forca.next_even(96 * 100 * 0.25 / 2π)
    @test points(2π / 1.0, 100.0) == 2400
    @test points(
        0.25, 100.0; p=model_params(m; sigmaEE=2.0, sigmaIE=4.0, sigmaEI=1.0, sigmaII=0.01)
    ) == Forca.next_even(96 * 100 * 0.25 / 2π)
    @test points(0.0, 1.0) == 64
    # every growing wavenumber, up to the end of the dispersion relation
    @test Forca.unstable_points(fs, quiet, π) == 0.5
    @test Forca.unstable_points(fs, ones(4), π) == 5.0
    @test Forca.unstable_points(fs, -ones(4), π) == 0.0
    # a sheet: 16 per wavelength, between 48 and 192
    @test Forca.automatic_sheet_points(fs, quiet, 2π / 10, 60.0) == 96
    @test Forca.automatic_sheet_points(fs, quiet, 0.0, 60.0) == 48
    @test (@test_logs (:warn, r"about 320 points") Forca.automatic_sheet_points(
        fs, quiet, 2π / 10, 200.0
    )) == 192
    line = Forca.describe_grid("ring", m, p, Dict{String,Any}(), 100.0, 600, 2π / 25)
    @test occursin("600 points on a ring of length 100", line) &&
        occursin("chosen automatically", line)
    @test occursin("150 points per wavelength, 3 per shortest kernel scale", line)
    @test occursin(
        "64 × 64 points on a square of side 100, spacing 1.56 (set by n_x)",
        Forca.describe_grid("sheet", m, p, Dict{String,Any}("n_x" => 64), 100.0, 64, 0.0),
    )
    # n_x wins over the automatic grid; a coarse one gives a warning
    q = model_params(m)
    u, f = find_steady_states(m, q)[1], field_settings(m, q; k_max=5.0, n_k=40)
    sc = Dict{String,Any}("k" => 1.0)
    _, N, _ = Forca.choose_ring(u, m, q, f, sc)
    @test (@test_logs Forca.choose_ring(
        u, m, q, f, merge(sc, Dict("n_x" => N ÷ 2 + N ÷ 2 % 2))
    ))[2] == N ÷ 2 + N ÷ 2 % 2
    @test (@test_logs (:warn, r"automatic grid") Forca.choose_ring(
        u, m, q, f, merge(sc, Dict("n_x" => 16))
    ))[2] == 16
end

@testset "random starts: smooth, and independent for each variable" begin
    rough, smooth = (
        Forca.random_shape(Forca.Random.MersenneTwister(1), (256,), 100.0, len) for
        len in (0.0, 10.0)
    )
    next(v) = sum(v .* circshift(v, 1)) / sum(abs2, v)
    @test abs(next(rough)) < 0.3 && next(smooth) > 0.99
    @test sum(abs2, smooth) / 256 ≈ 1
    @test size(
        Forca.random_shape(Forca.Random.MersenneTwister(1), (16, 16), 100.0, 10.0)
    ) == (256,)
    @test_throws ErrorException Forca.noise_length(Dict("noise_length" => -1))
    for dimension in (1, 2)
        cfg = load_config(GAP_II; overrides=["field.dimension=$dimension", "field.k_max=4"])
        use_bank_entry!(cfg, "stripes")
        m, p, fs = cfg["_model"], model_params(cfg), field_settings(cfg)
        base = sim_settings(
            cfg;
            t_end=1.0,
            save_every=1.0,
            n_x=32,
            domain_length=40.0,
            perturb="random",
            amplitude=0.02,
        )
        # how far R_E and R_I start from the steady state, as a share of it
        function moved(settings...)
            res = simulate_field(
                m, p, fs, merge(base, Dict{String,Any}(settings...)); verbose=false
            )
            return if res isa SheetRun
                eachcol(res.sol.u[1][:, 1:2] ./ res.sol.u[1][1:1, 1:2])
            else
                [
                    res.sol.u[1][((i - 1) * 32 + 1):(i * 32)] ./
                    res.sol.u[1][(i - 1) * 32 + 1] for i in (1, 3)
                ]
            end
        end
        E, I = moved()
        @test E ≈ I
        E, I = moved("independent_noise" => true)
        @test !isapprox(E, I; rtol=1e-3)
    end
end
