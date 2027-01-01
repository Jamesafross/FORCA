# Starting states of a field simulation (src/simulation/field_start.jl)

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
        res = simulate_space(m, p, field_settings(cfg), sc; verbose=false)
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
        run(settings...) = simulate_space(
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
            res = simulate_space(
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
