# Saying what a run ended in: static, moving, oscillating (src/simulation)

@testset "classifying field dynamics" begin
    m = model("gap-ii")
    n = n_variables(m)
    g = RingGrid(20.0, 32)
    r = variable_index(m, m.record[1])
    u = fill(0.5, n)
    k = 2π * 3 / g.L
    ts = collect(0.0:0.25:100.0)
    # a fake simulation: u_r(x, t) = 0.5 + f(x, t), other variables constant
    fake(f; retcode=:Success) = begin
        ys = [
            begin
                y = repeat(u, inner=g.N)
                y[((r - 1) * g.N + 1):(r * g.N)] .+= f.(g.x, t)
                y
            end for t in ts
        ]
        (; model=m, g, u, sol=(; t=ts, u=ys, retcode))
    end
    cl(f; kw...) = classify_dynamics(fake(f; kw...); window=50.0)
    @test cl((x, t) -> 1e-3 * exp(-t) * cos(k * x)).label == "steady"
    @test cl((x, t) -> 0.0).detail == "starting state"
    @test cl((x, t) -> 0.1).detail == "other homogeneous state"
    c = cl((x, t) -> 0.1 * sin(0.7t))
    @test c.label == "hopf" && isapprox(c.omega, 0.7; rtol=0.02)
    c = cl((x, t) -> 0.1 * cos(k * x))
    @test c.label == "turing" && c.k_dom ≈ k
    c = cl((x, t) -> 1e-3 * exp(0.03t) * cos(k * x))
    @test c.label == "turing" && occursin("still growing", c.detail)
    c = cl((x, t) -> 0.1 * cos(k * x - 0.5t))
    @test c.label == "turing_hopf" &&
        c.detail == "travelling wave" &&
        isapprox(c.omega, 0.5; rtol=0.02)
    @test cl((x, t) -> 0.1 * cos(k * x) * cos(0.5t)).detail == "standing wave"
    @test cl((x, t) -> 0.1 * cos(k * x) + 0.2 * sin(0.3t)).detail ==
        "pattern with bulk oscillation"
    @test cl((x, t) -> 0.01 * cos(k * x) + 0.2 * sin(0.3t)).label == "hopf"
    c = cl((x, t) -> 0.1 * cos(k * x) + 1e-3 * t)
    @test c.label == "turing" && occursin("drifting", c.detail)
    @test cl((x, t) -> 0.1; retcode=:Unstable).label == "diverged"
    @test cl(
        (x, t) -> 0.1 * sum(cos(j * 2π / g.L * x + sqrt(j) * t + j^2) for j in 1:12)
    ).label == "irregular"
    # the label of a single run says the same as that of a sampled one
    single(f) = Forca.classify_field_run(fake((x, t) -> f(x, t) * min(1, 1e-3 + t / 20)))[1]
    @test single((x, t) -> 0.1 * cos(k * x)) == "static pattern"
    @test single((x, t) -> 0.1 * cos(k * x) + 0.2 * sin(0.7t)) ==
        "pattern with bulk oscillation"
    @test single((x, t) -> 0.1 * (1 + 0.3sin(0.7t)) * cos(k * x)) ==
        "pattern with bulk oscillation"
    @test single((x, t) -> 0.2 * sin(0.7t)) == "bulk oscillation"
    @test single((x, t) -> 0.1 * cos(k * x - 0.5t)) == "waves"
    @test linear_label([0.0, 1.0, 2.0], ComplexF64[-1, 0.5, -1]) == "turing"
    @test linear_label([0.0, 1.0], ComplexF64[-1, -0.5]) == "stable"
end

@testset "the end of a run that starts large" begin
    # both the uniform state and stripes are stable here: a large start keeps the
    # stripes, a smaller one loses them
    cfg = load_config(
        joinpath(NF, "params", "neural-field-sweep.toml");
        overrides=["simulate_space.set=bank:hysteresis", "etaE=5.5"],
    )
    m, p, L, u = Forca.load_set(cfg, "simulate_space")
    ending(a) = Forca.classify_field_run(
        simulate_space(
            m,
            p,
            L.field,
            Dict{String,Any}(
                "perturb" => "eigenvector",
                "amplitude" => a,
                "k" => 0.2412,
                "n_wavelengths" => 1,
                "n_x" => 64,
                "t_end" => 150.0,
            );
            state=u,
            verbose=false,
        ),
    )[1]
    @test ending(1.0) == ending(2.0) == "static pattern"
    @test ending(0.3) == ending(0.01) == "decayed to homogeneous steady state"
end

@testset "how a time series ends" begin
    t = 0:0.1:100
    @test startswith(Forca.describe_end(t, fill(2.0, length(t)), :x), "Settled")
    @test Forca.describe_end(t, 0.5 .+ exp.(-t), :x) == "Settled to a steady state: x = 0.5"
    @test occursin("period ≈ 6.28", Forca.describe_end(t, sin.(t), :x))
    @test startswith(Forca.describe_end(t, 0.01 .* t, :x), "Still changing")
    # swings that die away; and pulses with long quiet phases, which do not
    @test Forca.describe_end(t, 0.5 .+ exp.(-0.2t) .* sin.(t), :x) ==
        "Settled to a steady state: x = 0.5"
    @test startswith(
        Forca.describe_end(t, [exp(-10 * (mod(s, 30) - 5)^2) for s in t], :x), "Oscillating"
    )
end

@testset "patterns on a sheet" begin
    g = SheetGrid(20.0, 24)
    k0 = 2π / g.L
    X = [(x, y) for y in g.axis.x for x in g.axis.x]
    # a plane wave along (3, 2) is found with its direction and power
    w = wave_directions(g, [cos(3k0 * x + 2k0 * y + 0.4) for (x, y) in X])
    best = w[argmax([q[3] for q in w])]
    @test best[1] ≈ 3k0 && best[2] ≈ 2k0 && best[3] ≈ 0.5 && sum(q[3] for q in w) ≈ 0.5
    m = sheet_model("gap-ii")
    ts = collect(0.0:0.25:60.0)
    fake(f; kw...) = made_up_run(f, m, g, ts; kw...)
    cl(f; kw...) = classify_dynamics(fake(f; kw...); window=50.0)
    @test cl((x, y, t) -> 0.0).label == "steady"
    b = cl((x, y, t) -> 0.1 * sin(0.7t))
    @test b.label == "hopf" && isapprox(b.omega, 0.7; rtol=0.03)
    s = cl((x, y, t) -> 0.1 * cos(3k0 * x))
    @test s.label == "turing" && s.k_dom ≈ 3k0 && s.stripes > 0.99
    h = cl((x, y, t) -> 0.1 * (cos(3k0 * x) + cos(3k0 * y)))
    @test h.label == "turing" && h.stripes < 0.01
    t = cl((x, y, t) -> 0.1 * cos(3k0 * x + 2k0 * y - 0.5t))
    @test t.label == "turing_hopf" && isapprox(t.omega, 0.5; rtol=0.03)
    # a wave as long as the sheet, when a shorter one was predicted
    @test occursin(
        "as large as the domain", cl((x, y, t) -> 0.1 * cos(k0 * x - 0.5t)).detail
    )
    unstable = complex(0.02)
    # groups of eight pulses, then quiet: in step, or passing over the sheet as a wave
    burst(s) = 0.1 * (mod(s, 16) < 8 ? sin(π * s)^2 : 0.0)
    together = cl((x, y, t) -> burst(t) * (1 + 0.1 * cos(3k0 * x)); λ=unstable)
    @test together.label == "bursting" &&
        together.burst_period ≈ 16 &&
        together.burst_pulses == 8 &&
        together.sync > 0.9 &&
        together.burst_sync > 0.9
    apart = cl((x, y, t) -> burst(t + 16x / g.L); λ=unstable)
    @test apart.label == "bursting" &&
        apart.burst_period ≈ 16 &&
        apart.sync < 0.1 &&
        occursin("different places", apart.detail)
    # bursts everywhere at once, whose pulses reach different places at different times
    waves = cl(
        (x, y, t) -> 0.1 * (mod(t, 16) < 8) * (1 + sin(2π * t + 3k0 * x)) / 2; λ=unstable
    )
    @test waves.label == "bursting" &&
        waves.burst_sync > 0.8 &&
        waves.sync < 0.8 &&
        occursin("pass over it as waves", waves.detail)
    @test isnan(t.burst_period) && t.sync < 0.01 && b.sync ≈ 1
    # growth is read before the peak, even if the mode is smaller again later
    grown = fake((x, y, t) -> 0.0)
    amplitude = [t < 40 ? 1e-4 * exp(0.2t) : 1e-6 for t in ts]
    @test measured_growth(Forca.setproperties(grown, (; trace=(; t=ts, mode=amplitude)))) ≈
        0.2 rtol = 1e-6
    # from an unstable state: unfinished while the pattern still grows (or the noise
    # still dies away), finished once it has saturated or moves at constant size
    @test cl((x, y, t) -> 1e-3 * exp(0.02t) * cos(3k0 * x); λ=unstable).label ==
        "developing"
    @test cl((x, y, t) -> 0.1 * exp(-0.05t) * cos(9k0 * x); λ=unstable).label ==
        "developing"
    @test cl((x, y, t) -> 0.1 * cos(3k0 * x); λ=unstable).label == "turing"
    @test cl((x, y, t) -> 0.1 * cos(3k0 * x - 0.5t); λ=0.02 + 0.5im).label == "turing_hopf"
    @test cl((x, y, t) -> 0.1 * exp(-0.05t) * cos(3k0 * x); λ=complex(-0.05)).label !=
        "developing"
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
        res = simulate_space(m, p, field_settings(cfg), sc; verbose=false)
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
