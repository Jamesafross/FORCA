# Naming what a run on a sheet did, and the stability of stripes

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

@testset "sets that stay static" begin
    g = SheetGrid(20.0, 24)
    m, k, ts = sheet_model("gap-ii"), 3 * 2π / g.L, collect(0.0:0.25:60.0)
    run(f) = made_up_run(f, m, g, ts; λ=complex(0.1))
    outcome(f) = Forca.window_outcome(run(f), 50.0)[1]
    @test outcome((x, y, t) -> 0.1 * cos(k * x)) == "static"
    @test outcome((x, y, t) -> 0.1 * cos(k * x - 0.5t)) == "moves"
    @test outcome((x, y, t) -> 0.1 * sin(0.7t)) == "moves"
    @test outcome((x, y, t) -> 1e-3 * exp(0.1t) * cos(k * x)) == "unfinished"
    # grows too slowly for "developing", but is not at rest either
    @test outcome((x, y, t) -> 0.05 * exp(0.01t) * cos(k * x)) == "unfinished"
    # still at the unstable starting state
    @test outcome((x, y, t) -> 0.0) == "unfinished"
    @test outcome((x, y, t) -> 0.2) == "uniform"
    shape, size = pattern_change(
        run((x, y, t) -> 0.1 * exp(0.01t) * cos(k * x)); window=60.0
    )
    @test shape < 1e-5
    @test size ≈ 0.4 rtol = 0.01

    # the monitor keeps the last frames only and can end the run
    cfg = load_config(
        GAP_II;
        results_root=mktempdir(),
        overrides=[
            "model=gap-ii-conductance",
            "etaE=0.5",
            "etaI=0.5",
            "kappavI=0.4",
            "field.dimension=2",
            "field.k_max=4.0",
            "field.n_k=20",
            "sample.n=4",
            "simulate_space.n_x=16",
            "simulate_space.n_wavelengths=2",
            "simulate_space.directions=2",
        ],
    )
    looks = Float64[]
    look(res) = (push!(looks, res.sol.t[end]); length(looks) == 3)
    res = simulate_space(
        cfg["_model"],
        model_params(cfg),
        field_settings(cfg),
        sim_settings(cfg; t_end=100.0, save_every=0.5);
        verbose=false,
        monitor=(; every=10.0, frames=5, stop=look),
    )
    @test looks ≈ [10, 20, 30] && res.trace.t[end] ≈ 30 && res.sol.t ≈ [0; 20:2:30]

    # sorts the turing sets of a search and saves the static ones; this one has no turing
    # mode
    root = cfg["_results_root"]
    file = joinpath(root, "neural-field", "sample", "sets_by_regime.toml")
    save_regime_sets(
        file, Dict("turing" => [Dict("etaE" => 0.5)], "static" => [Dict("etaE" => 9.0)])
    )
    checks = run_static(cfg)
    @test only(checks).outcome == "error"
    # an old list of static sets is replaced
    @test collect(keys(load_regime_sets(file))) == ["turing"]
    @test startswith(readlines(joinpath(dirname(file), "static.csv"))[2], "1,,error")
    set_field_dimension!(cfg["_model"], 1)
    @test_throws ErrorException run_static(cfg)
end

@testset "stripes on a sheet" begin
    m = set_field_dimension!(load_model(RING_MODEL), 2)
    p = model_params(m; beta=3.0, h=0.5)
    L = field_level(m, field_settings(m, p; k_max=6.0, n_k=60))
    o = only(filter(o -> o.type == :turing, find_onsets(L, p, "beta", [0.0], (0.2, 3.0))))
    br = follow_pattern(
        m,
        p,
        "beta",
        o.param,
        o.k,
        o.state,
        (0.2, 1.2o.param);
        unstable_above=o.unstable_above,
        scale=0.1o.param,
    )
    q = br.points[end]
    H, pv = size(q.U, 1) - 1, Forca.set_param(p, "beta", q.param)
    u = q.U[[1:(H + 1); H:-1:2], 1]
    N = 2H
    modes = [j < H ? j : j - N for j in 0:(N - 1)]
    F = [cis(2π * a * x / N) for x in 0:(N - 1), a in modes]
    # convolution of something with wavenumbers k(modes + shift) across the stripes and qy
    # along them, as a plain sum
    conv(shift, qy) =
        F * (
            sheet_transfer.(:wizard_hat, 1.0, Inf, hypot.(o.k .* (modes .+ shift), qy)) .*
            F'
        ) ./ N
    f = 1 ./ (1 .+ exp.(-pv.beta .* (u .- pv.h)))
    @test maximum(abs, -u .+ pv.A .* real.(conv(0, 0.0) * f)) < 1e-8
    # growth rates on the whole wavelength, one problem for each wavenumber
    slope = pv.beta .* f .* (1 .- f)
    growth(shift, qy) =
        sort(real.(eigvals(-I + pv.A .* conv(shift, qy) .* transpose(slope))), rev=true)
    sliding = growth(0, 0.0)
    deleteat!(sliding, argmin(abs.(sliding)))
    worst = maximum(
        [
            sliding[1];
            [growth(s, j * o.k / 6)[1] for s in (0, 0.5) for j in 0:7 if (s, j) != (0, 0)]
        ],
    )
    @test stripe_growth(m, pv, o.k, q.U) ≈ worst atol = 1e-6
    # with delays: "stripes" without any contrast grow like the exact modes of the uniform
    # state
    cfg = load_config(
        joinpath(NF, "params", "neural-field-turing.toml"); overrides=["field.dimension=2"]
    )
    use_bank_entry!(cfg, "stripes")
    w, pw = cfg["_model"], model_params(cfg)
    field_dimension(w) == 2 || set_field_dimension!(w, 2)
    uw = find_steady_states(w, pw)[end]
    blocks = Forca._stripe_blocks(w, without_delays(w, pw), 0.4, repeat(uw', 5))
    exact = field_eigen(uw, w, pw, 0.19)[1][1]
    @test real(exact) > 0 && abs(imag(exact)) < 1e-9
    @test blocks(1, 0.19; delays=pw) ≈ real(exact) atol = 1e-6
    @test blocks(1, 0.19) > 1.01real(exact)                 # and faster without
    # conduction speeds are the only thing without_delays changes
    g = sheet_model("gap-ii")
    pg = model_params(g; c=0.7)
    @test without_delays(g, pg) == merge(pg, (; c=Inf))
end
