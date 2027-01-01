# Static patterns (src/continuation/patterns)

@testset "static patterns: branch, folds, stability" begin
    # one population, u' = -u + w ⊗ f(u): weakly nonlinear theory says which way the
    # pattern branches off
    ring = load_model(RING_MODEL)
    W(k) = -8.0 * kernel_transfer(:wizard_hat, 1.0, Inf, k)
    outcomes = map((0.0, 1.5)) do h
        p = model_params(ring; h, beta=0.9)
        L = field_level(ring, field_settings(ring, p; k_max=6.0, n_k=60))
        o = only(
            filter(o -> o.type == :turing, find_onsets(L, p, "beta", [0.0], (0.2, 1.0)))
        )
        # f and its derivatives at u = 0 (the uniform state: the kernel is balanced)
        f = 1 / (1 + exp(o.param * h))
        f1 = o.param * f * (1 - f)
        f2, f3 = o.param^2 * f * (1 - f) * (1 - 2f) / 2,
        o.param^3 * f * (1 - f) * (1 - 6f + 6f^2) / 6
        @test f1 * W(o.k) ≈ 1 atol = 1e-8
        cubic = 0.75 * f3 + f2^2 * W(2o.k) / (1 - f1 * W(2o.k))
        br = follow_pattern(
            ring,
            p,
            "beta",
            o.param,
            o.k,
            o.state,
            (0.2, 0.9);
            unstable_above=o.unstable_above,
            scale=0.05,
        )
        @test br.subcritical == (cubic > 0)
        # the branch solves the equations, and its tangent spectrum has the sliding mode
        q = br.points[end]
        @test maximum(
            abs,
            pattern_residual(
                ring,
                Forca.set_param(p, "beta", q.param),
                HalfWave(o.k, size(q.U, 1) - 1),
                q.U,
            ),
        ) < 1e-9
        pattern_stability!(br, L, p)
        (; br, cubic, p)
    end
    @test sort([x.cubic > 0 for x in outcomes]) == [false, true]
    for x in outcomes
        r = bistable_ranges(x.br)
        if !x.br.subcritical
            @test isempty(r)
            continue
        end
        @test length(r) == 1 && r[1][2] == x.br.onset && r[1][1] == only(x.br.folds)
        # simulate inside the range: the pattern stays, and the same shape made small
        # dies out
        β = (r[1][1] + r[1][2]) / 2
        q = argmin(q -> abs(q.param - β), filter(q -> q.growth < 0, x.br.points))
        pv, H = Forca.set_param(x.p, "beta", q.param), size(q.U, 1) - 1
        F = field_rhs(ring, pv, RingGrid(2π / x.br.k, 2H))
        u0 = q.U[[1:(H + 1); H:-1:2], 1]
        stay, die = (
            Forca.ODE.solve(
                Forca.ODE.ODEProblem(F, a .* u0, (0.0, 5000.0)),
                Forca.ODE.Tsit5();
                reltol=1e-8,
                abstol=1e-10,
            ).u[end] for a in (1.05, 0.05)
        )
        @test maximum(abs, stay .- u0) < 1e-3 * maximum(abs, u0)
        @test maximum(abs, die) < 1e-3 * maximum(abs, u0)
    end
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
