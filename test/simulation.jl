# Runs in time, and how their end is described (src/simulation)

# The ring simulation must linearise to exactly field_matrix at each mode.
@testset "field simulation matches the dispersion relation" begin
    for name in ("gap-ii-conductance", SLOW_MODEL), c in (1.0, Inf)
        m = model(name)
        p = model_params(m; c)
        u = find_steady_states(m, p)[1]
        L, N, j = 4 * 2π / 1.5, 32, 4
        g = RingGrid(L, N)
        F = field_rhs(m, p, g)
        y = Forca.homogeneous_field_state(F, u)
        du = zeros(length(y))
        F(du, y, nothing, 0.0)
        @test maximum(abs, du) < 1e-8
        λ, v = leading_mode(field_matrix(u, m, p, 2π * j / L))
        h = 1e-6
        yp = Forca.add_field_mode!(copy(y), F, v, j, h)
        dup = zeros(length(y))
        F(dup, yp, nothing, 0.0)
        target = Forca.add_field_mode!(zeros(length(y)), F, λ .* v, j, 1.0)
        @test maximum(abs, (dup .- du) ./ h .- target) < 1e-4 * (1 + maximum(abs, target))
    end
end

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

@testset "progress bar" begin
    count_to(n, stop=n; options...) = sprint() do io
        Forca.with_progress(
            bar -> foreach(i -> Forca.advance!(bar, i), 1:stop),
            "t =",
            n;
            io,
            options...,
        )
    end
    # over before the first update
    @test count_to(4) == ""
    @test count_to(4; wait=0.0, shown=false) == ""
    # a log file: plain lines
    lines = split(chomp(count_to(4; wait=0.0)), '\n')
    @test length(lines) == 5
    @test startswith(lines[2], "  t = 2 of 4 (50%), 0 s elapsed, ~0 s left")
    @test lines[end] == "  t = 4 of 4 (100%), took 0 s"
    # a terminal: one line, redrawn
    drawn = split(count_to(4; wait=0.0, terminal=true), "\r\e[K")
    @test occursin("[" * "="^12 * " "^12 * "]", drawn[3]) ||
        occursin("[" * "="^15 * " "^15 * "]", drawn[3])
    @test !any(contains('\n'), drawn[1:(end - 1)]) && all(d -> length(d) < 80, drawn)
    # ended early
    @test endswith(count_to(4, 3; wait=0.0), "  t = 3 of 4 (75%), took 0 s\n")
    # the time left follows the recent speed: 50 units in 10 s, then 10 units in 20 s
    bar = Forca.ProgressBar("t =", 100; io=IOBuffer())
    bar.started, bar.position, bar.marks = 0.0,
    60.0,
    [(0.0, 0.0), (10.0, 50.0), (20.0, 55.0), (30.0, 60.0)]
    @test Forca.seconds_left(bar, 30.0) ≈ 80
    @test Forca._hms.([59.7, 119.8, 3600, 3725]) ==
        ["1 min 0 s", "2 min 0 s", "1 h 0 min", "1 h 2 min"]
    # it does not change the solution
    m = tmp_model(FOLD_MODEL) |> load_model
    runs = [
        simulate(m, m.defaults, [0.5], (0.0, 5.0); progress) for progress in (false, true)
    ]
    @test runs[1].u == runs[2].u
end
