# Steady branches: no jumps, and nothing missed (src/continuation/branches.jl)

@testset "steady-state branches do not jump at a fold (Wilson–Cowan)" begin
    # Near the lower fold a step could converge to the upper steady state: the branch then
    # crossed the gap and reported Hopf points that are not there
    cfg = load_config(joinpath(ROOT, "examples", "params", "wilson-cowan.toml"))
    m, settings = cfg["_model"], Forca.continuation_settings(cfg)
    kinds(b) = [s.type for s in b.specialpoint if s.type != :endpoint]
    # how often a branch passes the parameter value P
    passes(b, P) =
        count(i -> (b.param[i] - P) * (b.param[i + 1] - P) < 0, 1:(length(b) - 1))
    for (change, bifurcations) in (
        (Q=0.0,) => [:fold, :fold, :hopf],
        (Q=-0.5,) => [:fold, :fold, :hopf],
        (Q=-0.2,) => [:fold, :fold, :hopf],
        (Q=0.2,) => [:fold, :fold, :hopf, :hopf],
        (Q=-1.0,) => [:fold, :fold, :hopf],
        (c2=11.0,) => [:fold, :fold, :hopf],
        (c1=15.0,) => [:fold, :fold, :hopf, :hopf],
        # the eigenvalues become complex within the step that crosses the second fold
        (c3=12.5,) => [:fold, :fold, :hopf],
    )
        p = model_params(m; change...)
        b = only(Forca.equilibrium_branches(m, p, "P", (0.0, 2.5); settings))
        @test kinds(b) == bifurcations
        steps = [
            Forca._step_length([b.sol[i + 1].x; b.sol[i + 1].p], [b.sol[i].x; b.sol[i].p])
            for i in 1:(length(b.sol) - 1)
        ]
        @test maximum(steps) < 3 * settings.dsmax
        # as many steady states as a search without continuation finds
        for P in (0.3, 0.95, 1.06, 1.3, 2.2)
            found = find_steady_states(m, Forca.set_param(p, "P", P))
            @test passes(b, P) == length(found)
        end
    end
end

@testset "no jumps at large steps, and sharp turns are followed" begin
    # At these steps a jump can be shorter than the step, so its length does not show it
    cfg = load_config(joinpath(ROOT, "examples", "params", "wilson-cowan.toml"))
    m = cfg["_model"]
    settings = Forca.setproperties(Forca.continuation_settings(cfg); dsmax=0.1)
    for (change, n_hopf) in ((Q=0.0,) => 1, (Q=-0.5,) => 1, (Q=-0.1,) => 1, (Q=0.4,) => 2)
        p = model_params(m; change...)
        b = only(Forca.equilibrium_branches(m, p, "P", (0.0, 2.5); settings))
        @test count(s -> s.type == :fold, b.specialpoint) == 2
        @test count(s -> s.type == :hopf, b.specialpoint) == n_hopf
    end

    turning(equation) = load_model(tmp_model("""
                           name: turning
                           parameters:
                             a: 0.5
                           variables:
                             x: [-3.0, 3.0]
                           equations:
                             x: $equation
                           """))
    # folds much sharper than a step, at the steps of the example
    settings = Forca.continuation_settings(cfg)
    for (equation, folds) in (
        "a + 0.01*x - x^3" => [-3.849e-4, 3.849e-4],
        "a - 20*sqrt(x^2 + 1e-4)" => [0.2],
        "a + tanh(x/0.01) - 2*x" => [-0.93709, 0.93709],
    )
        t = turning(equation)
        b = only(Forca.equilibrium_branches(t, model_params(t), "a", (-2.0, 2.0); settings))
        @test sort([s.param for s in b.specialpoint if s.type == :fold]) ≈ folds rtol = 1e-3
    end
end

@testset "no bifurcation is lost in a step with two, or at the edge of the range" begin
    cfg = load_config(joinpath(ROOT, "examples", "params", "wilson-cowan.toml"))
    m = cfg["_model"]
    for (change, bifurcations) in (
        # a fold and a Hopf point 3e-6 apart
        (aE=1.25,) =>
            [:fold => 1.021253, :fold => 0.866652, :hopf => 0.866655, :hopf => 1.550403],
        # a Hopf point in the last step
        (c2=15.0,) =>
            [:fold => 1.094395, :fold => 0.979877, :hopf => 0.980197, :hopf => 2.473974],
        # a fold close to the lower edge: the last step went across to another branch
        (Q=-1.4,) => [:fold => 1.056588, :fold => 0.029790, :hopf => 0.730787],
    )
        for step in (0.02, 0.1)
            settings = Forca.ContinuationSettings(; ds=0.01, dsmax=step, max_steps=2000)
            p = model_params(m; change...)
            b = only(Forca.equilibrium_branches(m, p, "P", (0.0, 2.5); settings))
            found = [s for s in b.specialpoint if s.type != :endpoint]
            @test [s.type for s in found] == first.(bifurcations)
            @test [s.param for s in found] ≈ last.(bifurcations) atol = 1e-5
            # a steady state is listed with each of them
            @test all(
                s -> maximum(abs, rhs(s.x, m, set_param(p, "P", s.param))) < 1e-7, found
            )
            @test all(s -> s.idx <= length(b), found)
        end
    end
end

@testset "a branch that stops inside the range says so" begin
    # a corner: no step leads round it
    m = load_model(tmp_model("""
           name: corner
           parameters:
             a: 0.5
           variables:
             x: [-2.0, 2.0]
           equations:
             x: a - 5*abs(x)
           """))
    branches(settings) =
        Forca.equilibrium_branches(m, model_params(m), "a", (-1.0, 1.0); settings)
    from_here = ContinuationSettings(; n_seeds=1)
    b = @test_logs (:warn, r"stopped at a = .*continuation.dsmin=1.0e-6") match_mode = :any begin
        branches(from_here)
    end
    stop(bs) = minimum(minimum(x.param) for x in bs)
    @test 0 <= stop(b) < 0.02
    # smaller steps come closer
    closer = Forca.setproperties(from_here; dsmin=1e-7)
    @test stop(branches(closer)) < stop(b)
    # a largest step below the initial one is possible
    short = Forca.setproperties(from_here; dsmax=0.005)
    @test length(first(branches(short))) > length(first(b))
end
