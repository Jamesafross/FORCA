using Forca, Test, LinearAlgebra

const ROOT = pkgdir(Forca)
const MODELS = joinpath(ROOT, "examples", "models")
const NF = joinpath(ROOT, "projects", "example-neural-field")
# the neural field setup of these tests
const GAP_II = joinpath(NF, "params", "neural-field.toml")
# a model by name: examples/models or projects/*/models
model(name; kw...) = load_model(Forca.resolve_model_path(name, pwd()); kw...)

# the files of a folder; a project can do without models/ or params/
files_in(dir) = isdir(dir) ? readdir(dir; join=true) : String[]

# A model file written on the fly
function tmp_model(text)
    path = tempname() * ".yaml"
    write(path, text)
    return path
end

# gap-ii with two slow variables that spread by diffusion: K, positive, which shifts the
# drives, and A
const SLOW_MODEL = tmp_model(
    replace(
        read(joinpath(NF, "models", "gap-ii.yaml"), String),
        "name: gap-ii\n" => "name: slow-field\n",
        "\nparameters:\n" => "\nparameters:\n  tauK: 100.0\n  tauA: 200.0\n  gK: 1.0\n  DK: 1.0\n  DA: 0.5\n",
        "\nexpressions:\n" => "  K:\n    range: [1.0, 100.0]\n    positive: true\n  A: [0.0, 10.0]\n\nexpressions:\n",
        "VE: (etaE " => "VE: (etaE + gK*log(K) ",
        "\nfield:\n" => "  K: (1 - K + RE + RI)/tauK\n  A: (-A + RE + RI)/tauA\n\nfield:\n  diffusion:\n    K: DK/tauK\n    A: DA/tauA\n",
    ),
)

const FOLD_MODEL = """
name: fold
parameters:
  mu: 1.0
variables:
  x: [-3.0, 3.0]
equations:
  x: mu - x^2
"""

@testset "Forca" begin
    @testset "model files" begin
        m = load_model(tmp_model(FOLD_MODEL))
        @test n_variables(m) == 1
        @test user_parameters(m) == [:mu]
        p = model_params(m)
        @test rhs([0.5], m, p) ≈ [0.75]
        @test jacobian([0.5], m, p) ≈ reshape([-1.0], 1, 1)
        @test model_params(m; mu=2.0).mu == 2.0
        @test_throws ErrorException model_params(m; nu=2.0)
        # unknown names and disallowed functions are refused
        @test_throws ErrorException load_model(
            tmp_model(replace(FOLD_MODEL, "mu - x^2" => "mu - y^2"))
        )
        @test_throws ErrorException load_model(
            tmp_model(replace(FOLD_MODEL, "mu - x^2" => "run(x)"))
        )
        @test_throws ErrorException load_model(
            tmp_model(replace(FOLD_MODEL, "  x: mu - x^2" => ""))
        )
        # expressions are substituted in order
        m2 = load_model(
            tmp_model(
                FOLD_MODEL * "expressions:\n  sq: x^2\n  twice: 2*sq\n" |>
                s -> replace(s, "mu - x^2" => "mu - twice"),
            ),
        )
        @test rhs([1.5], m2, model_params(m2)) ≈ [1.0 - 4.5]
        # variable shorthand: bare name (default range), just a range, or a mapping
        m3 = load_model(tmp_model("""
        parameters:
          a: 1.0
        variables:
          x:
          y: [-2.0, 2.0]
          r:
            range: [0.1, 10.0]
            positive: true
        equations:
          x: a - x
          y: x - y
          r: 1 - r
        """))
        @test [v.range for v in m3.variables] == [(-10.0, 10.0), (-2.0, 2.0), (0.1, 10.0)]
        @test m3.variables[3].positive && m3.variables[3].log_scale
        # every example and project model loads, and is found by name
        for d in Forca.model_dirs(), f in readdir(d)
            endswith(f, ".yaml") || continue
            @test load_model(joinpath(d, f)) isa Model
            @test Forca.resolve_model_path(splitext(f)[1], pwd()) == joinpath(d, f)
        end
        @test any(
            d -> endswith(d, joinpath("example-neural-field", "models")), Forca.model_dirs()
        )
        # projects in a folder of your own: found by name, results where those of Forca's
        # own projects go
        mktempdir() do dir
            mkpath(joinpath(dir, "mine", "models"))
            mkpath(joinpath(dir, "mine", "params"))
            write(joinpath(dir, "mine", "models", "my-fold.yaml"), FOLD_MODEL)
            params = joinpath(dir, "mine", "params", "my-params.toml")
            write(params, "model = \"../models/my-fold.yaml\"\n")
            @test isnothing(Forca.CLI.find_params("my-params"))
            @test Forca.CLI.results_root(params) ==
                joinpath(dir, "mine", "params", "results")
            withenv("FORCA_PROJECTS" => dir) do
                @test Forca.CLI.find_params("my-params") == params
                @test Forca.resolve_model_path("my-fold", pwd()) ==
                    joinpath(dir, "mine", "models", "my-fold.yaml")
                @test Forca.CLI.results_root(params) == joinpath(ROOT, "results")
                withenv("FORCA_RESULTS" => joinpath(dir, "out")) do
                    @test Forca.CLI.results_root(params) ==
                        Forca.CLI.results_root(GAP_II) ==
                        joinpath(dir, "out")
                end
            end
        end
    end

    @testset "project defaults: excitation reaches further than inhibition" begin
        longer(p, lo, hi) =
            min(lo(p["sigmaEE"]), lo(p["sigmaIE"])) >=
            max(hi(p["sigmaEI"]), hi(p["sigmaII"]))
        for project in readdir(joinpath(ROOT, "projects"); join=true)
            for f in files_in(joinpath(project, "models"))
                p = model_params(load_model(f))
                hasproperty(p, :sigmaEE) &&
                    @test min(p.sigmaEE, p.sigmaIE) > max(p.sigmaEI, p.sigmaII)
            end
            # no draw from a search can break it either
            for f in files_in(joinpath(project, "params")),
                section in ("sample", "sim_sample")

                endswith(f, ".toml") && !startswith(basename(f), "bank") || continue
                ranges = get(
                    get(Forca.TOML.parsefile(f), section, Dict()), "ranges", Dict()
                )
                haskey(ranges, "sigmaEE") && @test longer(ranges, first, last)
            end
        end
    end

    @testset "exact Jacobians" begin
        for name in ("nogap", "gap-ii", "gap-all", "gap-ii-conductance")
            m = model(name)
            p = model_params(m)
            u = 0.1 .+ rand(n_variables(m))
            J = jacobian(u, m, p)
            h = 1e-6
            Jfd = reduce(
                hcat,
                [
                    (
                        rhs(u .+ h .* (1:n_variables(m) .== j), m, p) .-
                        rhs(u .- h .* (1:n_variables(m) .== j), m, p)
                    ) ./ 2h for j in 1:n_variables(m)
                ],
            )
            @test maximum(abs, J .- Jfd) < 1e-6 * (1 + maximum(abs, J))
        end
    end

    @testset "steady states" begin
        m = load_model(tmp_model(FOLD_MODEL))
        @test sort(first.(find_steady_states(m, model_params(m; mu=1.0)))) ≈ [-1.0, 1.0]
        @test isempty(find_steady_states(m, model_params(m; mu=-1.0)))
        # the neural mass model: rates stay positive, residual vanishes
        m = model("gap-ii")
        p = model_params(m)
        states = find_steady_states(m, p)
        @test !isempty(states)
        for u in states
            @test u[1] > 0 && u[3] > 0
            @test maximum(abs, rhs(u, m, p)) < 1e-8
        end
    end

    @testset "general default parameter file" begin
        cfg = load_config(joinpath(ROOT, "params", "default.toml"))
        @test startswith(cfg["_model"].file, joinpath(ROOT, "examples"))
        @test only(find_steady_states(cfg["_model"], model_params(cfg))) ≈ [1.0, 1.5] atol =
            1e-8
        # every parameter it names belongs to its model
        names = String.(cfg["_model"].parameter_names)
        @test issubset(
            [
                cfg["continuation"]["param1"],
                cfg["continuation"]["param2"],
                cfg["sweep"]["param3"],
            ],
            names,
        )
        @test issubset(
            union(keys(cfg["sample"]["ranges"]), keys(cfg["sim_sample"]["ranges"])), names
        )
    end

    @testset "parameter file and overrides" begin
        cfg = load_config(GAP_II; results_root=mktempdir())
        p0 = model_params(cfg)
        @test cfg["_model"].name == "gap-ii"
        cfg2 = load_config(
            GAP_II;
            overrides=["kappavI=$(p0.kappavI + 0.25)", "continuation.range1=[-1.0,1.0]"],
        )
        @test model_params(cfg2).kappavI ≈ p0.kappavI + 0.25
        @test cfg2["continuation"]["range1"] == [-1.0, 1.0]
        @test_throws ErrorException load_config(GAP_II; overrides=["notaparameter=1"])
        # one of the sampling ranges, the others as in the file
        cfg4 = load_config(
            GAP_II; overrides=["sample.ranges.etaE=[2,4]", "sample.ranges.c=5,8"]
        )
        @test cfg4["sample"]["ranges"] ==
            merge(cfg["sample"]["ranges"], Dict("etaE" => [2, 4], "c" => [5, 8]))
        # model swap and kernel override from the command line
        cfg3 = load_config(
            GAP_II; overrides=["model=gap-all", "field.kernel=gaussian", "c=inf"]
        )
        @test cfg3["_model"].name == "gap-all"
        @test all(i -> i.kernel == :gaussian, cfg3["_model"].inputs)
        @test model_params(cfg3).weight_PsiEE == 1.0
        # gap-ii asks for non-negative kernels, so no wizard hat
        @test_throws ErrorException load_config(
            GAP_II; overrides=["field.kernel=wizard_hat"]
        )
        m2 = model("gap-ii")
        @test_throws ErrorException set_kernel!(m2, "wizard_hat"; input="PsiEE")
        @test m2.inputs[1].kernel == :exponential
        # any other model takes every kernel, however many sources its inputs have
        @test model("delayed-neural-field").inputs[1].kernel == :wizard_hat
        text = read(joinpath(NF, "models", "gap-ii.yaml"), String)
        free = load_model(tmp_model(replace(text, r"\n  nonnegative_kernels.*" => "")))
        @test m2.nonnegative_kernels && !free.nonnegative_kernels
        @test all(i -> i.kernel == :wizard_hat, set_kernel!(free, "wizard_hat").inputs)
        @test_throws ErrorException load_model(
            tmp_model(
                replace(text, "nonnegative_kernels: true" => "nonnegative_kernels: maybe")
            ),
        )
        # params_used.toml reproduces the run
        dir = results_dir(cfg2, "test")
        again = load_config(joinpath(dir, "params_used.toml"))
        @test model_params(again) == model_params(cfg2)
    end

    # Values below were computed independently (Python) for the original code.
    @testset "mass Hopf (neural-field.toml)" begin
        cfg = load_config(GAP_II)
        m, p = cfg["_model"], model_params(cfg)
        evs = locate_events(mass_level(m), p, "etaI", (-20.0, -10.0); n=60)
        h = filter(e -> e.type == :hopf, evs)
        @test length(h) == 1
        @test h[1].param ≈ -14.0206 atol = 1e-3
        @test h[1].ω ≈ 3.9914 atol = 1e-2
    end

    @testset "kernels against their integrals" begin
        # Ŵ(k, λ) = 2 ∫₀^∞ w(x) e^{-λx/c} cos(kx) dx, by Simpson's rule
        function integral(f, b; n=20000)
            h = b / n
            weight(i) =
                if i in (0, n)
                    1
                elseif isodd(i)
                    4
                else
                    2
                end
            return h / 3 * sum(weight(i) * f(i * h) for i in 0:n)
        end
        w(kind, x, σ) =
            if kind == :exponential
                exp(-x / σ) / 2σ
            else
                (x / σ - 1) * exp(-x / σ) / σ
            end
        for kind in (:exponential, :wizard_hat),
            (σ, c, k, λ) in ((1.3, 0.5, 0.9, 0.1 + 0.4im), (0.7, 2.0, 3.0, 0.2 - 1.0im))

            exact = 2integral(x -> w(kind, x, σ) * exp(-λ * x / c) * cos(k * x), 45σ)
            @test Forca.evaluate_transfer(kernel_transfer(kind, σ, c, k), λ) ≈ exact atol =
                1e-9
        end
    end

    @testset "kernels" begin
        for kind in (:exponential, :wizard_hat), k in (0.0, 0.7, 2.0)
            tf = kernel_transfer(kind, 1.3, 0.5, k)
            A, b, c = realize(tf...)
            for λ in (0.3 + 0.2im, -0.1 + 1.5im)
                @test dot(c, (λ * I - A) \ b) ≈ Forca.evaluate_transfer(tf, λ)
            end
            # no delays: the number equals the delayed transfer at λ = 0
            @test kernel_transfer(kind, 1.3, Inf, k) ≈ Forca.evaluate_transfer(tf, 0.0)
        end
        @test kernel_weight(:exponential) == 1.0 && kernel_weight(:wizard_hat) == 0.0
    end

    @testset "field spectrum" begin
        m = model("gap-ii")
        p = model_params(m; c=Inf)
        u = find_steady_states(m, p)[1]
        # k = 0 without delays: the point model's Jacobian
        @test field_matrix(u, m, p, 0.0) ≈ jacobian(u, m, p)
        # with delays, every eigenvalue solves the characteristic equation det(λ - J_loc - Σ
        # B Ŵ(λ) ∇s) = 0
        p = model_params(m; c=1.0)
        k = 0.8
        M = field_matrix(u, m, p, k)
        ψ = Forca.homogeneous_inputs(m, u, p)
        Jl, B, S = m.local_jac_oop(u, ψ, p),
        m.input_jac_oop(u, ψ, p),
        m.source_jac_oop(u, p)
        tfs = Forca.input_transfers(m, p, k)
        for λ in eigvals(M)[(end - 3):end]
            C =
                λ * I - Jl - sum(
                    B[:, j] * Forca.evaluate_transfer(tfs[j], λ) * S[j, :]' for
                    j in eachindex(tfs)
                )
            @test abs(det(C)) < 1e-6 * opnorm(C)^size(C, 1)
        end
    end

    @testset "Turing–Hopf (shunting.toml)" begin
        cfg = load_config(joinpath(NF, "params", "neural-field-shunting.toml"))
        m, p = cfg["_model"], model_params(cfg)
        evs = locate_events(
            field_level(m, field_settings(cfg)), p, "etaE", (0.0, 0.6); n=30
        )
        @test !isempty(evs)
        @test evs[1].type == :turing_hopf
        @test evs[1].param ≈ 0.3126 atol = 5e-3
        @test evs[1].k ≈ 1.5 atol = 0.2
        @test evs[1].ω ≈ 0.141 atol = 5e-3
    end

    @testset "exact onsets from a set" begin
        # Hopf normal form and fold: known answers, to 10 digits
        m = model("hopf")
        p = model_params(m; mu=-0.3)
        os = find_onsets(
            mass_level(m), p, "mu", zeros(n_variables(m)), (-1.0, 1.0); n_steps=20
        )
        @test length(os) == 1 &&
            os[1].type == :hopf &&
            os[1].unstable_above &&
            isempty(os[1].others)
        @test abs(os[1].param) < 1e-10

        m = load_model(tmp_model(FOLD_MODEL))
        p = model_params(m)
        os = find_onsets(mass_level(m), p, "mu", [1.0], (-1.0, 2.0); n_steps=20)
        @test length(os) == 1 && os[1].type == :fold && abs(os[1].param) < 1e-8

        # a Turing–Hopf onset: the solved point satisfies Re λ = 0 at a maximum over
        # continuous k
        cfg = load_config(
            joinpath(NF, "params", "neural-field-shunting.toml"); overrides=["etaE=0.4"]
        )
        m, p = cfg["_model"], model_params(cfg)
        L = field_level(m, field_settings(cfg))
        states = Forca.level_states(L, p)
        u = states[argmin([Forca.level_probe(L, u, p).growth for u in states])]
        o = first(
            filter(
                o -> o.type == :turing_hopf,
                find_onsets(L, p, "etaE", u, (0.2, 0.6); n_steps=20),
            ),
        )
        @test o.param ≈ 0.3126 atol = 5e-3
        pv = Forca.set_param(p, "etaE", o.param)
        growth(k) = real(dispersion(o.state, m, pv, FieldSettings([k]))[1])
        @test abs(growth(o.k)) < 1e-9
        @test growth(o.k) > growth(o.k - 1e-3) && growth(o.k) > growth(o.k + 1e-3)
        # the same onset on a k grid twice as fine
        L2 = field_level(m, field_settings(m, p; n_k=400))
        o2 = first(
            filter(
                o -> o.type == :turing_hopf,
                find_onsets(L2, p, "etaE", u, (0.2, 0.6); n_steps=20),
            ),
        )
        @test o2.param ≈ o.param atol = 1e-9
    end

    @testset "k-independent (local) modes" begin
        # gap-ii at the parameters of gap-ii.toml: a fast oscillation of the inhibitory
        # population that the slow synapses filter out, the same at every k
        cfg = load_config(GAP_II)
        m, p = cfg["_model"], set_param(model_params(cfg), "etaI", -13.5)
        fs = field_settings(cfg)
        u = find_steady_states(m, p)[1]
        λ = dispersion(u, m, p, fs)
        @test is_flat(λ) && field_probe(u, m, p, fs).type == :local
        @test [md.type for md in unstable_modes(fs.ks, λ)] == [:local]
        @test !is_flat(ComplexF64[-1, 0.2, -0.5])
        # peaks at k > 0 but nearly as unstable at the largest k: not wavelength-selected
        @test is_unselective(ComplexF64[-0.05, 0.039, 0.038, 0.0379]) &&
            unstable_modes(
            [0.0, 1.0, 2.0, 3.0], ComplexF64[-0.05, 0.039, 0.038, 0.0379]
        )[1].type == :local
        # an unstable bulk oscillation below a Turing peak is listed, unless the peak is
        # itself oscillatory
        types(λs) =
            [md.type for md in unstable_modes([0.0, 1.0, 2.0, 3.0], ComplexF64.(λs))]
        @test types([0.02 + 0.01im, 0.025, 0.03, -0.1]) == [:hopf, :turing]
        @test types([0.02 + 0.01im, 0.025 + 0.01im, 0.03 + 0.01im, -0.1]) == [:turing_hopf]
        @test types([-0.02 + 0.01im, 0.025, 0.03, -0.1]) == [:turing]
        @test !is_unselective(ComplexF64[-0.05, 0.039, 0.01, -0.2]) &&
            !is_unselective(ComplexF64[-0.05, 0.01, 0.02, 0.03])
    end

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
            @test maximum(abs, (dup .- du) ./ h .- target) <
                1e-4 * (1 + maximum(abs, target))
        end
    end

    @testset "regimes and sampling" begin
        m = model("gap-ii")
        p = model_params(m)
        r = regime(mass_level(m), p)
        @test r.n_states >= 1
        names, X, res = sample_regimes(mass_level(m), p, Dict("etaI" => (-20.0, 0.0)); n=8)
        @test names == ["etaI"] && size(X) == (8, 1) && length(res) == 8
        @test all(x -> -20 <= x <= 0, X)
        groups = group_by_regime(names, X, res)
        @test sum(length, values(groups)) == 8 &&
            all(d -> haskey(d, "etaI"), groups[res[1].label])
        kept = group_by_regime(names, X, res; keep=[res[1].label])
        @test collect(keys(kept)) == [res[1].label]
        path = save_regime_sets(joinpath(mktempdir(), "sets.toml"), groups)
        @test load_regime_sets(path) == groups
        # simulate_field.set: pick a set by label and number from the newest file
        root = mktempdir()
        cfgs = load_config(GAP_II; results_root=root)
        save_regime_sets(
            joinpath(root, "neural-field__sample.n=8", "sample", "sets_by_regime.toml"),
            groups,
        )
        lab = res[1].label
        vals, l, k, f = pick_regime_set(cfgs, "$lab:1")
        @test l == lab && k == 1 && vals == groups[lab][1] && isfile(f)
        @test_throws ErrorException pick_regime_set(cfgs, "nolabel:1")
        @test_throws ErrorException pick_regime_set(cfgs, "$lab:999")
    end

    @testset "the end of a run that starts large" begin
        # both the uniform state and stripes are stable here: a large start keeps the
        # stripes, a smaller one loses them
        cfg = load_config(
            joinpath(NF, "params", "neural-field-sweep.toml");
            overrides=["simulate_field.set=bank:hysteresis", "etaE=5.5"],
        )
        m, p, L, u = Forca.load_set(cfg, "simulate_field")
        ending(a) = Forca.classify_field_run(
            simulate_field(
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
        single(f) =
            Forca.classify_field_run(fake((x, t) -> f(x, t) * min(1, 1e-3 + t / 20)))[1]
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

    @testset "continuation" begin
        m = load_model(tmp_model(FOLD_MODEL))
        res = explore(
            m,
            model_params(m);
            param1="mu",
            range1=(-1.0, 1.0),
            settings=ContinuationSettings(n_seeds=3, periodic_orbits=false, max_steps=400),
        )
        # a fold is reported as a fold (LP), not as a branch point
        sps = [
            sp for br in res.equilibria for sp in br.specialpoint if sp.type in (:fold, :bp)
        ]
        @test !isempty(sps) && all(sp -> sp.type == :fold && abs(sp.param) < 1e-3, sps)
        # ... while a pitchfork stays a branch point
        m = load_model(joinpath(MODELS, "pitchfork.yaml"))
        res = explore(
            m,
            model_params(m);
            param1="mu",
            range1=(-1.0, 1.0),
            settings=ContinuationSettings(n_seeds=3, periodic_orbits=false, max_steps=400),
        )
        sps = [
            sp for br in res.equilibria for sp in br.specialpoint if sp.type in (:fold, :bp)
        ]
        @test !isempty(sps) && all(sp -> sp.type == :bp && abs(sp.param) < 1e-3, sps)
        # Hopf point of the neural mass model, found by BifurcationKit too
        cfg = load_config(GAP_II)
        m, p = cfg["_model"], model_params(cfg)
        res = explore(
            m,
            set_param(p, :etaI, -15.0);
            param1="etaI",
            range1=(-20.0, -10.0),
            settings=ContinuationSettings(n_seeds=1, periodic_orbits=false, max_steps=300),
        )
        hopfs = [
            sp.param for br in res.equilibria for sp in br.specialpoint if sp.type == :hopf
        ]
        @test any(h -> isapprox(h, -14.0206; atol=1e-3), hopfs)
    end

    @testset "example parameter files" begin
        for f in reduce(
            vcat,
            [
                files_in(joinpath(d, "params")) for d in (
                    joinpath(ROOT, "examples"),
                    readdir(joinpath(ROOT, "projects"); join=true)...,
                )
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
            joinpath(
                ROOT, "projects", "example-rabbits-foxes", "params", "rabbits-foxes.toml"
            ),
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
            joinpath(
                ROOT, "projects", "example-coat-patterns", "params", "coat-patterns.toml"
            ),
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

    @testset "parameter file in a folder with = in its name" begin
        file = joinpath(
            mkpath(joinpath(mktempdir(), "rabbits-foxes__m=1.2")), "params_used.toml"
        )
        cp(
            joinpath(
                ROOT, "projects", "example-rabbits-foxes", "params", "rabbits-foxes.toml"
            ),
            file,
        )
        cfg = redirect_stdout(
            () -> Forca.config_from_args([file, "model=rabbits-foxes", "m=0.3"]), devnull
        )
        @test cfg["_source"] == file && model_params(cfg).m == 0.3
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
            simulate(m, m.defaults, [0.5], (0.0, 5.0); progress) for
            progress in (false, true)
        ]
        @test runs[1].u == runs[2].u
    end

    @testset "how a time series ends" begin
        t = 0:0.1:100
        @test startswith(Forca.describe_end(t, fill(2.0, length(t)), :x), "Settled")
        @test Forca.describe_end(t, 0.5 .+ exp.(-t), :x) ==
            "Settled to a steady state: x = 0.5"
        @test occursin("period ≈ 6.28", Forca.describe_end(t, sin.(t), :x))
        @test startswith(Forca.describe_end(t, 0.01 .* t, :x), "Still changing")
        # swings that die away; and pulses with long quiet phases, which do not
        @test Forca.describe_end(t, 0.5 .+ exp.(-0.2t) .* sin.(t), :x) ==
            "Settled to a steady state: x = 0.5"
        @test startswith(
            Forca.describe_end(t, [exp(-10 * (mod(s, 30) - 5)^2) for s in t], :x),
            "Oscillating",
        )
    end

    @testset "XPP-style diagram data" begin
        m = load_model(joinpath(MODELS, "hopf.yaml"))
        res = explore(
            m,
            model_params(m);
            param1="mu",
            range1=(-1.0, 1.0),
            param2="l1",
            range2=(-1.0, 1.0),
            settings=ContinuationSettings(
                n_seeds=2, po_mesh=(20, 4), max_steps_po=60, max_steps_codim2=100
            ),
        )
        dir = mktempdir()
        save_continuation(res, dir)
        d = diagram_data(dir, DiagramSettings(y="x"))
        @test d.param1 == "mu" && d.param2 == "l1"
        # the focus is stable for mu < 0 and unstable for mu > 0
        @test any(sg -> sg.stable && all(<=(1e-6), sg.x), d.segments)
        @test any(sg -> !sg.stable && all(>=(-1e-6), sg.x), d.segments)
        @test any(q -> q.label == "HB" && abs(q.x) < 1e-4, d.points)
        # supercritical: stable cycles of amplitude √mu, drawn at max and min
        o = only(d.orbits)
        @test any(o.stable)
        @test maximum(o.y) ≈ 1.0 atol = 0.05
        @test minimum(o.y) ≈ -1.0 atol = 0.05
        amp = diagram_data(dir, DiagramSettings(y="x", orbits="amplitude"))
        @test all(>=(0), only(amp.orbits).y)
        @test any(q -> q.label == "GH", d.points2)
        @test_throws ErrorException diagram_data(dir, DiagramSettings(y="z"))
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
            cfg2 = Forca.config_from_args([
                GAP_II, "simulate_field.sets_file=some/sets.toml"
            ])
            @test cfg2["simulate_field"]["sets_file"] == "some/sets.toml"
            @test cfg2["_model"].name == cfg["_model"].name
            # unknown [simulate_field] settings are refused
            @test_throws ErrorException Forca.field_sim_settings(
                Forca.config_from_args([GAP_II, "simulate_field.n_points=64"])
            )
        end
    end

    @testset "rounded sampling and the set bank" begin
        names, X = draw_sets(Dict("a" => (0.02, 1.0), "b" => (-3.0, 5.0)); n=50, decimals=2)
        @test names == ["a", "b"]
        @test all(x -> round(x; digits=2) == x, X)
        @test all(0.02 .<= X[:, 1] .<= 1.0) && all(-3.0 .<= X[:, 2] .<= 5.0)
        _, Xr = draw_sets(Dict("a" => (0.0, 1.0)); n=20, decimals=-1)
        @test any(x -> round(x; digits=3) != x, Xr)

        dir = mktempdir()
        pf = joinpath(dir, "p.toml")
        cp(GAP_II, pf)
        cfg = load_config(pf; overrides=["etaE=2.5"], results_root=joinpath(dir, "results"))
        e = bank_add!(cfg; name="first", note="a note")
        @test bank_file(cfg) == joinpath(dir, "bank.local.toml") && isfile(bank_file(cfg))
        @test shared_bank_file(cfg) == joinpath(dir, "bank.toml") &&
            !isfile(shared_bank_file(cfg))
        @test e["parameters"]["etaE"] == 2.5 &&
            e["note"] == "a note" &&
            !isempty(e["label"])
        @test_throws ErrorException bank_add!(cfg; name="first")
        @test_throws ErrorException bank_add!(cfg; name="bad name")
        # same set, another name
        @test_throws ErrorException bank_add!(cfg; name="second")
        # only 0.0 and 0.01 possible
        _, Xd = draw_sets(Dict("a" => (0.0, 0.01)); n=30, decimals=2)
        @test size(Xd, 1) == 2
        @test keeps_label("hopf+turing", ["turing"]) &&
            keeps_label("short_wave+turing_hopf", ["turing", "turing_hopf"])
        @test !keeps_label("hopf+short_wave", ["turing", "turing_hopf"]) &&
            keeps_label("hopf", String[])
        # regroup an existing samples.csv with another keep
        sdir = joinpath(dir, "results", "p", "sample")
        mkpath(sdir)
        write(
            joinpath(sdir, "samples.csv"),
            "a,b,label,n_states,n_stable,growth,omega,k\n0.1,0.2,hopf+turing,1,0,0.1,0.2,1\n0.3,0.4,hopf,1,0,0.1,0.2,0\n0.5,0.6,turing,1,0,0.1,0,1\n",
        )
        gcfg = load_config(
            pf; overrides=["sample.keep=[turing]"], results_root=joinpath(dir, "results")
        )
        groups = run_regroup(gcfg)
        @test sort(collect(keys(groups))) == ["hopf+turing", "turing"] &&
            groups["turing"][1]["b"] == 0.6
        @test isfile(joinpath(sdir, "sets_by_regime.toml")) &&
            load_regime_sets(joinpath(sdir, "sets_by_regime.toml"))["hopf+turing"][1]["a"] ==
              0.1
        cfg2 = load_config(
            pf; overrides=["kappavI=0.3"], results_root=joinpath(dir, "results")
        )
        use_bank_entry!(cfg2, "first")
        # the override still applies
        @test model_params(cfg2).etaE == 2.5 && model_params(cfg2).kappavI == 0.3
        @test occursin("first", sprint(io -> list_bank(cfg2; io)))
        @test_throws ErrorException bank_entry(cfg2, "missing")
        # shared examples: read, never written; a run of one is recorded in your bank
        save_bank(
            joinpath(dir, "bank.toml"),
            Dict(
                "example" => Dict{String,Any}(
                    "model" => relpath(
                        joinpath(
                            ROOT,
                            "projects",
                            "example-neural-field",
                            "models",
                            "gap-ii.yaml",
                        ),
                        dir,
                    ),
                    "label" => "x",
                    "note" => "",
                    "parameters" => Dict("etaE" => 1.25),
                    "runs" => Any[],
                ),
            ),
        )
        shared_before = read(joinpath(dir, "bank.toml"), String)
        @test bank_entry(cfg2, "example")[2] == joinpath(dir, "bank.toml")
        @test_throws ErrorException bank_add!(cfg; name="example")
        Forca.bank_record_run!(
            cfg2,
            "example",
            Dict{String,Any}("end_state" => "steady", "n_x" => 64, "t_end" => 10.0),
        )
        @test read(joinpath(dir, "bank.toml"), String) == shared_before
        @test length(load_bank(bank_file(cfg2))["example"]["runs"]) == 1
        # your copy now shadows it
        @test !occursin("[example]", sprint(io -> list_bank(cfg2; io)))
        # a renamed shared set: the old name still works, and the runs recorded under it
        # move to the new one
        renamed = load_bank(joinpath(dir, "bank.toml"))
        renamed["example-new"] = merge(
            pop!(renamed, "example"), Dict("old_names" => ["example"])
        )
        save_bank(joinpath(dir, "bank.toml"), renamed)
        @test current_set_name(cfg2, "example") == "example-new" &&
            current_set_name(cfg2, "first") == "first"
        use_bank_entry!(cfg2, "example")
        @test model_params(cfg2).etaE == 1.25
        listed = sprint(io -> list_bank(cfg2; io))
        @test occursin("example-new", listed) && !occursin("example ", listed)
        Forca.bank_record_run!(
            cfg2,
            "example",
            Dict{String,Any}("end_state" => "steady", "n_x" => 128, "t_end" => 10.0),
        )
        mine = load_bank(bank_file(cfg2))
        @test !haskey(mine, "example") &&
            [r["n_x"] for r in mine["example-new"]["runs"]] == [64, 128]
        # your own set that has the old name but other values stays yours
        save_bank(
            bank_file(cfg2),
            merge(
                mine,
                Dict(
                    "example" => merge(
                        deepcopy(mine["example-new"]),
                        Dict("parameters" => Dict("etaE" => 7.0)),
                    ),
                ),
            ),
        )
        @test current_set_name(cfg2, "example") == "example" &&
            bank_entry(cfg2, "example")[1]["parameters"]["etaE"] == 7.0
        save_bank(bank_file(cfg2), mine)
        # import an old bank file (e.g. a bank.toml with your own sets) into your bank
        old = joinpath(mktempdir(), "old.toml")
        save_bank(
            old,
            Dict(
                "mine" => Dict{String,Any}(
                    "model" => "../models/gap-ii.yaml",
                    "label" => "y",
                    "note" => "n",
                    "parameters" => Dict("etaE" => 3.5),
                    "runs" => Any[],
                ),
            ),
        )
        @test bank_import!(cfg2, old) == ["mine"]
        use_bank_entry!(cfg2, "mine")
        @test model_params(cfg2).etaE == 3.5 && cfg2["_model"].name == "gap-ii"
        # the project's shared bank loads and its sets are usable
        nfcfg = load_config(joinpath(NF, "params", "neural-field-turing.toml"))
        for (name, entry) in load_bank(shared_bank_file(nfcfg))
            c = deepcopy(nfcfg)
            use_bank_entry!(c, name)
            # each set brings its own model
            @test c["_model"].name == first(splitext(basename(entry["model"])))
        end
    end

    @testset "static patterns: branch, folds, stability" begin
        # one population, u' = -u + w ⊗ f(u): weakly nonlinear theory says which way the
        # pattern branches off
        ring = load_model(tmp_model("""
        name: ring
        parameters:
          beta: 1.0
          h: 0.0
          A: -8.0   # Ŵ < 0 for this kernel, so A < 0 excites wavelengths near 2π sigma
          sigma: 1.0
        variables:
          u: [-3.0, 3.0]
        equations:
          u: -u + A*Psi
        field:
          inputs:
            Psi:
              source: 1/(1 + exp(-beta*(u - h)))
              kernel: wizard_hat
              scale: sigma
        record: [u]
        """))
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

    @testset "make onset from the bank" begin
        dir = mktempdir()
        pf = joinpath(dir, "shunting.toml")
        write_param_file(
            load_config(
                joinpath(NF, "params", "neural-field-shunting.toml"); overrides=["etaE=0.4"]
            ),
            pf,
        )
        cfg = load_config(pf; results_root=joinpath(dir, "results"))
        bank_add!(cfg; name="waves")
        cfg = load_config(
            pf;
            overrides=[
                "onset.set=bank:waves",
                "onset.vary=etaE",
                "onset.n_steps=20",
                "onset.range=[0.2,0.6]",
            ],
            results_root=joinpath(dir, "results"),
        )
        os = run_onset(cfg)
        @test any(o -> o.type == :turing_hopf && isapprox(o.param, 0.3126; atol=5e-3), os)
        out = joinpath(results_dir(cfg, "onset"))
        @test length(readlines(joinpath(out, "onsets.csv"))) == length(os) + 1
        @test model_params(load_config(joinpath(out, "onset_etaE.toml"))).etaE ==
            os[1].param
        @test_throws ErrorException Forca.onset_settings(
            load_config(pf; overrides=["onset.varry=etaE"])
        )
    end

    include("modes.jl")
    include("failures.jl")
    include("results.jl")
    include("two_par.jl")
    include("waves.jl")
    include("branches.jl")
    include("doubling.jl")
    include("delays_space.jl")
    include("outline.jl")
    include("sheet.jl")
    include("auto/run.jl")
    include("cli.jl")
    include("quality.jl")
end
