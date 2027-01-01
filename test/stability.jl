# Steady states and the growth rates of a field (src/stability)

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
    Jl, B, S = m.local_jac_oop(u, ψ, p), m.input_jac_oop(u, ψ, p), m.source_jac_oop(u, p)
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
    evs = locate_events(field_level(m, field_settings(cfg)), p, "etaE", (0.0, 0.6); n=30)
    @test !isempty(evs)
    @test evs[1].type == :turing_hopf
    @test evs[1].param ≈ 0.3126 atol = 5e-3
    @test evs[1].k ≈ 1.5 atol = 0.2
    @test evs[1].ω ≈ 0.141 atol = 5e-3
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
        unstable_modes([0.0, 1.0, 2.0, 3.0], ComplexF64[-0.05, 0.039, 0.038, 0.0379])[1].type ==
          :local
    # an unstable bulk oscillation below a Turing peak is listed, unless the peak is
    # itself oscillatory
    types(λs) = [md.type for md in unstable_modes([0.0, 1.0, 2.0, 3.0], ComplexF64.(λs))]
    @test types([0.02 + 0.01im, 0.025, 0.03, -0.1]) == [:hopf, :turing]
    @test types([0.02 + 0.01im, 0.025 + 0.01im, 0.03 + 0.01im, -0.1]) == [:turing_hopf]
    @test types([-0.02 + 0.01im, 0.025, 0.03, -0.1]) == [:turing]
    @test !is_unselective(ComplexF64[-0.05, 0.039, 0.01, -0.2]) &&
        !is_unselective(ComplexF64[-0.05, 0.01, 0.02, 0.03])
end
