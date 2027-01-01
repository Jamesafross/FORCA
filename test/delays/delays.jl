# Models with delays x(t - tau), at a point and in a field (src/delays)

@testset "delay spectrum" begin
    # x' = -a x(t - τ): roots of λ + a e^{-λτ} = 0; Hopf at aτ = π/2 with ω = π/(2τ)
    λ, V = delay_eigen(zeros(1, 1), [fill(-π / 2, 1, 1)], [1.0])
    @test abs(real(λ[1])) < 1e-10
    @test abs(abs(imag(λ[1])) - π / 2) < 1e-10
    # every returned root solves the characteristic equation
    A0 = [-1.0 0.5; 0.2 -2.0]
    As = [[0.3 -1.0; 0.0 0.4], [-0.8 0.0; 0.5 0.1]]
    τs = [0.7, 1.9]
    λ, V = delay_eigen(A0, As, τs)
    for j in 1:4
        @test norm(characteristic_matrix(A0, As, τs, λ[j]) * V[:, j]) < 1e-8 * norm(V[:, j])
    end
    @test issorted(real.(λ), rev=true)
    # more collocation nodes do not move the rightmost roots
    λ2, _ = delay_eigen(A0, As, τs; settings=DelaySpectrumSettings(n_nodes=48))
    @test maximum(abs.(λ[1:4] .- λ2[1:4])) < 1e-8
    # zero delays reduce to the eigenvalues of the summed matrix
    λ0, _ = delay_eigen(A0, As, [0.0, 0.0])
    @test sort(real.(λ0)) ≈ sort(real.(eigvals(A0 + sum(As))))
end

@testset "DDE model files" begin
    m = model("hutchinson")
    @test has_delays(m)
    @test m.delays.exprs == ["tau"]
    p = model_params(m; tau=1.3)
    @test delay_values(m, p) == [1.3]
    # steady states see a constant history
    @test rhs([1.0], m, p) ≈ [0.0] atol = 1e-14
    states = find_steady_states(m, p)
    @test length(states) == 1 && states[1] ≈ [1.0]
    # stable for r·τ < π/2, unstable above, Hopf frequency π/(2τ)
    @test real(leading_eigenvalue([1.0], m, model_params(m; tau=1.5))) < 0
    @test real(leading_eigenvalue([1.0], m, model_params(m; tau=1.65))) > 0
    λ = leading_eigenvalue([1.0], m, model_params(m; tau=π / 2))
    @test abs(real(λ)) < 1e-9 && abs(abs(imag(λ)) - 1.0) < 1e-9
    # several delays, delay(x, tau) syntax, expressions with delays
    txt = """
    name: d3
    parameters:
      a: 1.0
      tau: 0.5
    variables:
      x:
        range: [-1.0, 1.0]
      y:
        range: [-1.0, 1.0]
    expressions:
      xp: x(t - tau)
    equations:
      x: -x + a*tanh(y(t - 2*tau))
      y: -y + delay(x, tau) - 0.1*xp + x(t)
    """
    m3 = load_model(tmp_model(txt))
    @test length(m3.delays.exprs) == 2
    @test delay_values(m3, model_params(m3)) == [0.5, 1.0]
    J0, Js, τs = delay_system([0.0, 0.0], m3, model_params(m3))
    @test J0 ≈ [-1.0 0.0; 1.0 -1.0]
    @test sum(Js) ≈ [0.0 1.0; 0.9 0.0]
    # the delay must be built from parameters only
    @test_throws ErrorException load_model(
        tmp_model(replace(txt, "x(t - tau)" => "x(t - y)"))
    )
    @test_throws ErrorException load_model(
        tmp_model(replace(txt, "x(t - tau)" => "x(2*t)"))
    )
end

@testset "DDE simulation" begin
    m = model("hutchinson")
    # below the Hopf point the population settles at K
    sol = simulate(m, model_params(m; tau=1.0), [0.5], (0.0, 80.0))
    @test abs(sol[1, end] - 1.0) < 1e-3
    # above it, it oscillates with growing then saturating amplitude
    sol = simulate(m, model_params(m; tau=2.0), [0.5], (0.0, 200.0))
    w = findall(>=(150.0), sol.t)
    @test maximum(sol[1, w]) - minimum(sol[1, w]) > 0.5
end

@testset "DDE continuation" begin
    m = model("hutchinson")
    p = model_params(m)
    res = explore(
        m,
        p;
        param1=:tau,
        range1=(0.5, 3.0),
        param2=:r,
        range2=(0.4, 2.5),
        settings=ContinuationSettings(
            n_seeds=1, periodic_orbits=false, max_steps_codim2=200, dsmax=0.05
        ),
    )
    @test [k => c["type"] for (k, c) in check_results(res)["curves"]] == ["H1" => "hopf"]
    hopfs = [sp for br in res.equilibria for sp in br.specialpoint if sp.type == :hopf]
    @test length(hopfs) == 1
    @test abs(hopfs[1].param - π / 2) < 1e-3
    # Hopf curve: r·τ = π/2
    @test length(res.hopfs) == 1
    c = res.hopfs[1]
    @test maximum(abs.(c.param .* c.tau .- π / 2)) < 1e-6
    @test maximum(abs.(c.ω .- π ./ (2 .* c.tau))) < 1e-6
end

@testset "cycles and codimension-two points of a delay equation" begin
    # y has the Hopf curve aτ = π/2, and the growth rate a - 1.37 of x crosses zero on it
    m = load_model(tmp_model("""
           name: zero-hopf
           parameters: {tau: 1.0, a: 1.0, s: 0.37}
           variables:
             x: [-0.5, 0.5]
             y: [-0.5, 0.5]
           equations:
             x: (a - 1 - s)*x
             y: -a*y(t - tau) - y^3
           """))
    p = model_params(m)
    res = explore(
        m,
        p;
        param1=:tau,
        range1=(0.3, 3.0),
        param2=:a,
        range2=(0.6, 2.4),
        settings=ContinuationSettings(;
            n_seeds=1, periodic_orbits=false, max_steps_codim2=200, dsmax=0.1
        ),
    )
    z = only(filter(q -> q.type == :zh, res.codim2_points))
    @test z.p2 ≈ 1.37 atol = 1e-3
    @test z.p1 ≈ π / 2 / 1.37 atol = 5e-3

    # Hutchinson's equation: the cycles grow like the square root of the distance to the Hopf
    # point, also next to it, where a run takes long to settle
    m = model("hutchinson")
    p = model_params(m)
    res = explore(
        m,
        p;
        param1=:tau,
        range1=(1.0, 1.7),
        settings=ContinuationSettings(; n_seeds=1, periodic_orbits=false, dsmax=0.05),
    )
    br = only(res.equilibria)
    sp = only(filter(q -> q.type == :hopf, br.specialpoint))
    c = Forca.dde_orbit_sweep(m, p, br, sp, :tau, (1.0, 1.7); n=6)
    @test minimum(c.values) > π / 2
    swing = (c.high .- c.low)[:, 1] ./ sqrt.(c.values .- π / 2)
    @test length(c.values) >= 5
    @test maximum(swing) < 1.5minimum(swing)
end

@testset "spatial DDE: field with delays" begin
    m = model("delayed-neural-field")
    @test has_delays(m) && length(m.inputs) == 1
    p = model_params(m)
    u = find_steady_states(m, p)[1]
    @test u ≈ [0.0] atol = 1e-10
    # field_system with τ = 0 agrees with the instantaneous field matrix
    p0 = model_params(m; tau=0.0)
    for k in (0.0, 0.7, 2.0)
        λ0 = field_eigen(u, m, p0, k)[1]
        λm = eigvals(field_matrix(u, m, p0, k))
        @test maximum(real, λ0) ≈ maximum(real, λm) atol = 1e-8
    end
    # every reported root solves the characteristic equation of the field
    M, Ms, τs = field_system(u, m, p, 1.0)
    λ, V = field_eigen(u, m, p, 1.0)
    @test norm(characteristic_matrix(M, Ms, τs, λ[1]) * V[:, 1]) < 1e-8
    fs = Forca.FieldSettings(collect(range(0, 6, length=40)))
    @test length(dispersion(u, m, p, fs)) == 40
end

@testset "delayed field simulation matches the delay dispersion relation" begin
    m = model("delayed-neural-field")
    p = model_params(m; kappa=3.2)
    fs = Forca.FieldSettings(collect(range(0, 6, length=60)))
    res = simulate_space(
        m, p, fs, Dict("t_end" => 40.0, "save_every" => 0.25, "n_wavelengths" => 3)
    )
    @test res.kind == "eigenvector"
    @test abs(measured_growth(res) - real(res.λ)) < 0.03 * abs(real(res.λ))
end
