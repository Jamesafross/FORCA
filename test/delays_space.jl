# Tests of delays (DDEs), reaction–diffusion PDEs and spatial DDEs.
# Included from runtests.jl (uses its helpers `model` and `tmp_model`).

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

@testset "reaction–diffusion on a grid" begin
    m = model("brusselator-turing")
    @test !isnothing(m.space) && m.space.boundary == :neumann
    p = model_params(m; b=2.5)
    G = grid_model(m, space_grid(m, p; points=40))
    U = homogeneous_grid_state(G, [p.a, p.b / p.a])
    @test norm(grid_rhs(U, G, p), Inf) < 1e-12
    # exact sparse Jacobian vs finite differences
    U1 = U .+ 0.1 .* sin.(1:length(U))
    J = grid_jacobian(U1, G, p)
    h = 1e-6
    Jfd = reduce(
        hcat,
        [
            (
                grid_rhs(U1 .+ h .* (1:length(U) .== j), G, p) .-
                grid_rhs(U1 .- h .* (1:length(U) .== j), G, p)
            ) ./ 2h for j in 1:length(U)
        ],
    )
    @test maximum(abs, Matrix(J) .- Jfd) < 1e-5
    # 2D and the other boundary conditions build and agree with finite differences
    for (bc, dims) in ((:periodic, 1), (:dirichlet, 1), (:neumann, 2))
        g = SpaceGrid(1.0, 6; boundary=bc, dims)
        @test size(g.lap, 1) == g.n_points
        G2 = Forca.GridModel(m, g, 2, [0.0, 0.0])
        V = 1 .+ 0.1 .* cos.(1:2g.n_points)
        J2 = grid_jacobian(V, G2, p)
        J2fd = reduce(
            hcat,
            [
                (
                    grid_rhs(V .+ h .* (1:2g.n_points .== j), G2, p) .-
                    grid_rhs(V .- h .* (1:2g.n_points .== j), G2, p)
                ) ./ 2h for j in 1:2g.n_points
            ],
        )
        @test maximum(abs, Matrix(J2) .- J2fd) < 1e-4
    end
    # Turing point on the grid = the smallest b(k) over the grid's Neumann modes
    #   b(k) = (1 + Du q)(a² + Dv q)/(Dv q), q = discrete eigenvalue of -∇²
    res = explore_space(
        m,
        p;
        param1=:b,
        range1=(2.5, 3.4),
        settings=ContinuationSettings(ds=0.002, dsmax=0.005, max_steps=600),
        space=SpaceSettings(points=40, max_patterns=1, max_steps_pattern=40),
    )
    d = check_results(res)
    @test d["kind"] == "space" && haskey(d["points"], d["branches"]["pattern_1"]["from"])
    bps = [sp.param for br in res.homogeneous for sp in br.specialpoint if sp.type == :bp]
    @test !isempty(bps)
    lapev = sort(-eigvals(Matrix(G.grid.lap))) ./ p.L^2
    bk(q) = (1 + p.Du * q) * (p.a^2 + p.Dv * q) / (p.Dv * q)
    bT = minimum(bk(q) for q in lapev if q > 1e-9)
    @test abs(minimum(bps) - bT) < 1e-4
    # a pattern branch starts there and carries a non-homogeneous state
    @test length(res.patterns) == 1
    sol = res.patterns[1].branch.sol[end]
    v = grid_values(res.G, sol.x, :u)
    @test maximum(v) - minimum(v) > 1e-3
end

@testset "PDE simulation forms a Turing pattern" begin
    m = model("brusselator-turing")
    p = model_params(m; b=3.3)
    res = simulate_space(
        m,
        p,
        Dict("t_end" => 150.0, "save_every" => 5.0, "amplitude" => 0.01);
        space=SpaceSettings(points=40),
    )
    v = grid_values(res.G, res.sol.u[end], :u)
    @test maximum(v) - minimum(v) > 0.1
end

@testset "spatial DDE on a grid" begin
    m = model("diffusive-logistic-delay")
    @test has_delays(m) && m.space.boundary == :dirichlet
    p = model_params(m; tau=0.5)
    G = grid_model(m, space_grid(m, p; points=20))
    Us = grid_steady_states(G, p)
    @test length(Us) == 1
    U = Us[1]
    @test maximum(U) < 1 && minimum(U) > 0          # positive profile, zero on the boundary
    λ = grid_spectrum(U, G, p; nev=4)
    @test real(λ[1]) < 0                          # stable for a short delay
    λl = grid_spectrum(U, G, model_params(m; tau=3.0); nev=4)
    # oscillatory instability for a long delay
    @test real(λl[1]) > 0 && abs(imag(λl[1])) > 0
end

@testset "delayed field simulation matches the delay dispersion relation" begin
    m = model("delayed-neural-field")
    p = model_params(m; kappa=3.2)
    fs = Forca.FieldSettings(collect(range(0, 6, length=60)))
    res = simulate_field(
        m, p, fs, Dict("t_end" => 40.0, "save_every" => 0.25, "n_wavelengths" => 3)
    )
    @test res.kind == "eigenvector"
    @test abs(measured_growth(res) - real(res.λ)) < 0.03 * abs(real(res.λ))
end
