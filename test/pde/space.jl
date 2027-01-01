# Reaction–diffusion models on a grid (src/pde)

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

@testset "a PDE's parameter outside the range of its continuation" begin
    m = model("brusselator-turing")
    settings = ContinuationSettings(; ds=0.002, dsmax=0.02, max_steps=60)
    space = SpaceSettings(; points=12, max_patterns=0)
    run(b) =
        explore_space(m, model_params(m; b); param1=:b, range1=(2.8, 3.4), settings, space)
    found = @test_logs (:info, r"b = 2.5 is outside its range") match_mode = :any run(2.5)
    @test length(found.homogeneous) == 1
    @test extrema(found.homogeneous[1].param) == (2.8, 3.4)
end
