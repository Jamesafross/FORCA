# laplacian(u), dx(u) and dy(u) in the equations of a PDE model (src/pde/operators.jl), checked
# against exact answers

# a PDE with the given equations for u (and v)
function pde_model(u, v="-v"; boundary="periodic", dimensions=1, extra="")
    return load_model(
        tmp_model("""
        name: pde
        parameters: {D: 0.5, E: 2.0, c: 3.0, a: 1.0, b: 3.0, tau: 0.7, L: 10.0}
        variables:
          u: [-5.0, 5.0]
          v: [-5.0, 5.0]
        equations:
          u: $u
          v: $v
        space: {length: L, points: 40, boundary: $boundary, dimensions: $dimensions}
        $extra
        """)
    )
end
on_grid(m; kw...) = (p=model_params(m); (grid_model(m, space_grid(m, p; kw...)), p))

@testset "gradient and divergence make the Laplacian" begin
    # the usual three-point Laplacian, its walls, and the squares made of it
    n, h = 6, Dict(:periodic => 1 / 6, :neumann => 1 / 5, :dirichlet => 1 / 7)
    for boundary in (:periodic, :neumann, :dirichlet)
        T = Matrix(Tridiagonal(ones(n - 1), fill(-2.0, n), ones(n - 1)))
        boundary == :periodic && (T[1, n] = T[n, 1] = 1)
        boundary == :neumann && (T[1, 2] = T[n, n - 1] = 2)
        T ./= h[boundary]^2
        g = SpaceGrid(1.0, n; boundary)
        @test g.lap ≈ T && g.operators.div * g.operators.grad == g.lap
        @test g.lap_boundary ≈
            (boundary == :dirichlet) .* [1, 0, 0, 0, 0, 1] ./ h[boundary]^2
        Id = Matrix(1.0I, n, n)
        @test SpaceGrid(1.0, n; boundary, dims=2).lap ≈ kron(Id, T) + kron(T, Id)
    end
    # cells of a map: two islands, a wall half a cell away
    land = [1 1 0; 1 0 2; 1 2 2]
    g = SpaceGrid(land, 0.5; boundary=:dirichlet)
    # cells (1,1), (2,1), (3,1), (1,2), (3,2), (2,3), (3,3)
    @test Matrix(g.lap)[1, :] ≈ [-6, 1, 0, 1, 0, 0, 0] ./ 0.25
    @test Matrix(g.lap)[7, :] ≈ [0, 0, 0, 0, 1, 1, -6] ./ 0.25
    @test g.lap_boundary ≈ [4, 4, 6, 6, 6, 6, 4] ./ 0.25
end

@testset "laplacian(u) is the same as diffusion" begin
    section = "diffusion: {u: D/2, v: E}"
    a = pde_model("1 - u + u^2*v", "b - u^2*v"; extra=section)
    b = pde_model("1 - u + u^2*v + laplacian(u)*D/2", "E*laplacian(v) + b - u^2*v")
    (A, p), (B, _) = on_grid(a), on_grid(b)
    U = 1 .+ 0.3 .* sin.(1:80)
    @test grid_rhs(U, A, p) ≈ grid_rhs(U, B, p) rtol = 1e-13
    @test grid_jacobian(U, A, p) ≈ grid_jacobian(U, B, p)
    @test rhs([1.0, 2.0], b, p) == rhs([1.0, 2.0], a, p)     # the reactions alone
    @test field_matrix([1.0, 2.0], a, p, 0.7) ≈ field_matrix([1.0, 2.0], b, p, 0.7)
    @test Forca.diffusion_coefficients(b, p) == [0.25, 2.0]
    @test Set(keys(b.diffusion)) == Set([:u, :v]) && !Forca.has_advection(b)
    # also through a helper expression
    c = pde_model("spread - u"; extra="expressions: {spread: D*laplacian(u)}")
    @test Forca.diffusion_coefficients(c, p) == [0.5, 0.0]
end

@testset "what model files can't say" begin
    refused(text, args...; kw...) = @test_throws text pde_model(args...; kw...)
    refused("multiplied by parameters", "u*dx(u)")                     # u ∂u/∂x
    refused("multiplied by parameters", "dx(u)^2")
    refused("multiplied by parameters", "laplacian(u)*v")
    refused("name of one variable", "laplacian(u^2)")
    refused("name of one variable", "dx(dx(u))")
    refused("name of one variable", "dx(u, v)")
    refused("leave one of them out", "laplacian(u)"; extra="diffusion: {u: D}")
    refused("only be used in the equations", "-u"; extra="quantities: {slope: dx(u)}")
    refused(
        "which only equations can have",
        "slope - u";
        extra="expressions: {slope: dx(u)}\nquantities: {twice: 2*slope}",
    )
    refused("another name", "dx - u"; extra="expressions: {dx: 2*a}")
    @test_throws "needs 2D" on_grid(pde_model("dy(u)"))
    # an ordinary model may use the names
    ode = tmp_model(replace(FOLD_MODEL, "mu" => "dx"))
    @test load_model(ode).parameter_names == [:dx]
    field = replace(read(RING_MODEL, String), "A*Psi" => "A*Psi + dx(u)")
    @test_throws "nonlocal field inputs" load_model(tmp_model(field))
end

@testset "the slope on a grid" begin
    m = pde_model("-c*dx(u)", "a*dx(v) + E*dx(u)")
    p = model_params(m)
    function error_of(points)
        G = grid_model(m, space_grid(m, p; points))
        x, q = grid_coordinates(G, p), 2π / p.L
        U = [sin.(q .* x); cos.(2q .* x)]
        exact = [
            -p.c * q .* cos.(q .* x)
            -2p.a * q .* sin.(2q .* x) .+ p.E * q .* cos.(q .* x)
        ]
        return maximum(abs, grid_rhs(U, G, p) .- exact)
    end
    @test error_of(40) / error_of(80) > 7          # third order
    @test error_of(80) < 1e-3
    # along y, and both walls
    G, p = on_grid(pde_model("dx(u) - 2*dy(u)"; boundary="neumann", dimensions=2); points=5)
    x, y = grid_coordinates(G, p)
    F = reshape(grid_rhs([3 .* x .+ y; zero(x)], G, p)[1:25], 5, 5)
    @test F[2:4, 2:4] ≈ fill(1.0, 3, 3)
    # exact sparse Jacobian
    for boundary in ("periodic", "neumann", "dirichlet")
        d2 = pde_model(
            "u^2 - c*dx(u) + a*dy(v) + D*laplacian(u)",
            "u - dx(v) + E*laplacian(v) + D*laplacian(u)";
            boundary,
            dimensions=2,
        )
        G, p = on_grid(d2; points=5)
        U = cos.(1:50)
        J = grid_jacobian(U, G, p)
        V = sin.(1:50)
        Δ = (grid_rhs(U .+ 1e-6 .* V, G, p) .- grid_rhs(U .- 1e-6 .* V, G, p)) ./ 2e-6
        @test J * V ≈ Δ rtol = 1e-7
    end
end

@testset "nothing crosses a no-flux wall" begin
    # what flows against a wall piles up as e^{cx/D}, and the total stays
    m = pde_model("-c*dx(u) + D*laplacian(u)"; boundary="neumann")
    p = model_params(m; c=1.0)
    function pile(points)
        G = grid_model(m, space_grid(m, p; points))
        x, h = grid_coordinates(G, p), p.L / (points - 1)
        u = exp.(p.c .* (x .- p.L) ./ p.D)
        weights = [h / 2; fill(h, points - 2); h / 2]
        M = Matrix(grid_jacobian(zeros(2points), G, p))[1:points, 1:points]
        @test maximum(abs, weights' * M) < 1e-10 * maximum(abs, M)
        still = nullspace(M; rtol=1e-9)
        @test size(still, 2) == 1
        s = still[:, 1] .* (weights' * u) / (weights' * still[:, 1])
        return maximum(abs, s .- u)
    end
    # second order, as the Laplacian
    @test pile(161) / pile(321) > 3.5 && pile(161) < 0.002
    # the same in 2D and on the cells of a map
    both = pde_model("c*dx(u) - a*dy(u) + D*laplacian(u)"; boundary="neumann", dimensions=2)
    G, p = on_grid(both; points=6)
    w = [1 / 2; ones(4); 1 / 2]
    U = [cos.(1:36); zeros(36)]
    @test abs(vec(w * w')' * grid_rhs(U, G, p)[1:36]) < 1e-11
    island = Forca.SpaceGrid([1 1 0; 1 1 2; 1 2 2], 0.25)
    G = grid_model(both, island)
    F = grid_rhs([cos.(1:8); zeros(8)], G, p)
    first_island = [1, 2, 3, 4, 5]
    @test abs(sum(F[first_island])) < 1e-11 && abs(sum(F[6:8])) < 1e-11
    @test maximum(abs, F[1:8]) > 0.5
    # fixed values: u = (e^{cx/D} - 1)/(e^{cL/D} - 1) between 0 and 1; without diffusion
    # only the value where the flow comes in counts
    m = pde_model("-c*dx(u) + D*laplacian(u)", "c*dx(v) - v"; boundary="dirichlet")
    G = Forca.GridModel(m, space_grid(m, p; points=160), 2, [2.0, 1.0])
    U, ok = grid_newton(G, model_params(m; c=1.0), ones(320))
    @test ok && grid_values(G, U, :u) ≈ fill(2.0, 160)
    @test grid_values(G, U, :v) ≈ exp.(grid_coordinates(G, p) .- p.L) atol = 1e-3 norm =
        x -> maximum(abs, x)
end

@testset "a steep front without wiggles" begin
    # a step carried once round the ring, without diffusion
    m = pde_model("-c*dx(u)", "0*v")
    p = model_params(m; c=1.0)
    G = grid_model(m, space_grid(m, p; points=100))
    x = grid_coordinates(G, p)
    U0 = [Float64.(2 .< x .< 5); zero(x)]
    sol = Forca._integrate_grid(G, p, U0, U0, (0.0, 10.0); abstol=1e-8, reltol=1e-6)
    u = grid_values(G, sol.u[end], :u)
    @test sum(u) ≈ sum(U0) rtol = 1e-6
    @test -0.1 < minimum(u) && maximum(u) < 1.1
    # away from the two edges it is flat
    @test maximum(abs, u[5 .> x .> 7]) < 0.01 && maximum(abs, u[x .> 8]) < 0.01
    @test sum(abs, u .- U0[1:100]) * 0.1 < 0.6
    # the grid is said to be too coarse when it is
    fine = pde_model("-c*dx(u) + D*laplacian(u)")
    Gf, pf = on_grid(fine)
    @test isempty(Forca.coarse_advection(Gf, pf)) == (pf.c * 0.25 <= 2pf.D)
    (name, h, enough) = only(Forca.coarse_advection(Gf, model_params(fine; D=0.1)))
    @test name == :u && h ≈ 0.25 && enough ≈ 2 * 0.1 / 3
end

@testset "growth rates with advection" begin
    # u = (1, 1) of an activator u and an inhibitor v that is carried along
    m = pde_model(
        "a - u + u^2*v - a + D*laplacian(u)",
        "1 - u^2*v - c*dx(v) + E*laplacian(v) + a*laplacian(u)",
    )
    p, u = model_params(m), [1.0, 1.0]
    J = jacobian(u, m, p)
    for k in (0.0, 0.3, 1.1)
        exact = J .- k^2 .* [p.D 0; p.a p.E] .- im * k .* [0 0; 0 p.c]
        @test field_matrix(u, m, p, k) ≈ exact
    end
    @test_throws "cross-diffusion" Forca.diffusion_coefficients(m, p)
    # the ring simulation has the same growth rates, and so has a fine grid
    g = Forca.RingGrid(p.L, 32)
    F, k = Forca.field_rhs(m, p, g), 2π * 2 / p.L
    λ, v = Forca.field_mode(u, m, p, k)
    y = Forca.homogeneous_field_state(F, u)
    bump = Forca.add_field_mode!(zero(y), F, v, 2, 1.0)
    d1, d2 = similar(y), similar(y)
    F(d1, y .+ 1e-6 .* bump, nothing, 0.0)
    F(d2, y .- 1e-6 .* bump, nothing, 0.0)
    target = Forca.add_field_mode!(zero(y), F, λ .* v, 2, 1.0)
    @test (d1 .- d2) ./ 2e-6 ≈ target rtol = 1e-7
    G = grid_model(m, space_grid(m, p; points=160))
    rates = eigvals(Matrix(grid_jacobian(homogeneous_grid_state(G, u), G, p)))
    for j in 0:3, λ in eigvals(field_matrix(u, m, p, 2π * j / p.L))
        @test minimum(abs.(rates .- λ)) < 0.01
    end

    # one speed for everything changes no growth rate, only Im λ
    still = pde_model("1 - u + u^2*v + D*laplacian(u)", "b - u^2*v + E*laplacian(v)")
    drift = pde_model(
        "1 - u + u^2*v + D*laplacian(u) - c*dx(u)", "b - u^2*v + E*laplacian(v) - c*dx(v)"
    )
    u = only(find_steady_states(still, p))
    λ1, λ2 = eigvals(field_matrix(u, still, p, 0.9)),
    eigvals(field_matrix(u, drift, p, 0.9))
    for λ in λ1
        @test minimum(abs.(λ2 .- (λ - 0.9im * p.c))) < 1e-10
    end
    fs = FieldSettings(collect(range(0, 8; length=81)))
    sharp = merge(p, (; D=0.02, E=20.0))
    u = only(find_steady_states(still, sharp))
    A, B = (ranked_peaks(field_level(q, fs), u, sharp) for q in (still, drift))
    @test only(A[:turing]).growth > 0
    @test B[:turing_hopf][1].growth ≈ only(A[:turing]).growth rtol = 1e-8
    @test B[:turing_hopf][1].k ≈ only(A[:turing]).k rtol = 1e-4
    @test B[:turing_hopf][1].ω ≈ p.c * only(A[:turing]).k rtol = 1e-4
    @test !haskey(B, :turing)

    # with a delay: λ = -ikc - Dk² - b e^{-λτ}
    late = pde_model("-b*u(t - tau) - c*dx(u) + D*laplacian(u)")
    k = 0.8
    λs = Forca.field_eigen([0.0, 0.0], late, p, k)[1]
    lags = filter(λ -> abs(λ + 1) > 1e-6, λs)
    @test length(lags) >= 3
    @test all(
        λ -> abs(λ + im * k * p.c + p.D * k^2 + p.b * exp(-λ * p.tau)) < 1e-8, lags[1:3]
    )

    # where it can't be done
    walls = pde_model("-u - dx(u)"; boundary="neumann")
    @test occursin("periodic", Forca.no_wavenumbers(walls, on_grid(walls)[1].grid))
    flat = pde_model("-u - dy(u)"; dimensions=2)
    @test occursin("2D", Forca.no_wavenumbers(flat, on_grid(flat)[1].grid))
    @test_throws "1D only" field_matrix([0.0, 0.0], flat, p, 1.0)
end

@testset "waves carried along" begin
    # the waves of DIFFUSIVE_WAVES with everything carried at one speed: the same waves, that
    # much faster
    text = replace(
        DIFFUSIVE_WAVES,
        "parameters: {" => "parameters: {c: 0.0, ",
        "(u - b*v)" => "(u - b*v) - c*dx(u)",
        "(v + b*u)" => "(v + b*u) - c*dx(v)",
    )
    m = load_model(tmp_model(text))
    k = 2π / 25
    level = field_level(m, FieldSettings([k]))
    speeds = map((0.0, 2.0, -30.0)) do c
        p = model_params(m; c)
        # a wave each way; the first one found
        o = first(find_onsets(level, p, "D", [0.0, 0.0], (0.5, 20.0); continuous_k=false))
        @test o.type == :turing_hopf && o.param ≈ 1 / k^2
        w = follow_wave(
            m, p, "D", o.param, k, o.ω, o.state, (5.0, 20.0); o.unstable_above, scale=3.0
        )
        q = w.points[argmin([abs(q.param - 10.0) for q in w.points])]
        r2 = 1 - q.param * k^2
        # both ways round the ring when nothing is carried; the mode e^{ikx} turns one way
        @test minimum(abs, abs(q.speed - c) .- (3r2 + 1) / k) < 1e-5
        @test sum(abs2, q.U) / size(q.U, 1) ≈ r2 rtol = 1e-6
        wave_stability!(w, m, p; n_points=4)
        known = [x.growth for x in w.points if !isnan(x.growth)]
        @test !isempty(known)
        return q.speed
    end
    @test speeds[1] > 0 && speeds[3] < 0

    # stripes of plants climb the hill, against the water
    m = model("vegetation-stripes")
    p = model_params(m)
    # bare ground, and n = (a ± √(a² - 4m²))/2m with w = m/n
    plants = (p.a + sqrt(p.a^2 - 4p.m^2)) / 2p.m
    u = [p.m / plants, plants]
    @test maximum(abs, rhs(u, m, p)) < 1e-12
    k = 6 * 2π / p.L
    U, speed = simulated_wave(m, p, u, k; t_end=150.0, n_x=64)
    w = follow_wave(m, p, "a", k, U, speed, (1.9, 2.1); scale=0.1)
    q = w.points[argmin([abs(q.param - p.a) for q in w.points])]
    @test 0.1 < q.speed < 5
    # the grid simulation moves at that speed too
    res = simulate_space(
        m,
        p,
        Dict("t_end" => 100.0, "save_every" => 1.0, "perturb" => "cos", "mode" => 6);
        space=SpaceSettings(points=200),
    )
    phase(U) = angle(sum(grid_values(res.G, U, :n) .* cis.(-k .* res.coords)))
    turned = rem2pi(phase(res.sol.u[end]) - phase(res.sol.u[end - 1]), RoundNearest)
    @test -turned / k ≈ q.speed rtol = 0.05
end
