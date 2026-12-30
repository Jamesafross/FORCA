# Map-shaped domains, releases during a PDE run, and the squirrel example built on them
using SparseArrays: nnz

@testset "region: outline to grid cells" begin
    box(x0, x1, y0, y1) = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    # an island with a lake that has an island in it, and a second island across a strait of 0.4
    r = Region([box(0, 20, 0, 10), box(4, 14, 2, 8), box(8, 10, 4, 6), box(20.4, 30, 0, 10)])
    @test (r.width, r.height) == (30.0, 10.0)
    h, land = Forca.region_cells(r, 30)
    @test h == 1.0 && size(land) == (30, 10)
    @test count(!iszero, land) == 20 * 10 - 10 * 6 + 2 * 2 + 10 * 10
    @test length(unique(land)) == 4                                     # sea and three pieces of land
    @test land[20, 5] != land[21, 5] && land[9, 5] != land[1, 5]
    g = SpaceGrid(r, 30)
    # nothing leaves the land, and nothing crosses the strait
    @test g.lap == g.lap' && maximum(abs, sum(g.lap, dims = 1)) < 1e-12
    west, east = findall(<(20), g.x), findall(>(20), g.x)
    @test nnz(g.lap[west, east]) == 0
    @test count(<(1e-9), abs.(eigvals(Symmetric(Matrix(g.lap))))) == 3  # one constant for each piece of land
    # the modes of a square are cos(kx), k = nπ/L; those of its cells 2n sin(kL/2n)/L
    square = SpaceGrid(Region([box(0, 1, 0, 1)]), 20)
    @test grid_modes(square, 2.0)[1:2] ≈ [0.0, 2 * 20 * sin(π / 40) / 2] atol = 1e-6
    # fixed value at the coast: u = 1 everywhere is steady when the coast is held at 1
    d = SpaceGrid(r, 30; boundary = :dirichlet)
    @test maximum(abs, d.lap * ones(d.n_points) .+ d.lap_boundary) < 1e-12
    @test_throws ErrorException SpaceGrid(r, 30; boundary = :periodic)

    mktempdir() do dir
        file = joinpath(dir, "island.csv")
        write(file, "# a triangle\nring,x,y\n1,0,0\n1,4,0\n1,0,3\n")
        @test read_region(file).rings == [[(0.0, 0.0), (4.0, 0.0), (0.0, 3.0)]]
        write(file, "ring,x,y\n1,0,0\n1,4,zero\n")
        @test_throws "line 3" read_region(file)
    end
end

@testset "squirrels" begin
    params(name) = joinpath(ROOT, "projects", "example-squirrels", "params", name * ".toml")
    # one wood: the reds disappear where c_G passes K_R/K_G
    cfg = load_config(params("squirrels"))
    m, p = cfg["_model"], model_params(cfg)
    e = cfg["continuation"]
    res = explore(m, p; param1 = e["param1"], range1 = Tuple(e["range1"]), settings = Forca.continuation_settings(cfg))
    @test any(sp -> sp.type == :bp && isapprox(sp.param, p.K_R / p.K_G; atol = 1e-4), sp for br in res.equilibria for sp in br.specialpoint)
    @test simulate(m, p, Forca.initial_state(m, p, cfg["simulate"]), (0.0, 100.0)).u[end] ≈ [0.0, p.K_G] atol = 1e-3

    # the map, on a coarse grid
    cfg = load_config(params("squirrels-uk"))
    m, p = cfg["_model"], model_params(cfg)
    run = Forca.space_run_settings(cfg)
    G = grid_model(m, space_grid(m, p; points = 80))
    U = homogeneous_grid_state(G, [p.K_R, 0.0])
    area = point_sizes(G, p)
    @test sum(area) ≈ 310_000 rtol = 0.03                               # km² of land
    @test maximum(abs, grid_rhs(U, G, p)) < 1e-12                       # reds at capacity: a steady state
    total() = sum(area .* grid_values(G, U, :grey))
    foreach(r -> Forca.release!(U, r, G, p), run.releases)
    @test total() ≈ sum(r.amount for r in run.releases)
    @test_throws "outside the domain" Forca.release!(U, Release(:grey, [700.0, 700.0], 0.0; amount = 1), G, p)
    x, y, V = grid_image(G, collect(1.0:G.grid.n_points), p)
    @test size(V) == (length(x), length(y)) && count(!isnan, V) == G.grid.n_points
    k = findfirst(==(7.0), V)
    @test [x[k[1]], y[k[2]]] ≈ [c[7] for c in grid_coordinates(G, p)]

    # a long strip of land: the greys advance at 2 √(D r_G (1 - c_R K_R/K_G)), less the
    # slow approach 3/(2 λ t) of a front to its final speed, λ = speed/2D
    mktempdir() do dir
        write(joinpath(dir, "strip.csv"), "ring,x,y\n1,0,0\n1,800,0\n1,800,8\n1,0,8\n")
        yaml = replace(read(m.file, String), "../maps/britain-ireland.csv" => "strip.csv")
        write(joinpath(dir, "strip.yaml"), yaml)
        strip = load_model(joinpath(dir, "strip.yaml"))
        sc = Dict("initial" => Dict("red" => p.K_R, "grey" => 0.0), "t_end" => 2000.0, "save_every" => 10.0)
        let_go = Release(:grey, [0.0, 4.0], 1905.0; radius = 20.0, value = 1.0)
        sim = simulate_space(strip, p, sc; space = SpaceSettings(points = 400), run = SpaceRunSettings(t_start = 1900.0, releases = [let_go]))
        @test sim.sol.t[1] == 1900.0 && maximum(grid_values(sim.G, sim.sol.u[1], :grey)) == 0
        reached(i) = maximum(sim.coords[1][grid_values(sim.G, sim.sol.u[i], :grey) .> 1.0])
        times, places = sim.sol.t[7:11] .- 1905.0, reached.(7:11)
        speed = 2 * sqrt(p.D * p.r_G * (1 - p.c_R * p.K_R / p.K_G))
        expected = speed - 3 * (2 * p.D / speed) / 2 * log(times[end] / times[1]) / (times[end] - times[1])
        @test (places[end] - places[1]) / (times[end] - times[1]) ≈ expected rtol = 0.03
        @test maximum(grid_values(sim.G, sim.sol.u[end], :red)[sim.coords[1] .< 100]) < 0.05 # and the reds are gone behind them
    end
end
