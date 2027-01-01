# One command simulates every model in space; the model file decides how

@testset "simulating in space" begin
    out = mktempdir()
    pde = joinpath(out, "pde.toml")
    write(
        pde,
        """
        model = "brusselator-turing"
        [simulate]
        t_end = 50.0
        perturb = "random"
        [simulate_space]
        t_end = 2.0
        n_x = 64
        """,
    )
    run(file, overrides...) = Forca.main(
        ["sim", "space", file, overrides...]; results_root=joinpath(out, "results")
    )
    folder(name, kind) = joinpath(out, "results", name, kind)

    @testset "a PDE" begin
        res = run(pde)
        @test res.sol.t[end] == 2.0             # [simulate_space] wins over [simulate]
        @test isfile(joinpath(folder("pde", "simulate_space"), "final.csv"))
        # the options every model in space has
        res = run(
            pde, "field.dimension=2", "simulate_space.boundary=periodic", "space.points=12"
        )
        @test res.G.grid.dims == 2 && res.G.grid.boundary == :periodic
        # settings of a neural field: left out in a file, an error when typed
        @test_throws "neural field" run(pde, "simulate_space.n_x=32")
        @test_throws "Unknown" run(pde, "simulate_space.nx=32")
        @test_throws "neural fields only" Forca.main(
            ["sim", "replot", pde]; results_root=joinpath(out, "results")
        )
        @test !Forca.can_redraw(res)
    end

    @testset "a neural field" begin
        small = ["simulate_space.$s" for s in ("t_end=1", "n_x=32", "n_wavelengths=2")]
        res = run(GAP_II, small...)
        @test Forca.can_redraw(res) && res[1].sol.t[end] == 1.0
        @test_throws "a PDE" run(GAP_II, "simulate_space.t_start=1")
        # as written in Forca 0.1: the same run
        old = replace.(small, "simulate_space" => "simulate_field")
        again = Forca.main(["sim", "field", GAP_II, old...]; results_root=out)
        @test again[1].sol.u[end] == res[1].sol.u[end]
        # a run that Forca 0.1 saved can still be drawn again
        new = Forca._field_run_folder(load_config(GAP_II; overrides=old, results_root=out))
        before = joinpath(
            out, replace(relpath(new, out), "simulate_space" => "simulate_field")
        )
        mkpath(dirname(before))
        mv(new, before)
        rm(dirname(new))
        cfg = load_config(GAP_II; overrides=small, results_root=out)
        @test Forca._field_run_folder(cfg) == before
    end

    @test_throws "has no space" run(
        joinpath(ROOT, "examples", "params", "morris-lecar.toml")
    )
end

@testset "parameter files of Forca 0.1" begin
    file = joinpath(mktempdir(), "old.toml")
    write(
        file,
        """
        model = "gap-ii"
        [simulate_field]
        t_end = 1.0
        n_x = 32
        [simulate_space]
        t_end = 3.0
        [field_scan]
        n1 = 7
        """,
    )
    cfg = load_config(file; overrides=["simulate_field.k=1.5"])
    @test cfg["simulate_space"] == Dict("t_end" => 3.0, "n_x" => 32, "k" => 1.5)
    @test cfg["instabilities"] == Dict("n1" => 7)
    @test !haskey(cfg, "simulate_field") && !haskey(cfg, "field_scan")
    for (old, new) in ("mass" => "point", "field" => "space")
        @test Forca.level_from_config(cfg, old).name ==
            Forca.level_from_config(cfg, new).name
    end
    @test_throws "point" Forca.level_from_config(cfg, "line")
    @test simulate_field === simulate_space && run_field === run_instabilities
end
