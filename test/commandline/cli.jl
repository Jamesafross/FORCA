# The `forca` command: arguments → what Forca.main takes (src/commandline/cli.jl)
using Forca: CLI

@testset "forca command" begin
    parse(args...; state=Dict{String,Any}()) = CLI.parse_args(collect(String, args); state)
    default = joinpath(ROOT, "params", "default.settings.yaml")

    @testset "arguments" begin
        r = parse("sim", "turing:1", "--2d", "--gif", "--t-end", "3000")
        @test (r.command, r.mode, r.params) == ("sim", "space", default)
        @test r.overrides == [
            "field.dimension=2",
            "simulate_space.gif=true",
            "simulate_space.set=turing:1",
            "simulate_space.t_end=3000",
        ]
        @test r.results == joinpath(ROOT, "results")
        @test CLI.main_args(r)[1:3] == ["sim", "space", default]
        # the order of the options does not matter; the last of two values wins
        @test parse("sim", "--t-end=5", "--gif", "--t_end=3000", "turing:1", "--2d").overrides ==
            r.overrides
        # the mode follows from the options only for sim
        @test parse("sim").mode == "point" &&
            parse("sim", "--t-end", "5").overrides == ["simulate.t_end=5"]
        @test parse("sim", "--gif").mode == "space"
        @test parse("sim", "--start", "A=0,K=2").overrides ==
            ["simulate_space.start=A=0,K=2"]
        @test parse("sim", "bank:my-set.2").overrides ==
            ["simulate_space.set=bank:my-set.2"]
        @test parse("sim", "hopf+turing:12").overrides ==
            ["simulate_space.set=hopf+turing:12"]
        # model parameters, negative values, lists, switches, any other setting
        @test parse("check", "etaI=-14.5").overrides == ["etaI=-14.5"]
        @test parse("continue", "--range1", "-20,0", "--no-periodic-orbits").overrides ==
            ["continuation.periodic_orbits=false", "continuation.range1=[-20,0]"]
        @test parse("diagram", "--no-periodic-orbits").overrides ==
            parse("continue", "--no-periodic-orbits").overrides
        # the diagrams of `continue all` have the colours of `diagram`, and only those
        for mode in ("steady-state", "all", "cycle", "pattern", "wave")
            @test parse("continue", mode, "--colors", "forca").overrides ==
                ["diagram.colors=forca"]
        end
        @test_throws Forca.CLI.UsageError parse("continue", "all", "--orbits", "none")
        @test parse("explore", "--keep", "turing").overrides == ["sample.keep=[turing]"]
        @test parse("explore", "--2d", "--static", "--n", "20").overrides ==
            ["field.dimension=2", "sample.n=20", "sample.static=true"]
        r = parse("explore", "static", "--2d", "--n-static", "5")
        @test r.mode == "static" &&
            r.overrides == ["field.dimension=2", "sample.n_static=5"]
        @test parse("sim", "--delays.n-polish", "3").overrides == ["delays.n_polish=3"]
        @test parse("instabilities", "--kernel_PsiEI", "gaussian").overrides ==
            ["field.kernel_PsiEI=gaussian"]
        # shortcuts, settings files by name, models
        r = parse("regroup", "-p", "neural-field-turing")
        @test (r.command, r.mode, r.params) ==
            ("explore", "regroup", settings_file("neural-field-turing"))
        @test parse("continue", "morris-lecar").params == settings_file("morris-lecar")
        @test parse("check", "-m", "gap-all").overrides == ["model=gap-all"]
        @test parse("onset", "turing:1", "--vary", "etaI,etaE").overrides ==
            ["onset.set=turing:1", "onset.vary=etaI,etaE"]
        r = parse(
            "compare",
            "turing:1",
            "--vary",
            "etaI",
            "--values",
            "0,0.4,0.8",
            "--show",
            "RE,K",
            "--2d",
            "--gif",
        )
        @test (r.command, r.mode) == ("sim", "compare")
        @test r.overrides == [
            "compare.show=[RE,K]",
            "compare.values=[0,0.4,0.8]",
            "compare.vary=etaI",
            "field.dimension=2",
            "simulate_space.gif=true",
            "simulate_space.set=turing:1",
        ]
        r = parse(
            "compare",
            "turing:1",
            "--vary",
            "etaI,c",
            "--factors",
            "0.5,1",
            "compare.values_for.c=[1,2]",
        )
        @test r.overrides == [
            "compare.factors=[0.5,1]",
            "compare.values_for.c=[1,2]",
            "compare.vary=etaI,c",
            "simulate_space.set=turing:1",
        ]
        r = parse("bank", "add", "stripes", "turing:1", "--note", "six peaks = nice")
        @test r.mode == "add" &&
            r.overrides ==
              ["bank.from=turing:1", "bank.name=stripes", "bank.note=six peaks = nice"]
        @test parse("bank", "import", "old/bank.yaml").overrides ==
            ["bank.import=" * abspath("old/bank.yaml")]
    end

    @testset "names of Forca 0.1" begin
        state = Dict{String,Any}(
            "last_field_simulation" => Dict(
                "params" => default,
                "results" => "r",
                "overrides" =>
                    ["simulate_field.gif=true", "simulate_field.set=turing:1"],
            ),
        )
        same(old, new) =
            CLI.main_args(parse(old...; state)) == CLI.main_args(parse(new...; state))
        @test same(["sim", "field", "--gif"], ["sim", "space", "--gif"])
        @test same(["sim", "mass"], ["sim", "point"])
        @test same(["field", "--n1", "9"], ["instabilities", "--n1", "9"])
        @test same(["sim", "--simulate_field.k", "1"], ["sim", "--simulate_space.k", "1"])
        @test same(["sim", "space", "epidemic-sheet"], ["sim", "space", "epidemic-2d"])
        @test parse("field", "field_scan.n2=0").overrides == ["instabilities.n2=0"]
        @test parse("replot"; state).overrides == ["simulate_space.set=turing:1"]
        @test sprint(io -> CLI.print_help("field"; io)) ==
            sprint(io -> CLI.print_help("instabilities"; io))
    end

    @testset "mistakes" begin
        message(args...) =
            try
                parse(args...)
                ""
            catch e
                e isa CLI.UsageError ? e.msg : rethrow()
            end
        @test occursin("--gif", message("sim", "--gfi"))
        @test occursin("--t-end", message("sim", "--t-edn", "3"))
        @test occursin("needs a value", message("sim", "--t-end", "--gif"))
        @test occursin("sim", message("smi"))
        @test occursin("replot", message("sim", "replto"))
        @test occursin("parameter set", message("check", "turing:1"))
        @test occursin("forca sim space", message("sim", "MODE=space"))
        @test occursin("No settings file", message("sim", "missing.toml"))
        @test occursin("name", message("bank", "add"))
        @test occursin("Two parameter sets", message("sim", "turing:1", "turing:2"))
        r = parse("sim", "t_end=20")
        @test occursin("--t-end 20", CLI.setting_hint(r)) &&
            isempty(CLI.setting_hint(parse("sim", "etaI=2")))
        @test CLI.forca_message("run make explore MODE=sample first") ==
            "run forca explore sample first"
        @test occursin("forca setup", CLI.forca_message("run `make setup`, or"))
    end

    @testset "remembered file, results folder and last simulation" begin
        dir = realpath(mktempdir())
        file, own = joinpath(dir, "state.toml"), joinpath(dir, "own.toml")
        cp(default, own)
        CLI.use([own]; io=devnull, file)
        @test CLI.current_params(CLI.load_state(file)) == own
        r = parse("sim", "turing:1", "--gif", "etaI=0.4"; state=CLI.load_state(file))
        @test r.params == own && r.results == joinpath(dir, "results")
        @test CLI.results_root(
            joinpath(dir, "results", "own", "onset", "onset_etaI.toml")
        ) == joinpath(dir, "results")
        run = joinpath(dir, "run.toml")
        CLI.save_run(run, r)
        @test all(
            getfield(CLI.load_run(run), f) == getfield(r, f) for f in fieldnames(CLI.Run)
        )
        # forca replot: the last field simulation, with new plot options
        CLI.remember!(r; file)
        CLI.remember!(parse("check"); file)
        q = parse("replot", "--t-plot", "50"; state=CLI.load_state(file))
        @test q.replayed && q.mode == "replot" && q.params == own
        @test q.overrides ==
            ["etaI=0.4", "simulate_space.set=turing:1", "simulate_space.t_plot=50"]
        q = parse("replot", "--gif", "--show", "RI"; state=CLI.load_state(file))
        @test q.replayed && "simulate_space.show=RI" in q.overrides
        @test !parse("replot", "turing:2"; state=CLI.load_state(file)).replayed
        rm(own)
        @test_throws CLI.UsageError CLI.current_params(CLI.load_state(file))
    end

    @testset "in step with the rest of Forca" begin
        # every command, mode and setting is known to both
        @test Set(first.(CLI.COMMANDS)) == Set(keys(Forca.COMMANDS))
        for (cmd, (default_mode, modes)) in Forca.COMMANDS
            @test Set(CLI.mode_names(cmd)) == Set(keys(modes))
            @test CLI.command_spec(cmd)[2] == default_mode
        end
        settings = CLI.known_settings()
        for (section, keys) in (
            "simulate_space" => Forca.FIELD_SIM_KEYS,
            "simulate_space" => setdiff(Forca.PDE_SIM_KEYS, ("releases",)),
            "bank" => Forca.BANK_KEYS,
            "onset" => Forca.ONSET_KEYS,
            "compare" => setdiff(Forca.COMPARE_KEYS, ("values_for",)),
        )   # values_for and releases are tables
            @test issubset(setdiff(keys, ("ranges",)), [s.name for s in settings[section]])
        end
        for (_, (_, _, modes)) in CLI.COMMANDS, (_, spec) in modes, section in spec.sections
            @test haskey(settings, section)
        end
        help =
            sprint(io -> CLI.print_help(io)) *
            join(sprint(io -> CLI.print_help(c; io)) for c in first.(CLI.COMMANDS))
        @test occursin("--t-end", help) && !occursin("make explore", help)
        @test !any(startswith("bank"), first.(CLI.param_files()))
    end
end

# Plots is loaded by the first figure of a command, so every later figure calls
# drawing code that is newer than the command itself
module LatePlots
using Forca
function command(dir)
    Core.eval(
        LatePlots,
        :(
            Forca.PLOTTER[] =
                (kind, data, path) -> kind == :broken ? error("no") : write(path, "drawn")
        ),
    )
    return [
        Forca.save_plot(k, nothing, joinpath(dir, "$k.png")) for
        k in (:first, :second, :broken)
    ]
end
end

@testset "figures drawn after Plots loads" begin
    before, dir = Forca.PLOTTER[], mktempdir()
    first, second, broken = @test_logs (:warn, r"Could not draw broken") LatePlots.command(
        dir
    )
    Forca.PLOTTER[] = before
    @test isfile(first) && isfile(second)
    @test isnothing(broken)          # so no path is printed for it
end

@testset "name=value on top of a sampled set" begin
    dir = mktempdir()
    pf = joinpath(dir, "shunting.toml")
    write_param_file(
        load_config(settings_file("neural-field-shunting"); overrides=["etaE=0.4"]), pf
    )
    sets = joinpath(dir, "sets_by_regime.toml")   # as Forca 0.1 wrote it
    write(sets, "[[turing_hopf]]\netaE = 0.4\nkappavI = 0.5\n")
    cfg = load_config(
        pf;
        results_root=joinpath(dir, "results"),
        overrides=[
            "simulate_space.set=turing_hopf:1",
            "simulate_space.sets_file=$sets",
            "etaE=0.45",
            "simulate_space.t_end=1.0",
            "simulate_space.n_x=32",
        ],
    )
    run_field_simulation(cfg)
    @test cfg["parameters"]["etaE"] == 0.45 && cfg["parameters"]["kappavI"] == 0.5
end

@testset "choosing the variables drawn" begin
    before = Forca.PLOTTER[]
    drawn = Dict{Symbol,Any}()
    Forca.PLOTTER[] = (kind, data, path) -> (drawn[kind]=data.vars; path)
    try
        for (dimension, picture, movie) in
            ((1, :spacetime, :spacetime_gif), (2, :sheet, :sheet_gif))
            root = mktempdir()
            small = [
                "field.dimension=$dimension",
                "simulate_space.t_end=2",
                "simulate_space.save_every=1",
                "simulate_space.n_x=16",
                "simulate_space.domain_length=20",
                "simulate_space.gif=true",
            ]
            config(extra...) = load_config(
                GAP_II;
                results_root=root,
                overrides=["model=$SLOW_MODEL", small..., extra...],
            )
            res, _ = run_field_simulation(config())
            @test res.model.record == drawn[picture] == drawn[movie] == [:RE, :RI]
            # a finished run drawn again with another variable: same folder, no new
            # simulation
            run_field_replot(config("simulate_space.show=RI"))
            @test drawn[picture] == drawn[movie] == [:RI]
            # not saved
            @test_throws ErrorException run_field_replot(config("simulate_space.show=K"))
            # a variable that the model does not record is saved too
            res, _ = run_field_simulation(config("simulate_space.show=[K,RI]"))
            @test drawn[movie] == [:K, :RI] && res.model.record == [:RE, :RI, :K]
            run_field_replot(config("simulate_space.show=K"))
            @test drawn[movie] == [:K]
            # … and does not outlive a new run without it
            run_field_simulation(config())
            @test_throws ErrorException run_field_replot(config("simulate_space.show=K"))
            @test_throws ErrorException run_field_simulation(
                config("simulate_space.show=rI")
            )   # no such variable
            @test length(readdir(root)) == 1
        end
    finally
        Forca.PLOTTER[] = before
    end
end
