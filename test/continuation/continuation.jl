# Steady states followed in a parameter, and their diagram (src/continuation)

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
    sps = [sp for br in res.equilibria for sp in br.specialpoint if sp.type in (:fold, :bp)]
    @test !isempty(sps) && all(sp -> sp.type == :fold && abs(sp.param) < 1e-3, sps)
    # ... while a pitchfork stays a branch point
    m = model("pitchfork")
    res = explore(
        m,
        model_params(m);
        param1="mu",
        range1=(-1.0, 1.0),
        settings=ContinuationSettings(n_seeds=3, periodic_orbits=false, max_steps=400),
    )
    sps = [sp for br in res.equilibria for sp in br.specialpoint if sp.type in (:fold, :bp)]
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

@testset "XPP-style diagram data" begin
    m = model("hopf")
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

@testset "colours of the diagrams: three sets, the same in the app" begin
    chosen(name...) = Forca.diagram_colors(
        load_config(settings_file("hopf"); overrides=["diagram.colors=$n" for n in name]),
    )
    @test chosen() == chosen("xpp") == Forca.DIAGRAM_COLORS["xpp"]
    @test chosen("colour-blind") == Forca.DIAGRAM_COLORS["colour-blind"]
    @test_throws "colour-blind" chosen("auto")
    @test Forca.point_color(chosen("forca"), :real) == chosen("forca").points["bp"]
    # a marked point never has the colour of a line that it can lie on
    for colors in values(Forca.DIAGRAM_COLORS), kind in ("hopf", "fold", "fold_po", "pd")
        @test !(colors.points[kind] in (colors.steady..., colors.cycle...))
    end
    app = read(joinpath(pkgdir(Forca), "app", "diagram.py"), String)
    table = Forca.YAML.load(match(r"^DIAGRAM_COLORS = (\{.*?^\})"ms, app).captures[1])
    @test keys(table) == keys(Forca.DIAGRAM_COLORS)
    for (name, colors) in Forca.DIAGRAM_COLORS
        @test table[name]["steady"] == [colors.steady...]
        @test table[name]["cycle"] == [colors.cycle...]
        @test table[name]["pattern"] == colors.pattern && table[name]["wave"] == colors.wave
        @test table[name]["points"] == colors.points
    end
end
