# forca continue wave (src/continuation/waves/)

@testset "solving for a fold" begin
    # the parameter part of the tangent is `slope`; it is zero at x = 0.3
    slope(x) = 1 - (x / 0.3)^3
    point(x) = (x, 1, [0.0, slope(x)])
    @test Forca._find_fold(point, slope(0), 1.0, slope(1)) ≈ 0.3 atol = 1e-6
    # where no solution is found next to it there is no fold to give
    patchy(x) = 0.1 < x < 0.6 ? nothing : point(x)
    @test isnothing(Forca._find_fold(patchy, slope(0), 1.0, slope(1)))
end

@testset "forca continue wave" begin
    dir = mktempdir()
    write(joinpath(dir, "plane-waves.yaml"), PLANE_WAVES)
    write(
        joinpath(dir, "waves.toml"),
        "model = \"plane-waves.yaml\"\n[field]\nk_max = 6.0\nn_k = 60\n[continuation]\nvary = \"mu\"\nrange = [-2.0, 1.0]\nk = 0.5\nn_wavelengths = 3\n",
    )
    run(ov...) = run_continue(
        load_config(
            joinpath(dir, "waves.toml");
            overrides=[ov...],
            results_root=joinpath(dir, "results"),
        ),
        :wave,
    )
    found = run()
    nm, w = only(found.waves)
    d = check_results(found)
    @test length(d["branches"]["wave_$nm"]["speed"]) == length(w.points)
    o = only(f.point for f in found.followed if f.point.name == nm).onset
    @test o.type == :turing_hopf && o.k == 0.5 && w.onset == o.param && !w.subcritical
    out = only(d for (d, _, fs) in walkdir(joinpath(dir, "results")) if "summary.txt" in fs)
    @test all(
        isfile(joinpath(out, x)) for x in (
            "points.csv",
            "steady.csv",
            "wave_$nm.csv",
            "wave_changes_$nm.csv",
            "wave_profile_$nm.csv",
        )
    )
    text = read(joinpath(out, "summary.txt"), String)
    @test occursin("Supercritical", text) &&
        occursin("on a ring of 3 wavelengths: stable", text) &&
        occursin("nearest the set (mu = ", text)
    # the same wave found by a simulation at the set, and followed both ways to the same
    # branch
    nm, s = only(run("continuation.from=set", "continuation.range=[0.3,0.8]").waves)
    @test nm == "set" &&
        isnan(s.onset) &&
        s.points[1].param <= 0.3 &&
        s.points[end].param >= 0.8
    speeds(b) = (
        q=sort(b.points, by=q -> q.param);
        (
            v -> (
                i=searchsortedlast([x.param for x in q], v);
                t=(v - q[i].param) / (q[i + 1].param - q[i].param);
                (1 - t) * q[i].speed + t * q[i + 1].speed
            )
        )
    )
    @test speeds(w)(0.5) ≈ speeds(s)(0.5) rtol = 1e-3
    @test_throws ErrorException run("continuation.from=TH9")
    @test_throws ErrorException run("field.dimension=2")
end
