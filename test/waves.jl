# forca continue wave (src/continuation/waves.jl)

# z = u + iv with z' = (μ + iω)z - |z|²z + A w ⊗ z has the exact waves z = r e^{i(kx - Ωt)}:
#   r² = μ + A Re Ŵ,  -Ω = ω + A Im Ŵ,  Ŵ = Ŵ(k, -iΩ) with the conduction delays
const PLANE_WAVES = """
name: plane-waves
parameters: {mu: 0.5, omega: -1.0, A: 1.5, sigma: 1.0, c: 2.0}
variables:
  u: [-2.0, 2.0]
  v: [-2.0, 2.0]
equations:
  u: mu*u - omega*v - (u^2 + v^2)*u + A*Pu
  v: mu*v + omega*u - (u^2 + v^2)*v + A*Pv
field:
  inputs:
    Pu: {source: u, kernel: exponential, scale: sigma, speed: c}
    Pv: {source: v, kernel: exponential, scale: sigma, speed: c}
record: [u, v]
"""

@testset "travelling waves with an exact solution" begin
    dir = mktempdir()
    write(joinpath(dir, "plane-waves.yaml"), PLANE_WAVES)
    m = load_model(joinpath(dir, "plane-waves.yaml"))
    p, k = m.defaults, 0.5
    W(q, λ, p) = Forca.evaluate_transfer(kernel_transfer(:exponential, p.sigma, p.c, q), λ)
    function exact(p)
        Ω = -p.omega
        for _ in 1:200
            Ω = -p.omega - p.A * imag(W(k, -im * Ω, p))
        end
        return p.mu + p.A * real(W(k, -im * Ω, p)), Ω        # r², Ω
    end
    r2, Ω = exact(p)
    # the wave turns the other way round for u + iv and u - iv; both run to the right for Ω
    # > 0
    onset = let a = -3.0, b = 0.5
        for _ in 1:80
            x = (a + b) / 2
            exact(merge(p, (mu=x,)))[1] > 0 ? (b = x) : (a = x)
        end
        (a + b) / 2
    end
    br = follow_wave(
        m,
        p,
        "mu",
        onset,
        k,
        exact(merge(p, (mu=onset,)))[2],
        [0.0, 0.0],
        (onset - 0.5, 1.0);
        unstable_above=true,
        scale=0.3,
    )
    @test !br.subcritical &&
        isempty(br.folds) &&
        br.points[end].param >= 1.0 &&
        isempty(br.warning)
    for q in br.points[1:5:end]
        r2q, Ωq = exact(merge(p, (mu=q.param,)))
        @test q.speed ≈ Ωq / k rtol = 1e-7
        # the crest lies between two points
        @test maximum(abs, q.U[:, 1]) ≈ sqrt(r2q) rtol = 1e-2
        @test sum(abs2, q.U) / size(q.U, 1) ≈ r2q rtol = 1e-7
    end

    # stability: with z = (r + a e^{μt + iqx} + b̄ e^{μ̄t - iqx}) e^{i(kx - Ωt)} the rates
    # solve a 2 × 2 problem
    i = argmin([abs(q.param - 0.5) for q in br.points])
    q0 = br.points[i]
    p0 = merge(p, (mu=q0.param,))
    r2, Ω = exact(p0)
    g = WaveGrid(k, size(q0.U, 1) ÷ 2)
    a0 = p0.mu + im * (p0.omega + Ω) - 2r2
    lock, _ = local_growth(m, p0, g, br.split, q0.U, q0.speed)
    @test lock ≈ maximum(real, eigvals([a0 -r2; -r2 conj(a0)])) atol = 1e-6
    L = WaveLinear(m, p0, g, br.split, q0.U, q0.speed)
    # in the frame of the wave, for a perturbation of any wavenumber Q
    function det2(μ, Q)
        s = Ω / k
        up = a0 + p0.A * W(abs(k + Q), μ - im * (Ω + s * Q), p0) + im * s * Q - μ
        down = conj(a0) + p0.A * W(abs(k - Q), μ + im * (Ω - s * Q), p0) + im * s * Q - μ
        return up * down - r2^2
    end
    for q in (0.0, 0.25k, 0.5k)
        rate = wave_growth(L, lock; q)
        # the rate found is a zero of the exact determinant for one of the wavenumbers q +
        # nk
        @test rate.growth < 0 && rate.unstable == 0
        near = minimum(
            abs(det2(complex(rate.growth, sg * rate.ω), q + n * k)) for
            sg in (-1, 1), n in -4:4
        )
        @test near < 1e-4
    end
    @test maximum(ring_growths(m, p, br, q0; n_wavelengths=4)) < 1e-3
    # just past the onset of a wavenumber that is not the first to grow, the wave is
    # unstable to its neighbours (Eckhaus), and the rate is again exact
    small = br.points[4]
    ps = merge(p, (mu=small.param,))
    r2, Ω = exact(ps)
    a0 = ps.mu + im * (ps.omega + Ω) - 2r2
    p0 = ps
    q = 0.25k
    rate = wave_growth(
        WaveLinear(
            m, ps, WaveGrid(k, size(small.U, 1) ÷ 2), br.split, small.U, small.speed
        ),
        local_growth(
            m, ps, WaveGrid(k, size(small.U, 1) ÷ 2), br.split, small.U, small.speed
        )[1];
        q,
    )
    @test rate.growth > 1e-3 && rate.unstable >= 1
    @test minimum(
        abs(det2(complex(rate.growth, sg * rate.ω), q + n * k)) for sg in (-1, 1), n in -4:4
    ) < 1e-4
    # a local growth rate just below zero does not hide that
    near_zero = wave_growth(
        WaveLinear(
            m, ps, WaveGrid(k, size(small.U, 1) ÷ 2), br.split, small.U, small.speed
        ),
        -5e-4;
        q,
    )
    @test near_zero.unstable == rate.unstable && near_zero.growth ≈ rate.growth
end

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

# The same without inputs, in a PDE: z' = (μ + iω)z - (1 + iβ)|z|²z + D∇²z has the exact
# waves r e^{i(kx - Ωt)}, r² = μ - Dk², Ω = βr² - ω
const DIFFUSIVE_WAVES = """
name: diffusive-waves
parameters: {mu: 1.0, omega: -1.0, b: 3.0, D: 1.0, L: 25.0}
variables:
  u: [-2.0, 2.0]
  v: [-2.0, 2.0]
equations:
  u: mu*u - omega*v - (u^2 + v^2)*(u - b*v)
  v: mu*v + omega*u - (u^2 + v^2)*(v + b*u)
diffusion: {u: D, v: D}
space: {length: L, points: 100, boundary: periodic, dimensions: 1}
record: [u, v]
"""

@testset "travelling waves of a PDE" begin
    dir = mktempdir()
    write(joinpath(dir, "diffusive-waves.yaml"), DIFFUSIVE_WAVES)
    write(
        joinpath(dir, "waves.toml"),
        "model = \"diffusive-waves.yaml\"\n[continuation]\nvary = \"D\"\nrange = [0.5, 20.0]\n[field]\nk_max = 2.0\n",
    )
    cfg = load_config(joinpath(dir, "waves.toml"); results_root=joinpath(dir, "results"))
    found = run_continue(cfg, :wave)
    m, p, w = found.model, model_params(cfg), only(found.waves).second
    k = 2π / 25                                        # one wave on the domain
    @test w.k ≈ k
    @test w.onset ≈ 1 / k^2 rtol = 1e-6
    # growth of e^{μt + iqx}, exact
    function growth(D, q)
        r2, c = 1 - D * k^2, 1 + 3im
        Ω = 3r2 + 1
        diagonal(κ, c, i) = 1 + i * (Ω - 1) - 2c * r2 - D * κ^2
        return eigvals(
            [diagonal(k + q, c, im) -c * r2; -conj(c) * r2 diagonal(k - q, conj(c), -im)]
        )
    end
    for q in w.points[1:8:end]
        r2 = 1 - q.param * k^2
        @test abs(q.speed) ≈ (3r2 + 1) / k rtol = 1e-6
        @test sum(abs2, q.U) / size(q.U, 1) ≈ r2 rtol = 1e-6
    end
    q0 = w.points[argmin([abs(q.param - 1.0) for q in w.points])]
    L = WaveLinear(
        m,
        set_param(p, "D", q0.param),
        WaveGrid(k, size(q0.U, 1) ÷ 2),
        w.split,
        q0.U,
        q0.speed,
    )
    for q in (0.0, 0.2k, 0.5k)
        found_rates = wave_eigenvalues(L; q)
        for n in -2:2, μ in growth(q0.param, q + n * k)
            @test minimum(abs(real(μ) - real(z)) for z in found_rates) < 1e-6
        end
        # ripples along the crests of a sheet: every rate falls by D ripple²
        @test real(wave_eigenvalues(L; q, ripple=0.3)[1]) ≈
            real(found_rates[1]) - q0.param * 0.09 atol = 1e-8
    end
    @test local_growth(m, p, L.g, L.sp, q0.U, q0.speed)[1] == -Inf
    text = read(
        joinpath(
            only(
                d for (d, _, fs) in walkdir(joinpath(dir, "results")) if "summary.txt" in fs
            ),
            "summary.txt",
        ),
        String,
    )
    @test occursin("On a sheet, as straight crests", text) &&
        !occursin("neighbouring points", text)
end
