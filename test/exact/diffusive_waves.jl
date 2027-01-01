# Travelling waves of a PDE: with z = u + iv, z' = (μ + iω)z - (1 + iβ)|z|²z + D∇²z has the exact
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
    @test occursin("In 2D, as straight crests", text) &&
        !occursin("neighbouring points", text)
end
