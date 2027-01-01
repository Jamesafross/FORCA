# The equations of a field on a sheet, and their time stepping

@testset "sheet simulation matches the dispersion relation" begin
    for name in ("gap-ii-conductance", "nogap", SLOW_MODEL), c in (1.0, Inf)
        m = sheet_model(name)
        p = model_params(m; c)
        u = find_steady_states(m, p)[1]
        g = SheetGrid(2 * 2π / 1.5, 12)
        F = sheet_rhs(m, p, g; directions=3)
        y = Forca.homogeneous_field_state(F, u)
        dy = similar(y)
        F(dy, y, nothing, 0.0)
        @test maximum(abs, dy) < 1e-8
        λ, v = leading_mode(field_matrix(u, m, p, 2π * 2 / g.L; directions=3))
        h = 1e-6
        dyp = similar(y)
        F(dyp, Forca.add_field_mode!(copy(y), F, v, 2, h), nothing, 0.0)
        target = Forca.add_field_mode!(zeros(length(y)), F, λ .* v, 2, 1.0)
        @test maximum(abs, (dyp .- dy) ./ h .- target) < 1e-4 * (1 + maximum(abs, target))
    end
end

@testset "sheet transforms" begin
    for n in (10, 48), fields in (1, 3)
        g = SheetGrid(3.0, n; fields)
        X = randn(Forca.Random.MersenneTwister(1), g.N, 3)
        X̂ = Forca.to_fourier!(similar(X), X, g.transforms)
        T = g.axis.T
        @test all(j -> reshape(X̂[:, j], n, n) ≈ T * reshape(X[:, j], n, n) * T', 1:3)
        @test Forca.to_grid!(similar(X), X̂, g.transforms) ≈ X
    end
    # a rectangle
    g = SheetGrid((3.0, 5.0), (10, 48); fields=2)
    X = randn(Forca.Random.MersenneTwister(1), g.N, 2)
    X̂ = Forca.to_fourier!(similar(X), X, g.transforms)
    Tx, Ty = g.axis.T, Forca.RingGrid(5.0, 48).T
    @test all(j -> reshape(X̂[:, j], 10, 48) ≈ Tx * reshape(X[:, j], 10, 48) * Ty', 1:2)
    @test Forca.to_grid!(similar(X), X̂, g.transforms) ≈ X
end

# A model whose equations have no version for 8 points at once (tanh)
const TANH_FIELD = """
name: tanh-field
parameters: {a: 3.0, b: 2.0, s: 1.0, c: 2.0}
variables:
  u: [-3.0, 3.0]
  v: [-3.0, 3.0]
equations:
  u: -u + a*psi_u - b*v
  v: 0.3*(psi_v - v)
field:
  inputs:
    psi_u: {source: tanh(u), kernel: exponential, scale: s, speed: c}
    psi_v: {source: u, kernel: wizard_hat, scale: s, speed: c}
"""

@testset "time stepping on a sheet" begin
    # exact integrals of the delay equations
    φ(μ) = Forca.exponential_moments!(zeros(ComplexF64, 9), complex(μ))
    for μ in (-0.01 + 0.0im, -2.0 + 1.9im, -2.0 + 2.4im, -5.0 - 40.0im), p in (0, 3, 8)
        n = 20000
        @test φ(μ)[p + 1] ≈
            sum(exp(μ * (1 - (i - 0.5) / n)) * ((i - 0.5) / n)^p for i in 1:n) / n rtol =
            1e-5
    end
    @test collect(Forca.extrapolation_shares([0.0, -1.0, -2.0, -3.0], 0.0, 1.0)) ≈
        [251 / 720, Forca.DRIVE_CAUTION * 19 / 720]

    # the same solution as Tsit5 on the whole sheet
    tanh_model = set_field_dimension!(load_model(tmp_model(TANH_FIELD)), 2)
    for (m, c, simd) in (
            (sheet_model("gap-ii"), Inf, true),
            (sheet_model("gap-ii"), 1.0, true),
            (tanh_model, 2.0, false),
            (tanh_model, 50.0, false),
        ),
        absorbing in (false, true)

        p = model_params(m; c)
        u = find_steady_states(m, p)[1]
        n, L = 14, 12.0                       # 196 points: not a multiple of 8
        edges = if absorbing
            Forca.absorbing_edges(
                u,
                m,
                p,
                Dict("boundary" => "absorbing", "edge_width" => 3.0),
                L,
                n;
                dims=2,
            )
        else
            nothing
        end
        F = sheet_rhs(
            m,
            p,
            SheetGrid(Forca.enlarged(edges, L, n)...; fields=length(m.inputs));
            directions=2,
            edges,
        )
        @test Forca.can_step(F)
        y = Forca.homogeneous_field_state(F, u)
        y[1:(n_variables(m) * F.g.N)] .*=
            1 .+ 0.1 .* randn(Forca.Random.MersenneTwister(2), n_variables(m) * F.g.N)
        Forca.equilibrate_delays!(y, F)
        S = Forca.SheetStepper(F, copy(y); abstol=1e-9, reltol=1e-7)
        @test S.simd == simd
        @test Forca.step_to!(S, 3.0) && S.t == 3.0
        exact = Forca.ODE.solve(
            Forca.ODE.ODEProblem(F, y, (0.0, 3.0)),
            Forca.ODE.Tsit5();
            abstol=1e-11,
            reltol=1e-10,
            save_everystep=false,
        ).u[end]
        @test maximum(abs, S.y .- exact) < 1e-5 * maximum(abs, exact)
    end
    # on a rectangle, a pattern that only varies along x or y does the same as on a square
    m = sheet_model("gap-ii")
    p = model_params(m; c=2.0)
    u = find_steady_states(m, p)[1]
    function advance(sides, points, field)
        F = sheet_rhs(m, p, SheetGrid(sides, points; fields=length(m.inputs)); directions=2)
        y = Forca.homogeneous_field_state(F, u)
        y[1:F.g.N] .*= vec([field(a, b) for a in 0:(points[1] - 1), b in 0:(points[2] - 1)])
        Forca.equilibrate_delays!(y, F)
        S = Forca.SheetStepper(F, y; abstol=1e-9, reltol=1e-7)
        Forca.step_to!(S, 3.0)
        return reshape(S.y[1:F.g.N], points)
    end
    wave(a) = 1 + 0.1 * cospi(2a / 14)
    square = advance((12.0, 12.0), (14, 14), (a, b) -> wave(a))
    @test advance((12.0, 7.0), (14, 8), (a, b) -> wave(a))[:, 3] ≈ square[:, 1] rtol = 1e-5
    @test advance((7.0, 12.0), (8, 14), (a, b) -> wave(b))[3, :] ≈ square[:, 1] rtol = 1e-5
    # diffusion: not for this method
    m = sheet_model(SLOW_MODEL)
    F = sheet_rhs(m, model_params(m; c=Inf), SheetGrid(12.0, 12))
    @test !Forca.can_step(F)
end
