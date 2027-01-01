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

@testset "delays on a sheet against the full history" begin
    # ψ̂(t) = Ŵ(k, 0) ŝ(0) + ∫₀ᵗ (c²τ/σ²) e^{-cτ/σ} J₀(kcτ) (ŝ(t - τ) - ŝ(0)) dτ with every
    # past value of ŝ, from a disk with a sharp edge
    m = sheet_model("gap-ii-conductance")
    p = model_params(m; c=1.0)
    u, L, n, T = find_steady_states(m, p)[1], 8.0, 16, 1.0
    N, nv, ni = n^2, n_variables(m), length(m.inputs)
    function start(F)
        y = Forca.homogeneous_field_state(F, u)
        y[1:N] .*= [hypot(a - 8.5, b - 8.5) < 4 ? 1.5 : 0.8 for a in 1:n for b in 1:n]
        return y
    end
    function with_waves(directions; delays=:waves)
        F = sheet_rhs(m, p, SheetGrid(L, n; fields=ni); directions)
        y = Forca.equilibrate_delays!(start(F), F)
        S = Forca.SheetStepper(F, y; abstol=1e-10, reltol=1e-9, delays)
        Forca.step_to!(S, T)
        return S.y[1:(nv * N)]
    end
    function with_history(steps)
        g, h = SheetGrid(L, n; fields=ni), T / steps
        y = start(sheet_rhs(m, p, g))[1:(nv * N)]
        σs = [getproperty(p, inp.scale) for inp in m.inputs]
        ks = sort(unique(round.(g.k; digits=9)))
        shell = [findfirst(==(round(k; digits=9)), ks) for k in g.k]
        G = [
            (τ=j * h; h * p.c^2 * τ / σ^2 * exp(-p.c * τ / σ) * bessel_j0(k * p.c * τ)) for
            k in ks, j in 1:steps, σ in σs
        ]
        function source(y)
            s, one = zeros(N, ni), zeros(ni)
            for x in 1:N
                m.source_iip(one, y[x:N:end], p)
                s[x, :] .= one
            end
            return Forca.to_fourier!(similar(s), s, g.transforms)
        end
        s₀, past = source(y), Matrix{Float64}[]
        function drive()
            ψ̂ = [(1 + (σ * k)^2)^-1.5 for k in g.k, σ in σs] .* s₀
            for j in eachindex(past)
                ψ̂ .+= G[shell, j, :] .* past[end + 1 - j]
            end
            return Forca.to_grid!(similar(ψ̂), ψ̂, g.transforms)
        end
        function rate(y, ψ)
            dy, one = similar(y), zeros(nv)
            for x in 1:N
                m.local_rhs_iip(one, y[x:N:end], ψ[x, :], p)
                dy[x:N:end] .= one
            end
            return dy
        end
        ψ = drive()
        # Heun's method; ψ(t + h) needs earlier sources only
        for _ in 1:steps
            push!(past, source(y) .- s₀)
            ψ_next, f = drive(), rate(y, ψ)
            y += h / 2 .* (f .+ rate(y .+ h .* f, ψ_next))
            ψ = ψ_next
        end
        return y
    end
    rough, fine, finest = with_history.((100, 200, 400))
    first_guess, reference = (4 .* fine .- rough) ./ 3, (4 .* finest .- fine) ./ 3
    own_error = maximum(abs, first_guess .- reference)
    distance(directions) = maximum(abs, with_waves(directions) .- reference)
    @test own_error < 1e-8
    @test distance(0) < 1e-7
    @test distance(24) < 1e-6
    # the solver that keeps the past, with adaptive steps
    past = with_waves(0; delays=:history)
    @test maximum(abs, past .- reference) < 1e-7
    @test Forca.bessel_j0(2.404825557695773) ≈ 0 atol = 1e-13
    @test Forca.bessel_j0(300.0) ≈ -0.03329855487630567 atol = 1e-12
    # the comparison does see a wrong kernel
    @test distance(2) > 1e-4
end
