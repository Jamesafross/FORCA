# Tests of neural fields on a sheet (field.dimension = 2).
# Included from runtests.jl (uses its helpers).

sheet_model(name) = set_field_dimension!(model(name), 2)

@testset "kernels on a sheet" begin
    # ∫ w(r) e^{-λr/c} J₀(kr) 2πr dr by brute force
    bessel_j0(x) = sum(cos(x * sin((i - 0.5) * π / 200)) for i in 1:200) / 200
    shape(kind, r, σ) =
        (kind == :exponential ? 1.0 : 2 * (r / 2σ - 1)) * exp(-r / σ) / (2π * σ^2)
    function transform(kind, σ, c, k, λ; n=4000)
        h = 40σ / n
        simpson(i) =
            if i in (0, n)
                1
            elseif isodd(i)
                4
            else
                2
            end
        return h / 3 * sum(
            simpson(i) *
            shape(kind, i * h, σ) *
            exp(-λ * i * h / c) *
            bessel_j0(k * i * h) *
            2π *
            i *
            h for i in 0:n
        )
    end
    for kind in (:exponential, :wizard_hat),
        (σ, c, k, λ) in
        ((1.3, 0.5, 0.9, 0.1 + 0.4im), (0.7, 2.0, 3.0, 0.2 - 1.0im), (1.0, Inf, 1.7, 0.0im))

        W, dW = sheet_symbol(kind, σ, c, k, λ)
        @test W ≈ transform(kind, σ, c, k, λ) atol = 1e-8
        @test dW ≈
            (
            sheet_symbol(kind, σ, c, k, λ + 1e-5)[1] -
            sheet_symbol(kind, σ, c, k, λ - 1e-5)[1]
        ) / 2e-5 atol = 1e-7
        # the finite linear system used by the simulation converges to it
        @test Forca.evaluate_transfer(sheet_transfer(kind, σ, c, k; directions=16), λ) ≈ W atol =
            1e-8
        # total weight as on a line
        @test sheet_symbol(kind, σ, c, 0.0, 0.0)[1] ≈ kernel_weight(kind) atol = 1e-12
    end
    # a Gaussian without delays has the same transform on a line and on a sheet
    @test sheet_transfer(:gaussian, 1.3, Inf, 0.8) ==
        kernel_transfer(:gaussian, 1.3, Inf, 0.8)
    @test_throws ErrorException sheet_transfer(:gaussian, 1.3, 2.0, 0.8)
end

@testset "no growing mode of a delayed sheet is missed" begin
    # how often det G winds round 0 along the edge of a half disk in Re λ > 0 is the number
    # of its zeros there
    function n_growing(C, k)
        n = size(C.Jloc, 1)
        R = 50 * (1 + opnorm(C.Jloc))
        phase(z) = logabsdet(Forca.characteristic(C, k, z)[1])[2]
        # the upper half: up the imaginary axis and back along the arc
        path = [
            im .* [0; exp.(range(log(1e-5), log(R); length=150))]
            R .* cis.(range(π / 2, 0; length=20)[2:end])
        ]
        d = phase.(path)
        for _ in 1:20
            far = [i for i in 1:(length(path) - 1) if abs(angle(d[i + 1] / d[i])) > 0.8]
            isempty(far) && break
            for i in reverse(far)
                z = (path[i] + path[i + 1]) / 2
                insert!(path, i + 1, z)
                insert!(d, i + 1, phase(z))
            end
        end
        turn = sum(angle(d[i + 1] / d[i]) for i in 1:(length(d) - 1))
        return -turn / π
    end
    m = sheet_model("gap-ii")
    counts = Int[]
    for etaI in (-15.0, -8.0, -3.0, 1.0), kappavI in (0.5, 1.5), c in (0.3, 4.0)
        p = model_params(m; etaI, kappavI, c)
        for u in find_steady_states(m, p)
            C = Forca.SheetCharacteristic(u, m, p)
            ks = [0.0, 0.2, 0.6, 1.5, 4.0]
            for (k, λs) in zip(ks, Forca.dispersion_spectra(u, m, p, FieldSettings(ks)))
                found = sum(if real(λ) <= 0
                    0
                elseif imag(λ) == 0
                    1
                else
                    2
                end for λ in λs)
                @test n_growing(C, k) ≈ found atol = 0.05
                push!(counts, found)
            end
        end
    end
    # some of every kind, or this would say little
    @test 0 in counts && maximum(counts) >= 2
end

@testset "fitted waves of a delayed sheet kernel" begin
    @test sum(real, Forca.FITTED_WAVES.w) ≈ 1
    @test all(a -> real(a) > 0, Forca.FITTED_WAVES.a)                    # every wave decays
    σ, c = 1.3, 0.8
    for k in (0.0, 0.2, 1.0, 3.0, 10.0, 60.0)
        T = sheet_transfer(:exponential, σ, c, k)
        @test Forca.evaluate_transfer(T, 0.0) ≈ sheet_symbol(:exponential, σ, c, k, 0.0)[1] atol =
            1e-12
        for ω in (0.1, 1.0, 3.0, 10.0, 50.0)
            @test Forca.evaluate_transfer(T, ω * im) ≈
                sheet_symbol(:exponential, σ, c, k, ω * im)[1] atol = 0.0025
        end
    end
    # the errors that kernels.jl gives, with the narrow peaks at ω = ck
    function worst(kind, lo, hi)
        return maximum(exp.(range(log(lo), log(hi); length=40))) do k
            maximum([0.0; range(0.05, 2.0; length=60); range(0.95, 1.05; length=60)]) do x
                T = sheet_transfer(kind, 1.0, 1.0, k)
                abs(
                    Forca.evaluate_transfer(T, x * k * im) -
                    sheet_symbol(kind, 1.0, 1.0, k, x * k * im)[1],
                )
            end
        end
    end
    @test worst(:exponential, 0.01, 4) < 1e-4 && worst(:wizard_hat, 0.01, 4) < 2e-4
    @test worst(:exponential, 4, 60) < 0.0045 && worst(:wizard_hat, 4, 60) < 0.007
    @test 0.005 < worst(:exponential, 60, 300) < 0.009 &&
        worst(:wizard_hat, 60, 300) < 0.009
end

@testset "delays on a sheet against the full history" begin
    # ψ̂(t) = Ŵ(k, 0) ŝ(0) + ∫₀ᵗ (c²τ/σ²) e^{-cτ/σ} J₀(kcτ) (ŝ(t - τ) - ŝ(0)) dτ with every
    # past value of ŝ, from a disk with a sharp edge
    bessel_j0(x) = sum(cos(x * sin((i - 0.5) * π / 200)) for i in 1:200) / 200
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

@testset "field.dimension" begin
    cfg = load_config(GAP_II; overrides=["field.dimension=2"])
    @test field_dimension(cfg["_model"]) == 2
    @test_throws ErrorException set_field_dimension!(cfg["_model"], 3)
    @test_throws ErrorException load_config(
        GAP_II; overrides=["model=fold", "field.dimension=2"]
    )
end

@testset "dispersion relation on a sheet" begin
    m = sheet_model("gap-ii-conductance")
    p = model_params(m; c=0.3)
    u = find_steady_states(m, p)[1]
    for k in (0.0, 0.7, 2.5)
        λs, V = field_eigen(u, m, p, k)
        M = field_matrix(u, m, p, k; directions=24)
        @test maximum(real, eigvals(M)) ≈ real(λs[1]) atol = 1e-7
        G, _ = Forca.characteristic(Forca.SheetCharacteristic(u, m, p), k, λs[1])
        @test norm(G * V[:, 1]) < 1e-7
    end
    fs = field_settings(m, p; k_max=4.0, n_k=9)
    @test real.(dispersion(u, m, p, fs)) ≈
        [real(field_eigen(u, m, p, k)[1][1]) for k in fs.ks] atol = 1e-8
    # without conduction delays the bulk mode does not see the dimension
    q = model_params(m; c=Inf)
    line = model("gap-ii-conductance")
    @test field_matrix(u, m, q, 0.0) ≈ field_matrix(u, line, q, 0.0)
    # conduction and discrete delays together
    d = sheet_model("delayed-neural-field")
    pd = model_params(d)
    ud = find_steady_states(d, pd)[1]
    C = Forca.SheetCharacteristic(ud, d, pd)
    λ = field_eigen(ud, d, pd, 1.0)[1][1]
    @test abs(det(Forca.characteristic(C, 1.0, λ)[1])) < 1e-8
end

@testset "exact onsets use the dimension of the field" begin
    onset(dim) = begin
        cfg = load_config(
            joinpath(NF, "params", "neural-field-shunting.toml");
            overrides=[
                "field.dimension=$dim", "etaE=0.4", "field.k_max=4.0", "field.n_k=30"
            ],
        )
        m, p, L, u = load_set(cfg, "onset")
        m,
        p,
        only(
            filter(
                o -> o.type == :turing_hopf,
                find_onsets(L, p, "etaE", u, (0.25, 0.5); n_steps=4),
            ),
        )
    end
    _, _, line = onset(1)
    m, p, sheet = onset(2)
    @test line.param ≈ 0.311884888 atol = 1e-8
    @test sheet.param ≈ 0.4544272712 atol = 1e-8
    # λ = iω solves the sheet's exact characteristic equation there
    C = Forca.SheetCharacteristic(sheet.state, m, Forca.set_param(p, "etaE", sheet.param))
    G, _ = Forca.characteristic(C, sheet.k, complex(0.0, sheet.ω))
    @test minimum(svdvals(G)) < 1e-8 * maximum(svdvals(G))
end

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

@testset "patterns on a sheet" begin
    g = SheetGrid(20.0, 24)
    k0 = 2π / g.L
    X = [(x, y) for y in g.axis.x for x in g.axis.x]
    # a plane wave along (3, 2) is found with its direction and power
    w = wave_directions(g, [cos(3k0 * x + 2k0 * y + 0.4) for (x, y) in X])
    best = w[argmax([q[3] for q in w])]
    @test best[1] ≈ 3k0 && best[2] ≈ 2k0 && best[3] ≈ 0.5 && sum(q[3] for q in w) ≈ 0.5
    m = sheet_model("gap-ii")
    ts = collect(0.0:0.25:60.0)
    fake(f; λ=0.0im) = Forca.SheetRun(
        m,
        (;
            t=ts,
            u=[
                hcat([Float32(0.5 + f(x, y, t)) for (x, y) in X], zeros(Float32, g.N))
                for t in ts
            ],
            retcode=:Success,
        ),
        (; t=ts),
        g,
        fill(0.5, n_variables(m)),
        3,
        3k0,
        λ,
        "random",
        0.0,
        nothing,
    )
    cl(f; kw...) = classify_dynamics(fake(f; kw...); window=50.0)
    @test cl((x, y, t) -> 0.0).label == "steady"
    b = cl((x, y, t) -> 0.1 * sin(0.7t))
    @test b.label == "hopf" && isapprox(b.omega, 0.7; rtol=0.03)
    s = cl((x, y, t) -> 0.1 * cos(3k0 * x))
    @test s.label == "turing" && s.k_dom ≈ 3k0 && s.stripes > 0.99
    h = cl((x, y, t) -> 0.1 * (cos(3k0 * x) + cos(3k0 * y)))
    @test h.label == "turing" && h.stripes < 0.01
    t = cl((x, y, t) -> 0.1 * cos(3k0 * x + 2k0 * y - 0.5t))
    @test t.label == "turing_hopf" && isapprox(t.omega, 0.5; rtol=0.03)
    # a wave as long as the sheet, when a shorter one was predicted
    @test occursin(
        "as large as the sheet", cl((x, y, t) -> 0.1 * cos(k0 * x - 0.5t)).detail
    )
    unstable = complex(0.02)
    # groups of eight pulses, then quiet: in step, or passing over the sheet as a wave
    burst(s) = 0.1 * (mod(s, 16) < 8 ? sin(π * s)^2 : 0.0)
    together = cl((x, y, t) -> burst(t) * (1 + 0.1 * cos(3k0 * x)); λ=unstable)
    @test together.label == "bursting" &&
        together.burst_period ≈ 16 &&
        together.burst_pulses == 8 &&
        together.sync > 0.9 &&
        together.burst_sync > 0.9
    apart = cl((x, y, t) -> burst(t + 16x / g.L); λ=unstable)
    @test apart.label == "bursting" &&
        apart.burst_period ≈ 16 &&
        apart.sync < 0.1 &&
        occursin("different places", apart.detail)
    # bursts everywhere at once, whose pulses reach different places at different times
    waves = cl(
        (x, y, t) -> 0.1 * (mod(t, 16) < 8) * (1 + sin(2π * t + 3k0 * x)) / 2; λ=unstable
    )
    @test waves.label == "bursting" &&
        waves.burst_sync > 0.8 &&
        waves.sync < 0.8 &&
        occursin("pass over it as waves", waves.detail)
    @test isnan(t.burst_period) && t.sync < 0.01 && b.sync ≈ 1
    # growth is read before the peak, even if the mode is smaller again later
    grown = fake((x, y, t) -> 0.0)
    amplitude = [t < 40 ? 1e-4 * exp(0.2t) : 1e-6 for t in ts]
    @test measured_growth(Forca.setproperties(grown, (; trace=(; t=ts, mode=amplitude)))) ≈
        0.2 rtol = 1e-6
    # from an unstable state: unfinished while the pattern still grows (or the noise
    # still dies away), finished once it has saturated or moves at constant size
    @test cl((x, y, t) -> 1e-3 * exp(0.02t) * cos(3k0 * x); λ=unstable).label ==
        "developing"
    @test cl((x, y, t) -> 0.1 * exp(-0.05t) * cos(9k0 * x); λ=unstable).label ==
        "developing"
    @test cl((x, y, t) -> 0.1 * cos(3k0 * x); λ=unstable).label == "turing"
    @test cl((x, y, t) -> 0.1 * cos(3k0 * x - 0.5t); λ=0.02 + 0.5im).label == "turing_hopf"
    @test cl((x, y, t) -> 0.1 * exp(-0.05t) * cos(3k0 * x); λ=complex(-0.05)).label !=
        "developing"
end

@testset "sets that stay static" begin
    g = SheetGrid(20.0, 24)
    X = [(x, y) for y in g.axis.x for x in g.axis.x]
    m, k, ts = sheet_model("gap-ii"), 3 * 2π / g.L, collect(0.0:0.25:60.0)
    run(f) = Forca.SheetRun(
        m,
        (;
            t=ts,
            u=[
                hcat([Float32(0.5 + f(x, y, t)) for (x, y) in X], zeros(Float32, g.N))
                for t in ts
            ],
            retcode=:Success,
        ),
        (; t=ts),
        g,
        fill(0.5, n_variables(m)),
        3,
        k,
        complex(0.1),
        "random",
        0.0,
        nothing,
    )
    outcome(f) = Forca.window_outcome(run(f), 50.0)[1]
    @test outcome((x, y, t) -> 0.1 * cos(k * x)) == "static"
    @test outcome((x, y, t) -> 0.1 * cos(k * x - 0.5t)) == "moves"
    @test outcome((x, y, t) -> 0.1 * sin(0.7t)) == "moves"
    @test outcome((x, y, t) -> 1e-3 * exp(0.1t) * cos(k * x)) == "unfinished"
    # grows too slowly for "developing", but is not at rest either
    @test outcome((x, y, t) -> 0.05 * exp(0.01t) * cos(k * x)) == "unfinished"
    # still at the unstable starting state
    @test outcome((x, y, t) -> 0.0) == "unfinished"
    @test outcome((x, y, t) -> 0.2) == "uniform"
    shape, size = pattern_change(
        run((x, y, t) -> 0.1 * exp(0.01t) * cos(k * x)); window=60.0
    )
    @test shape < 1e-5
    @test size ≈ 0.4 rtol = 0.01

    # the monitor keeps the last frames only and can end the run
    cfg = load_config(
        GAP_II;
        results_root=mktempdir(),
        overrides=[
            "model=gap-ii-conductance",
            "etaE=0.5",
            "etaI=0.5",
            "kappavI=0.4",
            "field.dimension=2",
            "field.k_max=4.0",
            "field.n_k=20",
            "sample.n=4",
            "simulate_field.n_x=16",
            "simulate_field.n_wavelengths=2",
            "simulate_field.directions=2",
        ],
    )
    looks = Float64[]
    look(res) = (push!(looks, res.sol.t[end]); length(looks) == 3)
    res = simulate_field(
        cfg["_model"],
        model_params(cfg),
        field_settings(cfg),
        merge(
            Forca.field_sim_settings(cfg),
            Dict{String,Any}("t_end" => 100.0, "save_every" => 0.5),
        );
        verbose=false,
        monitor=(; every=10.0, frames=5, stop=look),
    )
    @test looks ≈ [10, 20, 30] && res.trace.t[end] ≈ 30 && res.sol.t ≈ [0; 20:2:30]

    # sorts the turing sets of a search and saves the static ones; this one has no turing
    # mode
    root = cfg["_results_root"]
    file = joinpath(root, "neural-field", "sample", "sets_by_regime.toml")
    save_regime_sets(
        file, Dict("turing" => [Dict("etaE" => 0.5)], "static" => [Dict("etaE" => 9.0)])
    )
    checks = run_static(cfg)
    @test only(checks).outcome == "error"
    # an old list of static sets is replaced
    @test collect(keys(load_regime_sets(file))) == ["turing"]
    @test startswith(readlines(joinpath(dirname(file), "static.csv"))[2], "1,,error")
    set_field_dimension!(cfg["_model"], 1)
    @test_throws ErrorException run_static(cfg)
end

@testset "simulate, save and read back a sheet" begin
    # thesis kernels: the fastest mode has k > 0
    cfg = load_config(
        joinpath(NF, "params", "neural-field-shunting.toml");
        results_root=mktempdir(),
        overrides=[
            "field.dimension=2",
            "field.k_max=4.0",
            "field.n_k=20",
            "simulate_field.n_x=16",
            "simulate_field.t_end=20.0",
            "simulate_field.save_every=0.5",
            "simulate_field.perturb=eigenvector",
            "simulate_field.n_wavelengths=2",
            "simulate_field.directions=4",
        ],
    )
    res, summary = run_field_simulation(cfg)
    @test res isa SheetRun && res.g.n == 16 && res.sol.t[end] ≈ 20.0
    # kicked along the exact linear mode: grows as the dispersion relation says
    @test summary.growth_measured ≈ summary.lambda_re atol = 1e-6
    back = read_field_run(cfg, results_dir(cfg, "simulate_field"))
    @test back.sol.t ≈ res.sol.t && back.sol.u == res.sol.u && back.trace.t ≈ res.trace.t
    @test_throws ErrorException Forca.record_slot(res, "UEE")
end

@testset "one set at several values" begin
    params = GAP_II
    small = [
        "simulate_field.t_end=20",
        "simulate_field.save_every=1",
        "simulate_field.n_x=16",
        "simulate_field.domain_length=20",
        "c=inf",
    ]
    for dimension in (1, 2)
        dir = mktempdir()
        cfg = load_config(
            params;
            overrides=[
                "field.dimension=$dimension",
                "compare.vary=etaI",
                "compare.values=[-13,-14]",
                "compare.show=[RI]",
                small...,
            ],
            results_root=dir,
        )
        runs = run_compare(cfg)
        @test [r.value for r in runs] == [-13.0, -14.0] && all(r -> r.followed, runs)
        # the same grid for all, and the values really differ
        @test runs[1].res.g.L == runs[2].res.g.L == 20
        @test runs[1].res.u != runs[2].res.u
        file = only(
            joinpath(d, "compare.csv") for (d, _, fs) in walkdir(dir) if "compare.csv" in fs
        )
        @test startswith(readline(file), "etaI,label") &&
            endswith(readline(file), "RI_min,RI_max") &&
            countlines(file) == 3
    end
    config(overrides...; dir=mktempdir()) =
        load_config(params; overrides=[overrides..., small...], results_root=dir)
    # with a quantity shown first, the runs are still classified by a variable
    dir = mktempdir()
    runs = run_compare(
        config("compare.vary=etaI", "compare.values=[-13,-14]", "compare.show=[syncI]"; dir)
    )
    @test runs[1].res.model.record == [:RE, :syncI]
    @test all(r -> all(x -> 0 <= x <= 1, Forca.shown_range(r.res, 2)), runs)
    # c = Inf: no factor changes it
    @test_throws ErrorException run_compare(config("compare.vary=c"))
    @test_throws ErrorException run_compare(
        config("compare.vary=etaI,etaE", "compare.values=[1,2]")
    )
    @test_throws ErrorException run_compare(
        load_config(
            params; overrides=["compare.vary=nope", "compare.values=[1,2]", small...]
        ),
    )
    @test_throws ErrorException run_compare(
        load_config(
            params; overrides=["compare.vary=etaI", "compare.values=[1,1]", small...]
        ),
    )
end

@testset "several parameters, one at a time" begin
    params = GAP_II
    dir = mktempdir()
    cfg = load_config(
        params;
        results_root=dir,
        overrides=[
            "field.dimension=2",
            "compare.vary=etaI,etaE,c",
            "compare.factors=[1.1,1]",
            "compare.values_for.c=[5]",
            "simulate_field.t_end=5",
            "simulate_field.save_every=1",
            "simulate_field.n_x=16",
            "simulate_field.domain_length=20",
            "c=inf",
        ],
    )
    m, p = cfg["_model"], model_params(cfg)
    rows = run_compare(cfg)
    # two values each, the set's own one always among them
    @test [r.name for r in rows] == ["etaI", "etaI", "etaE", "etaE", "c", "c"]
    @test Set(r.value for r in rows if r.name == "etaI") ==
        Set([p.etaI, round(1.1 * p.etaI, sigdigits=6)])
    @test [r.value for r in rows if r.name == "c"] == [5.0, Inf]
    folder = only(d for (d, _, fs) in walkdir(dir) if "overview.csv" in fs)
    @test countlines(joinpath(folder, "overview.csv")) == 7
    @test all(
        isfile(joinpath(folder, name, "compare.csv")) for name in ("etaI", "etaE", "c")
    )
    # the run of the set itself is shared, and is what a run on its own gives
    fs, sc = Forca.field_settings(cfg), Forca.field_sim_settings(cfg)
    base = only(compare_field(m, p, fs, sc, "etaI", [p.etaI])).res
    again = compare_field(m, p, fs, sc, "etaE", [p.etaE, p.etaE + 1]; base)
    @test again[1].res === base && again[2].res !== base
    # the set's own value joins the list of a parameter, but not the values asked for
    # directly
    @test Forca.compared_values(
        Dict("values_for" => Dict("etaI" => [1, 2])), "etaI", 1.5
    ) == [1.0, 1.5, 2.0]
    @test Forca.compared_values(Dict("values" => [2, 1]), "etaI", 1.5) == [2.0, 1.0]
    names = Forca.compared_parameters(m, p, "all")
    @test "etaI" in names && !("c" in names)
end

@testset "starting values of a field simulation" begin
    for dimension in (1, 2), start in ("A=0,K=3", Dict("A" => 0, "K" => 3.0))
        cfg = load_config(
            GAP_II;
            overrides=[
                "model=$SLOW_MODEL", "field.dimension=$dimension", "c=inf", "field.k_max=4"
            ],
        )
        m, p = cfg["_model"], model_params(cfg)
        sc = merge(
            Forca.field_sim_settings(cfg),
            Dict{String,Any}(
                "t_end" => 1.0,
                "save_every" => 1.0,
                "n_x" => 16,
                "domain_length" => 20.0,
                "perturb" => "random",
                "amplitude" => 0.01,
                "start" => start,
            ),
        )
        append!(m.record, [:K, :A])
        res = simulate_field(m, p, field_settings(cfg), sc; verbose=false)
        first_frame(name) =
            if res isa SheetRun
                res.sol.u[1][:, findfirst(==(name), m.record)]
            else
                res.sol.u[1][((variable_index(m, name) - 1) * 16 + 1):(variable_index(m, name) * 16)]
            end
        @test all(==(0), first_frame(:A))
        @test all(x -> 2.8 < x < 3.2, first_frame(:K)) && !allequal(first_frame(:K))
        # not named: the steady state
        @test all(x -> isapprox(x, res.u[1]; rtol=0.06), first_frame(:RE))
    end
    m = model(SLOW_MODEL)
    u = find_steady_states(m, model_params(m))[1]
    @test Forca.starting_state(m, u, "") === u
    for bad in ("B=0", "A", "A=x", "K=0")
        @test_throws ErrorException Forca.starting_state(m, u, bad)
    end
end

@testset "a front: the middle starts in another steady state" begin
    params = GAP_II
    for dimension in (1, 2)
        cfg = load_config(params; overrides=["field.dimension=$dimension", "field.k_max=4"])
        use_bank_entry!(cfg, "front")
        m, p, fs = cfg["_model"], model_params(cfg), field_settings(cfg)
        states = find_steady_states(m, p)
        @test length(states) == 3
        base = merge(
            Forca.field_sim_settings(cfg),
            Dict{String,Any}(
                "t_end" => 1.0,
                "save_every" => 1.0,
                "n_x" => 32,
                "domain_length" => 40.0,
                "perturb" => "none",
                "which_state" => 1,
            ),
        )
        run(settings...) = simulate_field(
            m, p, fs, merge(base, Dict{String,Any}(settings...)); verbose=false
        )
        res = run("patch_state" => 3, "patch_width" => 0.5)
        N = res isa SheetRun ? res.g.N : 32
        RE = res isa SheetRun ? res.sol.u[1][:, 1] : res.sol.u[1][1:N]
        inside = count(x -> isapprox(x, states[3][1]; rtol=1e-4), RE)
        @test inside + count(x -> isapprox(x, states[1][1]; rtol=1e-4), RE) == N
        @test isapprox(inside / N, dimension == 1 ? 0.5 : π / 16; atol=0.05)
        @test run("patch_state" => "highest", "patch_width" => 0.5).sol.u[1] == res.sol.u[1]
        # the state of the rest
        @test_throws ErrorException run("patch_state" => 1)
        @test_throws ErrorException run("patch_state" => 4)
        @test_throws ErrorException run("patch_state" => 3, "patch_width" => 1.5)
    end
end

@testset "absorbing edges" begin
    params = GAP_II
    for dimension in (1, 2)
        cfg = load_config(
            params; overrides=["field.dimension=$dimension", "field.k_max=4", "c=inf"]
        )
        use_bank_entry!(cfg, "front")
        m, p, fs = cfg["_model"],
        set_param(model_params(cfg), "c", Inf),
        field_settings(cfg)
        u = find_steady_states(m, p)[1]
        L, N = dimension == 1 ? (30.0, 120) : (16.0, 32)
        base = merge(
            Forca.field_sim_settings(cfg),
            Dict{String,Any}(
                "t_end" => 4.0,
                "save_every" => 1.0,
                "n_x" => N,
                "domain_length" => L,
                "perturb" => "none",
            ),
        )
        run(settings...) = simulate_field(
            m,
            p,
            fs,
            merge(base, Dict{String,Any}("boundary" => "absorbing", settings...));
            state=u,
            verbose=false,
        )
        e = Forca.absorbing_edges(
            u, m, p, Dict("boundary" => "absorbing"), L, N; dims=dimension
        )
        @test isapprox(e.width, 5 * p.sigmaIE; atol=L / N)
        @test length(e.inside) == N^dimension &&
            all(==(1), e.keep[e.inside]) &&
            all(iszero, e.pull[e.inside])
        @test minimum(e.keep) < 1e-12
        # the uniform steady state is still one, strips included
        G = if dimension == 1
            Forca.RingGrid(Forca.enlarged(e, L, N)...)
        else
            Forca.SheetGrid(Forca.enlarged(e, L, N)...)
        end
        F = dimension == 1 ? field_rhs(m, p, G; edges=e) : sheet_rhs(m, p, G; edges=e)
        y = Forca.homogeneous_field_state(F, u)
        @test maximum(abs, F(zero(y), y, nothing, 0.0)) < 1e-8
        # every kind of start; only the domain is returned
        for perturb in ("random", "eigenvector", "cos")
            res = run("perturb" => perturb)
            @test string(res.sol.retcode) == "Success" && res.g.L == L
            @test length(res.sol.u[end]) ==
                (dimension == 1 ? N * n_variables(m) : N^2 * length(m.record))
        end
        @test_throws ErrorException run("boundary" => "open")
        @test_throws ErrorException run("edge_width" => -1.0)
        dimension == 2 && continue
        # a pulse leaves on the right: it comes back on a ring, and not on a line, which
        # agrees with a ring 4 times as long
        function pulse(L_total, n_total, x0, edges)
            H = Forca.RingGrid(L_total, n_total)
            f, x = field_rhs(m, p, H; edges), H.x .- x0
            z = Forca.homogeneous_field_state(f, u)
            z[1:n_total] .+= 0.05 .* exp.(-(x .- 0.9L) .^ 2)
            sol = Forca.ODE.solve(
                Forca.ODE.ODEProblem(f, z, (0.0, 20.0)),
                Forca.ODE.Tsit5();
                abstol=1e-9,
                reltol=1e-7,
                saveat=1.0,
            )
            first_point = findfirst(>=(-1e-9), x)
            return reduce(
                hcat, [s[first_point:(first_point + N - 1)] .- u[1] for s in sol.u]
            )
        end
        endless = pulse(4L, 4N, 1.5L, nothing)
        error_of(X) = maximum(abs, (X .- endless)[1:(N ÷ 2), :])
        @test error_of(pulse(G.L, G.N, e.width, e)) <
            0.05 * error_of(pulse(L, N, 0.0, nothing))
    end
end

@testset "synchrony and phase of a population" begin
    params = GAP_II
    shown = ["RI", "syncI", "phaseI"]
    for dimension in (1, 2)
        cfg = load_config(
            params; overrides=["field.dimension=$dimension", "c=inf", "field.k_max=4"]
        )
        m, p = cfg["_model"], model_params(cfg)
        sc = merge(
            Forca.field_sim_settings(cfg),
            Dict{String,Any}(
                "t_end" => 2.0,
                "save_every" => 1.0,
                "n_x" => 16,
                "domain_length" => 20.0,
                "perturb" => "random",
                "amplitude" => 0.1,
                "show" => shown,
            ),
        )
        options = Forca.field_plot_options!(m, sc)
        append!(m.record, setdiff([:VI], m.record))
        res = simulate_field(m, p, field_settings(cfg), sc; verbose=false)
        values(r, name) =
            if r isa SheetRun
                Float64.(r.sol.u[end][:, Forca.record_slot(r, name)])
            else
                collect(Forca._grid_field(r, r.sol.u[end], Forca.field_index(m, name)))
            end
        W = π * p.tauI .* values(res, :RI) .+ im .* values(res, :VI)
        Z = (1 .- conj.(W)) ./ (1 .+ conj.(W))
        @test values(res, :syncI) ≈ abs.(Z) rtol = 1e-5
        @test cis.(values(res, :phaseI)) ≈ cis.(angle.(Z)) rtol = 1e-5
        dir = mktempdir()
        Forca.save_field_run(res, dir; options...)
        back = read_field_run(cfg, dir)
        @test values(back, :syncI) ≈ values(res, :syncI) rtol = 1e-5
        @test values(back, :phaseI) ≈ values(res, :phaseI) rtol = 1e-5
    end
    m = model("gap-ii")
    @test Forca.shown_variables(m, "syncE,RE") == [:syncE, :RE]
    @test_throws ErrorException Forca.shown_variables(m, "syncX")
    @test Forca.find_quantity(m, :phaseE).cyclic &&
        Forca.find_quantity(m, :syncE).range == (0.0, 1.0)
    @test_throws ErrorException Forca.field_index(m, :syncE)      # not recorded
    wrong(section) = @test_throws ErrorException load_model(tmp_model(FOLD_MODEL * section))
    ok = load_model(tmp_model(FOLD_MODEL * "\nquantities:\n  twice: 2*x\n"))
    @test Forca.quantity_function(ok, ok.quantities[1])([1.5], [0.0]) == 3.0
    wrong("\nquantities:\n  x: 2*x\n")
    wrong("\nquantities:\n  twice: 2*nothere\n")
    wrong("\nquantities:\n  twice:\n    value: 2*x\n    rnge: [0, 1]\n")
    wrong("\nquantities:\n  twice:\n    value: 2*x\n    range: [1, 0]\n")
end

@testset "stripes on a sheet" begin
    m = set_field_dimension!(load_model(tmp_model("""
    name: sheet
    parameters:
      beta: 1.0
      h: 0.5
      A: -8.0
      sigma: 1.0
    variables:
      u: [-3.0, 3.0]
    equations:
      u: -u + A*Psi
    field:
      inputs:
        Psi:
          source: 1/(1 + exp(-beta*(u - h)))
          kernel: wizard_hat
          scale: sigma
    record: [u]
    """)), 2)
    p = model_params(m; beta=3.0)
    L = field_level(m, field_settings(m, p; k_max=6.0, n_k=60))
    o = only(filter(o -> o.type == :turing, find_onsets(L, p, "beta", [0.0], (0.2, 3.0))))
    br = follow_pattern(
        m,
        p,
        "beta",
        o.param,
        o.k,
        o.state,
        (0.2, 1.2o.param);
        unstable_above=o.unstable_above,
        scale=0.1o.param,
    )
    q = br.points[end]
    H, pv = size(q.U, 1) - 1, Forca.set_param(p, "beta", q.param)
    u = q.U[[1:(H + 1); H:-1:2], 1]
    N = 2H
    modes = [j < H ? j : j - N for j in 0:(N - 1)]
    F = [cis(2π * a * x / N) for x in 0:(N - 1), a in modes]
    # convolution of something with wavenumbers k(modes + shift) across the stripes and qy
    # along them, as a plain sum
    conv(shift, qy) =
        F * (
            sheet_transfer.(:wizard_hat, 1.0, Inf, hypot.(o.k .* (modes .+ shift), qy)) .*
            F'
        ) ./ N
    f = 1 ./ (1 .+ exp.(-pv.beta .* (u .- pv.h)))
    @test maximum(abs, -u .+ pv.A .* real.(conv(0, 0.0) * f)) < 1e-8
    # growth rates on the whole wavelength, one problem for each wavenumber
    slope = pv.beta .* f .* (1 .- f)
    growth(shift, qy) =
        sort(real.(eigvals(-I + pv.A .* conv(shift, qy) .* transpose(slope))), rev=true)
    sliding = growth(0, 0.0)
    deleteat!(sliding, argmin(abs.(sliding)))
    worst = maximum(
        [
            sliding[1];
            [growth(s, j * o.k / 6)[1] for s in (0, 0.5) for j in 0:7 if (s, j) != (0, 0)]
        ],
    )
    @test stripe_growth(m, pv, o.k, q.U) ≈ worst atol = 1e-6
    # with delays: "stripes" without any contrast grow like the exact modes of the uniform
    # state
    cfg = load_config(
        joinpath(NF, "params", "neural-field-turing.toml"); overrides=["field.dimension=2"]
    )
    use_bank_entry!(cfg, "stripes")
    w, pw = cfg["_model"], model_params(cfg)
    field_dimension(w) == 2 || set_field_dimension!(w, 2)
    uw = find_steady_states(w, pw)[end]
    blocks = Forca._stripe_blocks(w, without_delays(w, pw), 0.4, repeat(uw', 5))
    exact = field_eigen(uw, w, pw, 0.19)[1][1]
    @test real(exact) > 0 && abs(imag(exact)) < 1e-9
    @test blocks(1, 0.19; delays=pw) ≈ real(exact) atol = 1e-6
    @test blocks(1, 0.19) > 1.01real(exact)                 # and faster without
    # conduction speeds are the only thing without_delays changes
    g = sheet_model("gap-ii")
    pg = model_params(g; c=0.7)
    @test without_delays(g, pg) == merge(pg, (; c=Inf))
end

@testset "automatic grid" begin
    m = model("gap-ii")
    p = model_params(m; sigmaEE=2.0, sigmaIE=4.0, sigmaEI=1.0, sigmaII=0.5)
    fs, quiet = Forca.FieldSettings([0.0, 0.25, 0.5, 5.0]), [-1.0, 1.0, -1.0, -1.0]
    points(k, L; growth=quiet, p=p) = Forca.automatic_ring_points(m, p, fs, growth, k, L)
    # three points across the shortest kernel, within 24 to 96 per wavelength
    @test points(2π / 10, 100.0) == 600
    @test points(0.25, 100.0) == Forca.next_even(96 * 100 * 0.25 / 2π)
    @test points(2π / 1.0, 100.0) == 2400
    @test points(
        0.25, 100.0; p=model_params(m; sigmaEE=2.0, sigmaIE=4.0, sigmaEI=1.0, sigmaII=0.01)
    ) == Forca.next_even(96 * 100 * 0.25 / 2π)
    @test points(0.0, 1.0) == 64
    # every growing wavenumber, up to the end of the dispersion relation
    @test Forca.unstable_points(fs, quiet, π) == 0.5
    @test Forca.unstable_points(fs, ones(4), π) == 5.0
    @test Forca.unstable_points(fs, -ones(4), π) == 0.0
    # a sheet: 16 per wavelength, between 48 and 192
    @test Forca.automatic_sheet_points(fs, quiet, 2π / 10, 60.0) == 96
    @test Forca.automatic_sheet_points(fs, quiet, 0.0, 60.0) == 48
    @test (@test_logs (:warn, r"about 320 points") Forca.automatic_sheet_points(
        fs, quiet, 2π / 10, 200.0
    )) == 192
    line = Forca.describe_grid("ring", m, p, Dict{String,Any}(), 100.0, 600, 2π / 25)
    @test occursin("600 points on a ring of length 100", line) &&
        occursin("chosen automatically", line)
    @test occursin("150 points per wavelength, 3 per shortest kernel scale", line)
    @test occursin(
        "64 × 64 points on a sheet of side 100, spacing 1.56 (set by n_x)",
        Forca.describe_grid("sheet", m, p, Dict{String,Any}("n_x" => 64), 100.0, 64, 0.0),
    )
    # n_x wins over the automatic grid; a coarse one gives a warning
    q = model_params(m)
    u, f = find_steady_states(m, q)[1], field_settings(m, q; k_max=5.0, n_k=40)
    sc = Dict{String,Any}("k" => 1.0)
    _, N, _ = Forca.choose_ring(u, m, q, f, sc)
    @test (@test_logs Forca.choose_ring(
        u, m, q, f, merge(sc, Dict("n_x" => N ÷ 2 + N ÷ 2 % 2))
    ))[2] == N ÷ 2 + N ÷ 2 % 2
    @test (@test_logs (:warn, r"automatic grid") Forca.choose_ring(
        u, m, q, f, merge(sc, Dict("n_x" => 16))
    ))[2] == 16
end

@testset "random starts: smooth, and independent for each variable" begin
    rough, smooth = (
        Forca.random_shape(Forca.Random.MersenneTwister(1), (256,), 100.0, len) for
        len in (0.0, 10.0)
    )
    next(v) = sum(v .* circshift(v, 1)) / sum(abs2, v)
    @test abs(next(rough)) < 0.3 && next(smooth) > 0.99
    @test sum(abs2, smooth) / 256 ≈ 1
    @test size(
        Forca.random_shape(Forca.Random.MersenneTwister(1), (16, 16), 100.0, 10.0)
    ) == (256,)
    @test_throws ErrorException Forca.noise_length(Dict("noise_length" => -1))
    params = GAP_II
    for dimension in (1, 2)
        cfg = load_config(params; overrides=["field.dimension=$dimension", "field.k_max=4"])
        use_bank_entry!(cfg, "stripes")
        m, p, fs = cfg["_model"], model_params(cfg), field_settings(cfg)
        base = merge(
            Forca.field_sim_settings(cfg),
            Dict{String,Any}(
                "t_end" => 1.0,
                "save_every" => 1.0,
                "n_x" => 32,
                "domain_length" => 40.0,
                "perturb" => "random",
                "amplitude" => 0.02,
            ),
        )
        # how far R_E and R_I start from the steady state, as a share of it
        function moved(settings...)
            res = simulate_field(
                m, p, fs, merge(base, Dict{String,Any}(settings...)); verbose=false
            )
            return if res isa SheetRun
                eachcol(res.sol.u[1][:, 1:2] ./ res.sol.u[1][1:1, 1:2])
            else
                [
                    res.sol.u[1][((i - 1) * 32 + 1):(i * 32)] ./
                    res.sol.u[1][(i - 1) * 32 + 1] for i in (1, 3)
                ]
            end
        end
        E, I = moved()
        @test E ≈ I
        E, I = moved("independent_noise" => true)
        @test !isapprox(E, I; rtol=1e-3)
    end
end
