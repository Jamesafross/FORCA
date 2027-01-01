# Kernels, delays and the dispersion relation of a neural field on a sheet
# (field.dimension = 2)

# J₀ from its integral
bessel_j0(x) = sum(cos(x * sin((i - 0.5) * π / 200)) for i in 1:200) / 200

@testset "kernels on a sheet" begin
    # ∫ w(r) e^{-λr/c} J₀(kr) 2πr dr by brute force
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
