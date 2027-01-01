# The built-in kernels in 1D and 2D (src/models/kernels.jl)

@testset "kernels" begin
    for kind in (:exponential, :wizard_hat), k in (0.0, 0.7, 2.0)
        tf = kernel_transfer(kind, 1.3, 0.5, k)
        A, b, c = realize(tf...)
        for λ in (0.3 + 0.2im, -0.1 + 1.5im)
            @test dot(c, (λ * I - A) \ b) ≈ Forca.evaluate_transfer(tf, λ)
        end
        # no delays: the number equals the delayed transfer at λ = 0
        @test kernel_transfer(kind, 1.3, Inf, k) ≈ Forca.evaluate_transfer(tf, 0.0)
    end
    @test kernel_weight(:exponential) == 1.0 && kernel_weight(:wizard_hat) == 0.0
end

@testset "kernels against their integrals" begin
    # Ŵ(k, λ) = 2 ∫₀^∞ w(x) e^{-λx/c} cos(kx) dx, by Simpson's rule
    function integral(f, b; n=20000)
        h = b / n
        weight(i) =
            if i in (0, n)
                1
            elseif isodd(i)
                4
            else
                2
            end
        return h / 3 * sum(weight(i) * f(i * h) for i in 0:n)
    end
    w(kind, x, σ) =
        if kind == :exponential
            exp(-x / σ) / 2σ
        else
            (x / σ - 1) * exp(-x / σ) / σ
        end
    for kind in (:exponential, :wizard_hat),
        (σ, c, k, λ) in ((1.3, 0.5, 0.9, 0.1 + 0.4im), (0.7, 2.0, 3.0, 0.2 - 1.0im))

        exact = 2integral(x -> w(kind, x, σ) * exp(-λ * x / c) * cos(k * x), 45σ)
        @test Forca.evaluate_transfer(kernel_transfer(kind, σ, c, k), λ) ≈ exact atol = 1e-9
    end
end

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

@testset "field.dimension" begin
    cfg = load_config(GAP_II; overrides=["field.dimension=2"])
    @test field_dimension(cfg["_model"]) == 2
    @test_throws ErrorException set_field_dimension!(cfg["_model"], 3)
    @test_throws ErrorException load_config(
        GAP_II; overrides=["model=fold", "field.dimension=2"]
    )
end
