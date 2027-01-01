# Growth rates of a 2D field with conduction delays (src/stability/field_2d.jl)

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
