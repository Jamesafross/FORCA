# A field in 1D against its dispersion relation (src/simulation)

# The ring simulation must linearise to exactly field_matrix at each mode.
@testset "field simulation matches the dispersion relation" begin
    for name in ("gap-ii-conductance", SLOW_MODEL), c in (1.0, Inf)
        m = model(name)
        p = model_params(m; c)
        u = find_steady_states(m, p)[1]
        L, N, j = 4 * 2π / 1.5, 32, 4
        g = RingGrid(L, N)
        F = field_rhs(m, p, g)
        y = Forca.homogeneous_field_state(F, u)
        du = zeros(length(y))
        F(du, y, nothing, 0.0)
        @test maximum(abs, du) < 1e-8
        λ, v = leading_mode(field_matrix(u, m, p, 2π * j / L))
        h = 1e-6
        yp = Forca.add_field_mode!(copy(y), F, v, j, h)
        dup = zeros(length(y))
        F(dup, yp, nothing, 0.0)
        target = Forca.add_field_mode!(zeros(length(y)), F, λ .* v, j, 1.0)
        @test maximum(abs, (dup .- du) ./ h .- target) < 1e-4 * (1 + maximum(abs, target))
    end
end
