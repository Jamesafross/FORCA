# modes below a faster one (modes.jl), and steady branches that look alike

# A ring of u alone, or with an oscillator (a, b) of its own at every point that does not
# touch u and grows at rate `g`
function hidden_ring(; g=nothing, delay=false, dimension=1, speed="")
    extra = if isnothing(g)
        ("", "")
    else
        (
            "  a: [-1.0, 1.0]\n  b: [-1.0, 1.0]\n",
            "  a: $g*a - 2*b - a*(a^2 + b^2)\n  b: 2*a + $g*b - b*(a^2 + b^2)\n",
        )
    end
    return load_model(
        tmp_model("""
name: hidden-ring
parameters: {beta: 0.5, h: 1.5, A: -8.0, sigma: 1.0, tau: 0.5, c: 4.0}
variables:
  u: [-3.0, 3.0]
$(extra[1])equations:
  u: -$(delay ? "u(t - tau)" : "u") + A*Psi
$(extra[2])field:
  dimension: $dimension
  inputs:
    Psi: {source: 1/(1 + exp(-beta*(u - h))), kernel: wizard_hat, scale: sigma$speed}
record: [u]
""")
    )
end

function onsets_of(m; range=(0.2, 1.5), n_k=60)
    p = model_params(m)
    L = field_level(m, field_settings(m, p; k_max=6.0, n_k))
    return find_onsets(L, p, "beta", zeros(n_variables(m)), range; n_steps=20)
end

@testset "a mode below a faster one" begin
    for kw in ((;), (; delay=true), (; dimension=2), (; dimension=2, speed=", speed: c"))
        alone = only(
            filter(o -> o.type == :turing, onsets_of(hidden_ring(; kw...); n_k=30))
        )
        for g in (1.0, 0.2)
            found = onsets_of(hidden_ring(; g, kw...); n_k=30)
            o = only(found)
            @test o.type == :turing
            @test o.param ≈ alone.param atol = 1e-7
            @test o.k ≈ alone.k atol = 1e-4
            # the oscillation, the same at every k, grows there
            @test o.others == [:local]
        end
    end

    m = hidden_ring(; g=1.0)
    p = model_params(m; beta=1.4)
    L = field_level(m, field_settings(m, p; k_max=6.0, n_k=60))
    @test sort([md.type for md in unstable_modes(L, zeros(3), p)]) == [:local, :turing]
    @test regime(L, p).label == "local+turing"
    # the same onset as a curve in two parameters, with and without the oscillator
    curve(model) = begin
        q = model_params(model; beta=0.5)
        l = field_level(model, field_settings(model, q; k_max=6.0, n_k=60))
        map = two_parameter_curves(
            l,
            q,
            zeros(n_variables(model)),
            ("beta", "A"),
            (0.2, 1.5),
            (-10.0, -6.0);
            patterns=false,
        )
        only(filter(c -> c.type == :turing, map.curves))
    end
    c1, c2 = curve(hidden_ring()), curve(m)
    at(c, A) = begin
        i = findfirst(
            i -> (c.points[i].p[2] - A) * (c.points[i + 1].p[2] - A) <= 0,
            1:length(c.points),
        )
        (a, b) = c.points[i].p, c.points[i + 1].p
        a[1] + (A - a[2]) / (b[2] - a[2]) * (b[1] - a[1])
    end
    for A in (-9.5, -9.0, -8.0)
        @test at(c1, A) ≈ at(c2, A) atol = 1e-3
    end

    # without space: two modes that start to grow one after the other, and a third type
    m = load_model(tmp_model("""
           name: three
           parameters: {mu: -0.5}
           variables:
             x: [-2.0, 2.0]
             y: [-2.0, 2.0]
             a: [-1.0, 1.0]
             b: [-1.0, 1.0]
           equations:
             x: mu*x - x^3
             y: (mu - 0.3)*y - y^3
             a: a - 2*b - a*(a^2 + b^2)
             b: 2*a + b - b*(a^2 + b^2)
           record: [x, a]
           """))
    p = model_params(m)
    os = find_onsets(mass_level(m), p, "mu", zeros(4), (-0.8, 0.8))
    @test [o.type for o in os] == [:real, :real]
    @test [o.param for o in os] ≈ [0.0, 0.3] atol = 1e-9
end

@testset "following modes over k" begin
    ks = collect(range(0, 3; length=31))
    types(f) = sort([
        md.type for md in unstable_modes(
            ks,
            [Forca._upper_half(ComplexF64.(f(k))) for k in ks];
            at=k -> Forca._upper_half(ComplexF64.(f(k))),
        )
    ])
    hill(k, k0) = 1 - 2 * (k - k0)^2
    # curves that cross are not taken for one that turns: the lower one has no peak there
    @test types(k -> [0.5k - 0.2, 1.0 - 0.7k]) == [:real, :short_wave]
    # a peak wholly below another curve
    @test types(k -> [2 - 1.5k / 3 + im, 2 - 1.5k / 3 - im, 0.5hill(k, 1.5)]) ==
        [:hopf, :turing]
    # two real modes that become a pair (at k = 1.5) make no peak there
    pair(k) = 1.0 - 0.2k .+ [1, -1] .* sqrt(complex(0.3 * (1.5 - k)))
    @test types(pair) == [:real]
    # a bulk oscillation that grows faster with k until it becomes two real modes, one of
    # which has the peak of a pattern
    split(k) = 0.2 + 0.1k - 0.3max(k - 1, 0)^2 .+ [1, -1] .* sqrt(complex(0.4 * (k - 0.5)))
    @test types(split) == [:hopf, :turing]
end

@testset "steady branches that look alike" begin
    settings = ContinuationSettings(; n_seeds=5, periodic_orbits=false, max_steps=400)
    n_branches(m, prange) =
        length(Forca.equilibrium_branches(m, model_params(m), "mu", prange; settings))
    # y = -1, 0, 1, whatever is recorded
    for record in ("[x]", "[x, y]")
        m = load_model(tmp_model("""
           name: alike
           parameters: {mu: 0.5}
           variables:
             x: [-2.0, 2.0]
             y: [-2.0, 2.0]
           equations:
             x: mu - x
             y: y - y^3
           record: $record
           """))
        @test n_branches(m, (0.0, 1.0)) == 3
    end
    # three small states close together
    m = load_model(tmp_model("""
           name: close
           parameters: {mu: 0.5}
           variables:
             x: [-0.02, 0.03]
           equations:
             x: -x*(x - 0.004)*(x - 0.008)*10000 + 0*mu
           record: [x]
           """))
    @test n_branches(m, (0.0, 1.0)) == 3
    # one branch stays one: through a fold, and a pitchfork seeded at the bifurcation itself
    @test n_branches(load_model(tmp_model(FOLD_MODEL)), (-1.0, 2.0)) == 1
    @test n_branches(model("pitchfork"), (-0.8, 0.8)) <= 3
end
