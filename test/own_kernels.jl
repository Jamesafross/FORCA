# Kernels that a model file gives as a formula (src/models/own_kernels.jl)

# One input with the kernel `formula`; `extra` are more parameters
function own_kernel_model(formula; weight="", extra="", top="")
    return """
    name: own
    parameters:
      A: 2.0
      h: 0.2
      sigma: 1.3
      c: 0.7
    $extra
    variables:
      u: [-3.0, 3.0]
    equations:
      u: -u + A*Psi
    field:
    $top
      kernels:
        mine:
          formula: $formula
    $weight
      inputs:
        Psi:
          source: 1/(1 + exp(-4*(u - h)))
          kernel: mine
          scale: sigma
          speed: c
    """
end
load_own(formula; kw...) = load_model(tmp_model(own_kernel_model(formula; kw...)))
# the kernel of the only input
own(m, p=model_params(m)) = Forca.input_kernel(m.inputs[1], p)

# Ŵ(k, λ) on a line (d = 1) or a sheet
function sheet_or_line(K, d, σ, c, k, λ)
    d == 2 && return sheet_symbol(K, σ, c, k, λ)[1]
    return Forca.evaluate_transfer(kernel_transfer(K, σ, c, k), λ)
end

const AS_FORMULA = (
    exponential=("exp(-r/scale)/(2*scale)", "exp(-r/scale)/(2*pi*scale^2)"),
    wizard_hat=(
        "(r/scale - 1)*exp(-r/scale)/scale",
        "2*(r/(2*scale) - 1)*exp(-r/scale)/(2*pi*scale^2)",
    ),
    gaussian=(
        "exp(-r^2/(2*scale^2))/(scale*sqrt(2*pi))", "exp(-r^2/(2*scale^2))/(2*pi*scale^2)"
    ),
)

@testset "a built-in kernel written as a formula is the same" begin
    for (kind, formulas) in pairs(AS_FORMULA), d in 1:2
        m = set_field_dimension!(load_own(formulas[d]), d)
        K = own(m)
        @test K.shape.error < 1e-11
        @test K.weight ≈ kernel_weight(kind) atol = 1e-12
        kind == :gaussian || @test length(K.shape.b) == (kind == :exponential ? 1 : 2)
        transfer = d == 1 ? kernel_transfer : sheet_transfer
        for k in (0.0, 0.3, 1.1, 4.0)
            @test transfer(K, 1.3, Inf, k) ≈ transfer(kind, 1.3, Inf, k) atol = 1e-10
            kind == :gaussian && continue
            for λ in (0.1 + 0.4im, -0.2 + 2.0im)
                mine, theirs = if d == 1
                    Forca.evaluate_transfer.(transfer.((K, kind), 1.3, 0.7, k), λ)
                else
                    @test all(
                        isapprox.(
                            sheet_symbol(K, 1.3, 0.7, k, λ),
                            sheet_symbol(kind, 1.3, 0.7, k, λ);
                            atol=1e-10,
                        ),
                    )
                    Forca.evaluate_transfer.(
                        transfer.((K, kind), 1.3, 0.7, k; directions=12), λ
                    )
                end
                @test mine ≈ theirs atol = 1e-9
            end
        end
    end
end

@testset "kernels without a built-in twin, against their integrals" begin
    λ, σ, c = 0.15 + 0.8im, 1.3, 0.7
    extra = "  a: 0.4\n  wide: 2.1"
    for formula in (
            "exp(-r^2/(2*scale^2))",                          # with delays, too
            "exp(-r/scale) - a*exp(-r/wide)",                 # two lengths
            "exp(-a*r/scale)*(a*sin(r/scale) + cos(r/scale))",
            "exp(-(r - wide)^2)",                             # largest at a distance
        ),
        d in 1:2

        m = set_field_dimension!(load_own(formula; extra), d)
        p = model_params(m)
        K, w = own(m),
        r -> m.formulas[:mine].value(r, σ, [p[n] for n in m.formulas[:mine].uses])
        # the trapezium rule with a fine step
        h = 0.002
        rs = h .* (0:round(Int, 120 / h))
        function transform(k, λ)
            part(r) =
                w(r) *
                exp(-λ * r / c) *
                (d == 1 ? 2cos(k * r) : 2π * r * Forca.bessel_j0(k * r))
            return h * (sum(part, rs) - part(0.0) / 2) +
                   (d == 2 ? h^2 / 12 * 2π * w(0.0) : 0.0)
        end
        for k in (0.0, 1.7)
            W = transform(k, λ)
            atol = 2e-6 * abs(K.amplitude)
            @test sheet_or_line(K, d, σ, c, k, λ) ≈ W atol = atol
        end
        @test K.weight ≈ transform(0.0, 0.0) atol = 2e-6 * abs(K.amplitude)
    end
end

@testset "a kernel with a corner" begin
    m = load_own("max(0, 1 - r/scale)/scale")
    K = own(m)
    # without delays the formula is integrated: the transform of a triangle
    for k in (0.5, 3.0, 40.0)
        q = 1.3k
        @test kernel_transfer(K, 1.3, Inf, k) ≈ 2 * (1 - cos(q)) / q^2 atol = 1e-4
    end
    @test_throws "not smooth enough" kernel_transfer(K, 1.3, 0.7, 1.0)
    @test_throws "not smooth enough" field_matrix([0.0], m, model_params(m), 1.0)
    @test field_matrix([0.0], m, model_params(m; c=Inf), 1.0) isa Matrix
end

@testset "the weight of a kernel given as a formula" begin
    # as it is: ∫w = 2 (scale - a wide), and the point model follows its parameters
    extra = "  a: 0.4\n  wide: 2.1"
    m = load_own("exp(-r/scale) - a*exp(-r/wide)"; extra)
    for (a, σ) in ((0.4, 1.3), (0.1, 1.3), (0.1, 0.8))
        p = model_params(m; a, sigma=σ)
        @test p.weight_Psi ≈ 2 * (σ - a * 2.1) atol = 1e-12
        # one parameter changed and the hidden weight left as it was
        stale = Forca.set_param(model_params(m; sigma=σ), :a, a)
        u = [0.3]
        s = 1 / (1 + exp(-4 * 0.1))
        @test m.rhs_oop(u, stale) ≈ [-0.3 + 2 * p.weight_Psi * s]
        @test m.jac_oop(u, stale) ≈ [-1 + 2 * p.weight_Psi * 4s * (1 - s);;]
        # at k = 0 the field is the point model
        @test field_matrix(u, m, Forca.set_param(stale, :c, Inf), 0.0) ≈ m.jac_oop(u, stale)
    end
    # scaled to a weight, on a line and on a sheet
    scaled = load_own("exp(-r/scale) - a*exp(-r/wide)"; extra, weight="      weight: 1.5")
    for d in 1:2
        set_field_dimension!(scaled, d)
        p = model_params(scaled; a=0.1)
        @test p.weight_Psi == 1.5
        @test sheet_or_line(own(scaled, p), d, 1.3, Inf, 0.0, 0.0) ≈ 1.5
    end
    @test_throws "cannot be scaled" load_own(
        AS_FORMULA.wizard_hat[1]; weight="      weight: 1.0"
    )
end

@testset "a kernel of one's own in the whole field model" begin
    text = read(joinpath(NF, "models", "gap-ii.yaml"), String)
    mine = replace(
        text,
        "kernel: exponential" => "kernel: mine",
        "\n  inputs: " => "\n  kernels:\n    mine: exp(-r/scale)/(2*scale)\n  inputs: ",
    )
    a, b = load_model(tmp_model(text)), load_model(tmp_model(mine))
    @test all(i -> i.kernel == :mine, b.inputs)
    p = model_params(a)
    q = model_params(b)
    @test values(q) == values(p) || all(isapprox.(values(q), values(p); atol=1e-12))
    states = find_steady_states(a, p)
    rightmost(m, p, u, k) = maximum(real, field_eigen(u, m, p, k)[1])
    for u in states, k in (0.0, 0.4, 1.5)
        @test rightmost(b, q, u, k) ≈ rightmost(a, p, u, k) atol = 1e-8
    end
    # a run on a ring
    g = Forca.RingGrid(20.0, 32)
    u = first(states)
    runs = map(((a, p), (b, q))) do (m, p)
        F = Forca.field_rhs(m, p, g)
        y = Forca.homogeneous_field_state(F, u)
        y[1:32] .+= 0.3 .* cos.(2π .* g.x ./ 20)
        sol = Forca.ODE.solve(
            Forca.ODE.ODEProblem(F, y, (0.0, 5.0)),
            Forca.ODE.Tsit5();
            reltol=1e-9,
            abstol=1e-11,
        )
        return sol.u[end][1:(32 * n_variables(m))]
    end
    @test runs[1] ≈ runs[2] rtol = 1e-7
    # back to a built-in kernel and to one's own again
    @test all(i -> isnothing(i.formula), set_kernel!(b, "gaussian").inputs)
    @test b.inputs[2].kernel == :gaussian
    set_kernel!(b, "mine"; input="PsiEI")
    @test [isnothing(i.formula) for i in b.inputs] == [true, false, true, true]
    @test_throws "from the model file: mine" set_kernel!(b, "yours")
end

@testset "limit cycles with conduction delays and a kernel of one's own" begin
    # the equations of states that are the same everywhere, and how they change with a
    # parameter of the kernel (dual numbers in the solver of cycles)
    extra = "  a: 0.4\n  wide: 2.1"
    m = load_own("exp(-r/scale)/(2*scale)*(1 + a*r/scale)"; extra)
    p, u = model_params(m), [0.3]
    bulk = Forca.bulk_model(m, p)
    x = Forca._bulk_state(m, p, u)
    @test bulk.rhs_oop(x, p)[2:end] ≈ zeros(length(x) - 1) atol = 1e-12
    @test bulk.rhs_oop(x, p)[1] ≈ m.rhs_oop(u, p)[1]
    f(name, v) = bulk.rhs_iip(similar(x, typeof(v)), x, Forca.set_param(p, name, v))
    slope(name, v; h=1e-5) = (f(name, v + h) .- f(name, v - h)) ./ 2h
    for name in (:sigma, :c)
        v = getproperty(p, name)
        @test Forca.ForwardDiff.derivative(v -> f(name, v), v) ≈ slope(name, v) atol = 1e-7
    end
    @test_throws "changes the shape" Forca.ForwardDiff.derivative(v -> f(:a, v), 0.4)
end

@testset "a sheet with a kernel of one's own" begin
    a = set_field_dimension!(load_own(AS_FORMULA.exponential[2]), 2)
    b = set_kernel!(
        set_field_dimension!(load_own(AS_FORMULA.exponential[2]), 2), "exponential"
    )
    p = model_params(a; A=3.0)
    u = first(find_steady_states(b, p))
    for k in (0.0, 0.7, 2.0)
        @test field_eigen(u, a, p, k)[1][1] ≈ field_eigen(u, b, p, k)[1][1] atol = 1e-8
    end
    g = Forca.SheetGrid(12.0, 16)
    runs = map((a, b)) do m
        F = sheet_rhs(m, p, g)
        y = Forca.homogeneous_field_state(F, u)
        y[1:(g.N)] .+= [
            0.4cos(2π * x / 12) * cos(4π * z / 12) for x in g.axis.x for z in g.axis.x
        ]
        S = Forca.SheetStepper(F, y; reltol=1e-8, abstol=1e-10, delays=:history)
        Forca.step_to!(S, 4.0)
        return S.y[1:(g.N)]
    end
    @test runs[1] ≈ runs[2] rtol = 1e-6
    # the waves of a simulation are those of the built-in kernels
    F = sheet_rhs(a, p, g)
    y = Forca.homogeneous_field_state(F, u)
    @test_throws "need delays = :history" Forca.SheetStepper(F, y)
    @test_throws "need delays = :history" F(similar(y), y, nothing, 0.0)
    method(sc; monitored=false) = Forca.delay_method(a, p, sc; monitored)
    @test method(Dict(); monitored=true) == "history"
    @test method(Dict("perturb" => "eigenvector")) == "history"
    @test_throws "built-in kernels" method(Dict("delays" => "waves"))
end

@testset "mistakes in a kernel formula" begin
    gaussian = "exp(-r^2)"
    @test_throws "Unknown name 'width'" load_own("exp(-r/width)")
    @test_throws "does not fall to zero" load_own("1/(1 + r^2)")
    @test_throws "not finite" load_own("1/r*exp(-r)")
    @test_throws "parameter r too" load_own(gaussian; extra="  r: 1.0")
    @test_throws "must be a number other than 0" load_own(
        gaussian; weight="      weight: 0"
    )
    @test_throws "Unknown setting(s)" load_own(gaussian; weight="      wieght: 1")
    @test_throws "built-in kernel" load_model(
        tmp_model(replace(own_kernel_model(gaussian), "mine" => "local"))
    )
    @test_throws "needs a scale above 0" model_params(load_own(gaussian); sigma=0.0)
    # E and I models refuse negative values, also when a parameter makes them
    top = "  nonnegative_kernels: true"
    m = load_own("exp(-r) - a*exp(-r/2)"; top, extra="  a: 0.0")
    @test_throws "is negative at some distances" model_params(m; a=0.2)
end

@testset "the example with a kernel of its own" begin
    m = model("own-kernel")
    p = model_params(m; theta=0.9)
    # ∫w = 4b/(1 + b²)
    @test p.weight_psi ≈ 4 * 0.3 / 1.09
    # Ŵ without delays, from the two complex exponentials that the kernel is the sum of
    K = own(m, p)
    exact(k) =
        real(sum(z -> (1 - 0.3im * z) * (0.3 - z * im) / ((0.3 - z * im)^2 + k^2), (1, -1)))
    for k in (0.0, 0.9, 2.5)
        @test kernel_transfer(K, 1.0, Inf, k) ≈ exact(k) atol = 1e-10
    end
    @test length(K.shape.b) == 2
end
