# The parameter values of a model: a named tuple whose names are not part of its type

@testset "parameter values" begin
    p = ParameterValues([:a, :values, :line], [1.0, 2.0, 3.0])
    @test (p.a, p.values, p.line) == (1.0, 2.0, 3.0) == Tuple(p)
    @test p[2] == p[:values] == 2.0 && length(p) == 3
    @test keys(p) == propertynames(p) == (:a, :values, :line) &&
        values(p) == [1.0, 2.0, 3.0]
    @test haskey(p, :a) && !haskey(p, :b)
    @test NamedTuple(p) == (a=1.0, values=2.0, line=3.0)
    @test_throws "no parameter 'b'. There are: a, values, line" p.b
    @test_throws "no parameter 'b'" merge(p, (; b=1.0))

    # changes are made to a copy
    q = merge(p, (; line=Inf, a=5))
    @test Tuple(q) == (5.0, 2.0, Inf) && Tuple(p) == (1.0, 2.0, 3.0)
    values(p)[1] = 7.0
    @test p.a == 1.0
    same = Forca.set_param(q, "a", 1.0)
    @test same != p && Forca.set_param(same, :line, 3.0) == p
    @test hash(Forca.set_param(same, :line, 3.0)) == hash(p)
    @test isequal(merge(p, (; a=NaN)), merge(p, (; a=NaN)))

    # the dual numbers of ForwardDiff go through
    slope(x) = (r=Forca.set_param(p, :a, x); r.a^2 * r.values)
    @test Forca.ForwardDiff.derivative(slope, 3.0) == 12.0
end

@testset "models with other names have parameters of the same type" begin
    fold = load_model(tmp_model(FOLD_MODEL))
    hopf = model("hopf")
    @test typeof(model_params(fold)) == typeof(model_params(hopf))
    @test typeof(Forca.param_lens(fold, "mu")) ==
        typeof(Forca.param_lens(hopf, last(user_parameters(hopf))))
end
