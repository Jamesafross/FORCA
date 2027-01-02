# Models and settings in YAML, in one file or two (src/models/yaml_files.jl and
# settings_file.jl)

# a file with this text in a folder of its own, next to those in `others`
function tmp_file(name, text; others...)
    dir = mktempdir()
    for (other, content) in others
        write(joinpath(dir, "$other.yaml"), content)
    end
    write(joinpath(dir, name), text)
    return joinpath(dir, name)
end

const FOLD_WITH_SETTINGS = """
$FOLD_MODEL
continuation:
  param1: mu
  range1: [-1.0, 1.0]
  param2: nu
  range2: [0, 1.5]
  dsmax: 1e-2
simulate:
  t_end: 50
sample:
  n: 10
  ranges:
    mu: [0.0, 1.0]
    nu: [0.0, 2.0]
"""

@testset "what Forca writes in YAML, it reads back" begin
    data = Dict{String,Any}(
        "model" => "/a folder/it's-a.model.yaml",
        "texts" => Dict{String,Any}(
            "words" => ["true", "no", "Off", "y", "null", "~", ""],
            "numbers" => ["1", "1e5", "-2", "+3", ".5", "0x1F", "2026-12-30", "1:30"],
            "marks" =>
                ["a: b", "a #b", "- a", "[a]", "{a}", "*a", "&a", "%", "@a", "'a'"],
            "odd" => " a \"quoted\" \\ back\nnew line\ttab, ω √ – end ",
            "plain" => "two words",
        ),
        "values" => Dict{String,Any}(
            "small" => 1.0e-9,
            "large" => 1.0e22,
            "exact" => 0.1 + 0.2,
            "whole" => 3.0,
            "integer" => 3,
            "yes" => true,
            "limits" => [-Inf, Inf],
            "pairs" => [[1.0, 2.0], [3.0, 4.0]],
            "none" => Any[],
            "nothing in it" => Dict{String,Any}(),
        ),
        "y" => Dict{String,Any}("n" => 1, "on" => 2, "2d-set" => 3, "a.b" => 4),
        "runs" => Any[
            Dict{String,Any}("k" => 1.5, "peaks" => [1, 2], "more" => Dict("a" => 1)),
            Dict{String,Any}("end_state" => "static"),
        ],
    )
    for ending in (".yaml", ".toml")
        file = Forca.write_data(tempname() * ending, data; header="# a comment\n")
        again = Forca.read_data(file)
        @test again == data
        # a whole number stays what it was: 3.0 or 3
        @test again["values"]["whole"] isa Float64 && again["values"]["integer"] isa Int
        @test again["values"]["limits"] isa Vector{Float64}
    end
    # one setting on a line, without braces
    lines = readlines(
        Forca.write_data(tempname(), Dict("a" => Dict("b" => [1, 2], "c" => "d")))
    )
    @test filter(!isempty, lines) == ["a:", "  b: [1, 2]", "  c: d"]
end

@testset "numbers and words as people type them" begin
    file = tmp_file(
        "a.yaml", "a:\n  b: [1e-3, 1E3, .5, 5., 1]\n  c: inf\n  d: -inf\n  e: no\n"
    )
    a = Forca.read_data(file)["a"]
    @test a["b"] == [1e-3, 1e3, 0.5, 5.0, 1]
    @test a["c"] == Inf && a["d"] == -Inf && a["e"] == "no"
end

@testset "a model and its settings in one file" begin
    file = tmp_file("my-fold.yaml", FOLD_WITH_SETTINGS)
    cfg = load_config(file; overrides=["mu=0.25"], results_root=mktempdir())
    @test cfg["_model"].file == file && model_params(cfg).mu == 0.25
    @test cfg["continuation"]["range1"] == [-1.0, 1.0] &&
        cfg["continuation"]["dsmax"] == 0.01
    @test cfg["simulate"]["t_end"] == 50
    # the settings are no part of the model, and a model needs none
    @test NamedTuple(load_model(file).defaults) == (; mu=1.0)
    @test isempty(load_config(tmp_model(FOLD_MODEL))["parameters"])
    # what is saved with the results gives the same run, also after the model file has changed
    dir = results_dir(cfg, "test")
    @test basename(dirname(dir)) == "my-fold__mu=0.25"
    write(file, replace(FOLD_WITH_SETTINGS, "dsmax: 1e-2" => "ds: 1.0"))
    again = load_config(joinpath(dir, "params_used.yaml"))
    @test model_params(again) == model_params(cfg)
    @test again["continuation"] == cfg["continuation"]
    # `field` and `space` hold both: here the grid is the model's, max_patterns a setting
    cfg = load_config(model_file("rabbits-foxes-space"))
    @test cfg["space"] == Dict("max_patterns" => 0)
    @test cfg["_model"].space.points == 60
end

@testset "a second study of a model" begin
    study(text) = tmp_file("slow.settings.yaml", text; fold=FOLD_WITH_SETTINGS)
    cfg = load_config(
        study("model: fold\nparameters:\n  mu: 0.2\ncontinuation:\n  dsmax: 0.5\n")
    )
    @test basename(cfg["_source"]) == "slow.settings.yaml" && model_params(cfg).mu == 0.2
    c = cfg["continuation"]
    @test c["dsmax"] == 0.5 && c["range1"] == [-1.0, 1.0] && cfg["simulate"]["t_end"] == 50
    # the command line comes before both
    file = study("model: fold\nsimulate:\n  t_end: 60\n")
    @test load_config(file)["simulate"]["t_end"] == 60
    @test load_config(file; overrides=["simulate.t_end=70"])["simulate"]["t_end"] == 70
    # null takes a setting out; ranges are replaced as a whole
    cfg = load_config(
        study(
            "model: fold\ncontinuation:\n  param2: null\nsample:\n  ranges:\n    mu: [0, 9]\n",
        ),
    )
    @test !haskey(cfg["continuation"], "param2")
    @test cfg["sample"]["ranges"] == Dict("mu" => [0, 9]) && cfg["sample"]["n"] == 10
    # the range of one parameter is no range for another
    c = load_config(study("model: fold\ncontinuation:\n  param1: nu\n"))["continuation"]
    @test c["param1"] == "nu" && !haskey(c, "range1") && c["range2"] == [0, 1.5]
    # no settings from the model file
    cfg = load_config(study("model: fold\nuse_model_settings: false\n"))
    @test !haskey(cfg, "continuation") && !haskey(cfg, "use_model_settings")
    # a file of Forca 0.1 holds everything itself
    file = tmp_file("old.toml", "model = \"fold.yaml\"\n"; fold=FOLD_WITH_SETTINGS)
    @test !haskey(load_config(file), "continuation")
    # another model from the command line
    @test load_config(
        study("model: gone\nsimulate:\n  t_end: 5\n"); overrides=["model=hopf"]
    )["_model"].name == "hopf"
end

@testset "mistakes in a file are errors that say what to do" begin
    wrong(text) = load_config(tmp_file("x.settings.yaml", text; fold=FOLD_WITH_SETTINGS))
    @test_throws "Did you mean simulate" wrong("model: fold\nsimulat:\n  t_end: 1\n")
    @test_throws "belongs in the model file" wrong("model: fold\nvariables:\n  x: [0, 1]\n")
    @test_throws "is a section" wrong("model: fold\nsimulate: 5\n")
    @test_throws "no line `model: NAME`" wrong("simulate:\n  t_end: 1\n")
    @test_throws "no line `model: NAME`" wrong("")
    @test_throws "Model 'gone' not found" wrong("model: gone\n")
    @test_throws "twice" wrong("model: fold\nsimulate:\n  t_end: 1\n  t_end: 2\n")
    @test_throws "not valid YAML" wrong("model: fold\nsimulate:\n\tt_end: 1\n")
    # a TOML line in a YAML file
    @test_throws "is a section" wrong("model: fold\nsimulate:\n  t_end = 1\n")
    @test_throws "unknown section" load_config(tmp_model(FOLD_MODEL * "simulat:\n  a: 1\n"))
    @test_throws "take out its line" load_config(tmp_model(FOLD_MODEL * "model: fold\n"))
    @test_throws "twice" load_model(tmp_model(FOLD_MODEL * "parameters:\n  mu: 2.0\n"))
end

@testset "the examples" begin
    for (name, file) in Forca.CLI.param_files()
        cfg = load_config(file)
        names = Forca.user_parameters(cfg["_model"])
        c = get(cfg, "continuation", Dict())
        @test all(
            Symbol(c[k]) in names for k in ("param1", "param2", "vary") if haskey(c, k)
        )
        # no TOML is left in them
        @test !occursin(r"^\s*(#\s*)?\[\w+\]|^\s*\w+ = "m, read(file, String))
    end
    # the neuron that starts to fire at rate zero: the rest as in morris-lecar.yaml
    a, b = load_config.(settings_file.(("morris-lecar", "morris-lecar-class1")))
    @test !haskey(b["continuation"], "param2") && b["simulate"] == a["simulate"]
end
