# API reference: models, continuation and exploration

Neural fields are in [their own reference](api_field.md), and so are [delays and PDEs](api_space.md).

```@autodocs
Modules = [Forca]
Order = [:module, :type, :function, :constant]
Pages = ["src/Forca.jl", "src/old_names.jl", "src/commandline/commands.jl", "src/models/config.jl", "src/models/settings_file.jl", "src/models/yaml_files.jl", "src/continuation/continuation.jl", "src/continuation/cycles.jl", "src/continuation/cycle_search.jl", "src/continuation/diagram.jl", "src/stability/events.jl", "src/models/model.jl", "src/models/parameters.jl", "src/models/expressions.jl", "src/models/model_file.jl", "src/models/compile.jl", "src/models/inputs.jl", "src/explore/pipeline.jl", "src/continuation/results.jl", "src/explore/onset_map.jl", "src/explore/sensitivity.jl", "src/explore/sample.jl", "src/explore/sweep.jl", "src/output.jl", "src/simulation/simulate.jl", "src/stability/steady_states.jl"]
```

## The forca command

```@autodocs
Modules = [Forca.CLI]
Order = [:module, :type, :function, :constant]
```
