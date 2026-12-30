# Single entry point for every make command:
#   julia --project=cli -t auto scripts/run.jl <command> [mode] [params.toml] [key=value ...]
#   julia --project=cli scripts/run.jl help
# The cli environment has Forca (this folder) and Plots, so figures are drawn.
using Forca
Forca.load_plots_when_needed()
Forca.main(ARGS)
