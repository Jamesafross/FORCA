# Second half of the `forca` command (see bin/forca): does the work.
#   julia --project=cli -t auto scripts/forca.jl <file written by forca_args.jl>
using Forca
using Forca: CLI

result = nothing
const RUN = CLI.load_run(ARGS[1])
rm(ARGS[1]; force=true)
Forca.load_plots_when_needed()

RUN.replayed && println("Redrawing the last simulation")
try
    global result = Forca.main(CLI.main_args(RUN); results_root=RUN.results)
catch e
    (RUN.debug || !(e isa ErrorException)) && rethrow()
    hint = occursin("arameter", e.msg) ? CLI.setting_hint(RUN) : ""
    println(stderr, "forca: ", CLI.forca_message(e.msg), hint)
    exit(1)
end
Forca.can_redraw(result) && CLI.remember!(RUN)
