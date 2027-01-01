# First half of the `forca` command (see bin/forca):
#   julia --compile=min scripts/forca_args.jl <file> <command> [mode] [set] [options]
# Answers help, `forca use` and typing mistakes itself, in under half a second.
# For anything else it writes the parsed command to <file>, for scripts/forca.jl.
include(joinpath(@__DIR__, "..", "src", "commandline", "cli.jl"))

function forca_args(file, args)
    if isempty(args) || args[1] in ("help", "-h", "--help")
        length(args) > 1 ? CLI.print_help(args[2], get(args, 3, nothing)) : CLI.print_help()
    elseif any(in(("-h", "--help")), args)
        CLI.print_help(args[1], args[2] in ("-h", "--help") ? nothing : args[2])
    elseif args[1] == "use"
        CLI.use(args[2:end])
    else
        CLI.save_run(file, CLI.parse_args(args))
    end
end

try
    forca_args(ARGS[1], ARGS[2:end])
catch e
    e isa Base.IOError && e.code == Base.UV_EPIPE && exit(0)    # forca help | head
    e isa CLI.UsageError || rethrow()
    println(stderr, "forca: ", e.msg)
    exit(1)
end
