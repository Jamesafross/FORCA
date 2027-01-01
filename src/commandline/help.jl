# help.jl
# The text of forca --help and forca COMMAND --help.

const EXAMPLES = """
Examples:
  forca use neural-field-turing           use this parameter file from now on
  forca check                             its steady states
  forca continue morris-lecar             another parameter file, just this once
  forca explore --n 2000                  sample parameter space
  forca explore --2d --static             the same on a sheet, and simulate which Turing sets stay static
  forca sim turing:1 --2d --gif           simulate the first Turing set found, on a sheet
  forca replot --t-plot 500               redraw that run, last 500 time units
  forca compare turing:1 --vary etaI --values 0,0.4,0.8 --gif   the same set at three values, side by side
  forca compare turing:1 --vary etaI,etaE,c --2d --gif           several parameters, one at a time: a GIF for each
  forca continue all turing:1 --vary etaE   every bifurcation named, and all branches from them in one diagram
  forca continue wave turing_hopf:1 --vary etaE   the travelling wave and its speed
  forca onset turing:1 --vary etaI        the exact bifurcation next to it
  forca continue two-par turing:1 --vary etaE,sigmaIE --both   two parameters: a shaded map of what is stable, 1D and 2D
  forca bank add stripes turing:1         keep it under a name (then: forca sim bank:stripes)"""

"`forca help`: every command."
function print_help(io=stdout)
    println(
        io,
        "forca <command> [mode] [set] [parameter file] [name=value …] [--option value …]\n",
    )
    println(
        io,
        "  ",
        rpad("use [FILE]", 13),
        "choose the parameter file for the next commands; alone: show it",
    )
    for (cmd, (summary, _, modes)) in COMMANDS
        println(
            io,
            "  ",
            rpad(cmd, 13),
            summary,
            length(modes) > 1 ? ": " * join(first.(modes), " | ") : "",
        )
    end
    println(io, "\n  setup, app-setup, app, test, docs   as make setup, make app, …\n")
    println(io, EXAMPLES)
    return println(io, "\n`forca <command> --help` lists the options of a command.")
end

"`forca <command> --help`: its modes and options."
function print_help(cmd::AbstractString, mode=nothing; io=stdout)
    cmd = new_command(cmd)
    mode = isnothing(mode) ? mode : new_mode(cmd, mode)
    if haskey(SHORTCUTS, cmd)
        cmd, mode = SHORTCUTS[cmd], cmd
    end
    if cmd == "use"
        println(
            io,
            "forca use [FILE]\n\nRemember FILE (a path, or the name of a file that comes with Forca) as the\nparameter file of the next commands. Without FILE: show it and list the names.",
        )
        return nothing
    end
    spec = command_spec(cmd)
    isnothing(spec) && return print_help(io)
    summary, default, modes = spec
    several = length(modes) > 1
    takes_set = any(m -> !isempty(last(m).set), modes)
    println(
        io,
        "forca ",
        cmd,
        several ? " [mode]" : "",
        takes_set ? " [set]" : "",
        " [parameter file] [name=value …] [--option value …]\n\n",
        summary,
    )
    if several
        println(io, "\nModes:")
        for (md, s) in modes
            println(io, "  ", rpad(md * (md == default ? " (default)" : ""), 24), s.summary)
        end
    end
    takes_set && println(
        io,
        "\nSet: turing:1 (label:number, from `forca explore`) or bank:NAME (from `forca bank`)",
    )
    println(io, "\nname=value changes a model parameter for this run, e.g. b=2.5")
    settings = known_settings()
    shown = isnothing(mode) ? modes : filter(m -> first(m) == mode, modes)
    # every stage has the same options
    if cmd == "pipeline"
        shown = shown[1:1]
    end
    for (md, s) in shown
        isempty(s.sections) && continue
        println(io, "\nOptions", several && cmd != "pipeline" ? " of $cmd $md" : "", ":")
        seen = Set{String}()
        "field" in s.sections &&
            md != "replot" &&
            println(io, "  --2d, --1d              the field on a sheet, or on a line")
        # the mode's own section in full; the names of the rest
        own, others = first(s.sections), s.sections[2:end]
        for x in get(settings, own, Setting[])
            push!(seen, x.name)
            x.name in ("set", "from", "import") && continue       # given as turing:1
            own == "bank" && md != "add" && !(x.name in ("file", "shared")) && continue
            md == "replot" && !("$own.$(x.name)" in PLOT_ONLY) && continue
            println(
                io,
                "  ",
                rstrip(
                    rpad(option_name(x.name), 24) *
                    (isempty(x.value) ? "" : "[$(x.value)] ") *
                    forca_message(x.comment),
                ),
            )
        end
        md == "replot" && (
            println(
                io,
                "  and the options the run was made with, unless it was the last one",
            );
            continue
        )
        rest = String[]
        for section in others, x in get(settings, section, Setting[])
            if !(x.name in seen)
                push!(seen, x.name)
                push!(rest, option_name(x.name))
            end
        end
        isempty(rest) || println(io, "  also: ", join(rest, " "))
    end
    println(io, "\nEvery command:")
    println(
        io,
        "  -p, --params FILE       parameter file for this run (default: the one of `forca use`)",
    )
    println(io, "  -m, --model NAME        another model")
    println(io, "  -o, --results FOLDER    where to save results")
    println(io, "  --threads N             Julia threads (default: all)")
    println(io, "  --section.key value     any other setting of the parameter file")
    println(io, "  --debug                 full error messages")
    return println(
        io,
        "\nAn on/off option is --gif or --no-gif; a list is a,b. [value]: the one in params/default.toml,\nwhich documents every setting; your own parameter file may have another.",
    )
end
