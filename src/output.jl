# output.jl
# What every command saves its results with: CSV files and figures.

"""
    write_csv(path, header, rows)

Write a CSV file: `header` are the names of the columns, and each of `rows` holds one value
for every column. Numbers are written in full; [`sig`](@ref) shortens them.
"""
function write_csv(path::AbstractString, header, rows)
    open(path, "w") do io
        println(io, join(header, ","))
        return foreach(row -> println(io, join(row, ",")), rows)
    end
    return path
end

"The number `x` as text with `n` significant digits."
sig(x, n) = @sprintf("%.*g", n, x)

"A text that may contain commas, for one cell of a CSV file."
quoted(text) = "\"" * replace(text, "\"" => "'") * "\""

# Plotting is provided by the Plots extension (ext/ForcaPlotsExt/).
const PLOTTER = Ref{Any}(nothing)

"""
    load_plots_when_needed()

Have the first figure load Plots, instead of `using Plots` at the start: a
command that draws nothing never waits for it, and one that does only waits
once its results are computed. Used by the command line (make and forca).
"""
function load_plots_when_needed()
    PLOTTER[] = function (kind, data, path)
        # draw without a display
        ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")
        # stays so if Plots is not installed: results are still written as CSV
        PLOTTER[] = nothing
        # the extension sets PLOTTER, and later figures call it directly
        Core.eval(Main, :(using Plots))
        return Base.invokelatest(PLOTTER[], kind, data, path)
    end
    return nothing
end

"""
    save_plot(kind, data, path)

Draw a figure of `kind` (e.g. `:diagram`, `:timeseries`) and save it to `path`,
if Plots.jl is loaded; otherwise do nothing. Returns the path, or `nothing` if
nothing was drawn (a drawing error is a warning: the results are saved anyway).
"""
function save_plot(kind, data, path::AbstractString)
    f = PLOTTER[]
    isnothing(f) && return nothing
    try
        # invokelatest: Plots may have been loaded since the command started
        # (load_plots_when_needed)
        Base.invokelatest(f, kind, data, path)
        return path
    catch err
        @warn "Could not draw $kind" exception = err
        return nothing
    end
end
