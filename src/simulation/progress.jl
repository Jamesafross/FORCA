# progress.jl
# The progress bar of a long simulation or GIF: how far it is and how long is
# left. In a terminal the bar is one line that is redrawn; anywhere else (a log
# file, the app) a line is printed now and then instead.

mutable struct ProgressBar
    what::String                                # what is counted, e.g. "t ="
    total::Float64
    io::IO
    terminal::Bool
    shown::Bool
    wait::Float64                               # seconds from one update to the next
    started::Float64
    updated::Float64
    position::Float64
    marks::Vector{Tuple{Float64,Float64}}       # (time, position) at each update
end

function ProgressBar(
    what, total; shown=true, io=stdout, terminal=io isa Base.TTY, wait=terminal ? 0.5 : 20.0
)
    now = time()
    return ProgressBar(what, total, io, terminal, shown, wait, now, now, 0.0, [(now, 0.0)])
end

"""
    with_progress(f, what, total; shown = true, io = stdout, terminal, wait)

Run `f(bar)`, which calls `advance!(bar, position)` as it goes from 0 to
`total`, and show a progress bar with the time elapsed and the time left.
Anything that ends within the first `wait` seconds (0.5 in a terminal, 20
elsewhere) shows nothing. When `f` ends, also by an error, the bar is
replaced by a line saying how far it came and how long it took.
"""
function with_progress(f, what, total; options...)
    bar = ProgressBar(what, total; options...)
    try
        return f(bar)
    finally
        finish!(bar)
    end
end

"Tell a progress bar how far the work is; it is redrawn when an update is due."
function advance!(bar::ProgressBar, position)
    bar.shown || return nothing
    bar.position = position
    now = time()
    now - bar.updated >= bar.wait || return nothing
    bar.updated = now
    push!(bar.marks, (now, position))
    line = progress_line(bar, now)
    bar.terminal ? print(bar.io, "\r\e[K", line) : println(bar.io, line)
    flush(bar.io)
    return nothing
end

function finish!(bar::ProgressBar)
    length(bar.marks) > 1 || return nothing             # nothing was shown
    bar.terminal && print(bar.io, "\r\e[K")
    println(bar.io, position_text(bar), ", took ", _hms(time() - bar.started))
    flush(bar.io)
    return nothing
end

fraction(bar::ProgressBar) = bar.total > 0 ? clamp(bar.position / bar.total, 0.0, 1.0) : 1.0

function position_text(bar::ProgressBar)
    @sprintf(
        "  %s %.4g of %.4g (%d%%)",
        bar.what,
        bar.position,
        bar.total,
        floor(Int, 100 * fraction(bar))
    )
end

# Seconds left at the speed of the last third of the run so far: a simulation
# slows down once a pattern has formed. `nothing` if it did not move at all.
function seconds_left(bar::ProgressBar, now)
    i = findlast(m -> m[1] <= now - (now - bar.started) / 3, bar.marks)
    (then, position) = bar.marks[something(i, 1)]
    bar.position > position || return nothing
    left = (bar.total - bar.position) * (now - then) / (bar.position - position)
    return left < 1e9 ? left : nothing
end

function progress_line(bar::ProgressBar, now)
    left = seconds_left(bar, now)
    text = position_text(bar)
    times =
        _hms(now - bar.started) *
        " elapsed" *
        (isnothing(left) ? "" : ", ~" * _hms(left) * " left")
    bar.terminal || return text * ", " * times
    # a line longer than the terminal would wrap, and could not be redrawn
    columns = displaysize(bar.io)[2] - 1
    width = min(30, columns - length(text) - length(times) - 5)
    width < 5 && return first(text * ", " * times, columns)
    filled = floor(Int, width * fraction(bar))
    return text * " [" * "="^filled * " "^(width - filled) * "] " * times
end

# A callback for the ODE solvers that moves the bar after every step. It never
# triggers, so the solution is the same as without it.
function progress_callback(bar::ProgressBar, t_start=0.0)
    return ODE.DiscreteCallback(
        (u, t, integrator) -> (advance!(bar, t - t_start); false),
        identity;
        save_positions=(false, false),
    )
end
