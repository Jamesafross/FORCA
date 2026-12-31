# simulate_sheet.jl
# Time simulation of a neural field on a sheet: a square, periodic in both
# directions, or with absorbing edges (edges.jl)
# (`make sim MODE=field` with `field.dimension = 2`).
#
# Same method as the ring (simulate_field.jl). The basis is the product of
# the ring's real Fourier basis in x and in y; Ŵ depends only on |k|, so each
# coefficient of an input obeys its own small linear system. Transforms are
# fast Fourier transforms (sheet_transforms.jl), and time is stepped by the
# method in sheet_steps.jl. A delayed kernel is realised by the
# wave cascades of sheet_transfer (kernels.jl):
#   (σ/c) ż₁ = -(1 + aq) z₁ + ŝ,   (σ/c) ż₂ = -(1 + aq) z₂ + z₁, …
# for four waves a that are fitted to the exact kernel (FITTED_WAVES), or for plane waves
# in a given number of directions, a = i cos θ.
#
# Only the record variables are kept, as Float32, and only the last frames of
# the run; the spatial mean, the range and the size of the target
# mode are kept for the whole run.

"""
    SheetGrid(L, n)

Periodic square of side `L` with `n` × `n` points (`n` even). `axis` is the
[`RingGrid`](@ref) of one side, `N = n²`, and `k[i]` is the wavenumber |k| of
Fourier coefficient `i` (x index runs fastest).

    SheetGrid((Lx, Ly), (nx, ny))

A periodic rectangle, for [`sheet_rhs`](@ref) and [`SheetStepper`](@ref) in scripts, for
example with more points across stripes than along them. `L`, `n` and `axis` are then those
of the x side; `forca sim` uses squares only.
"""
struct SheetGrid
    L::Float64
    n::Int
    N::Int
    axis::RingGrid
    k::Vector{Float64}
    transforms::SheetTransforms
end

SheetGrid(L, n; fields=1) = SheetGrid((L, L), (n, n); fields)
function SheetGrid((Lx, Ly)::Tuple, (nx, ny)::Tuple; fields=1)
    x, y = RingGrid(Lx, nx), RingGrid(Ly, ny)
    return SheetGrid(
        x.L,
        nx,
        nx * ny,
        x,
        [hypot(kx, ky) for ky in y.kcol for kx in x.kcol],
        SheetTransforms(nx, ny; fields),
    )
end

# one delayed or undelayed input on the sheet
struct InputOnSheet
    stages::Int                       # 0: no delay
    W::Vector{Float64}                # Ŵ of each coefficient (no delay)
    rate::Float64                     # c/σ
    q::Vector{Float64}                # σ|k| of each coefficient
    waves::Vector{ComplexF64}         # exponent a of each wave (kernel_waves)
    # stage × wave: ψ̂ is the real part of the weighted sum, times
    weights::Matrix{ComplexF64}
    exact::Vector{Float64}            # this factor for each coefficient (static_correction)
    offset::Int                       # where its states start
end

n_input_states(inp::InputOnSheet) = 2 * inp.stages * length(inp.waves)

"""
    SheetRHS

Right-hand side `(dy, y, _, t)` of a neural field on a sheet, built by
[`sheet_rhs`](@ref). State: every variable on the grid (`N` values each),
then the delay states of each input, `N` Fourier coefficients at a time, in
the order of [`sheet_transfer`](@ref).
"""
struct SheetRHS{P}
    model::Model
    p::P
    g::SheetGrid
    inputs::Vector{InputOnSheet}
    D::Vector{Float64}
    len::Int
    directions::Int
    source::Matrix{Float64}           # N × inputs: on the grid
    source_hat::Matrix{Float64}       #             Fourier coefficients
    psi::Matrix{Float64}
    psi_hat::Matrix{Float64}
    edges::Union{Nothing,AbsorbingEdges}
end

"""
    sheet_rhs(m, p, g::SheetGrid; directions = 0, edges = nothing)

Right-hand side of the field version of model `m` on the sheet `g`, with
`directions` plane waves per delayed kernel (0: the four fitted waves of
[`sheet_transfer`](@ref)), damped in the strips of `edges` ([`AbsorbingEdges`](@ref)) if
given.
"""
function sheet_rhs(m::Model, p, g::SheetGrid; directions=0, edges=nothing)
    has_delays(m) && error(
        "Simulating a sheet does not support discrete delays x(t - tau); its dispersion relation (make field) does",
    )
    field_dimension(m) == 2 || error("Set field.dimension = 2 to simulate a sheet")
    N, off, inputs = g.N, n_variables(m) * g.N, InputOnSheet[]
    for inp in m.inputs
        σ, c = getproperty(p, inp.scale), input_speed(inp, p)
        if isinf(c) || inp.kernel in (:local, :gaussian)
            W = [sheet_transfer(inp.kernel, σ, c, k) for k in g.k]
            push!(
                inputs,
                InputOnSheet(
                    0,
                    W,
                    0.0,
                    Float64[],
                    ComplexF64[],
                    zeros(ComplexF64, 0, 0),
                    Float64[],
                    off,
                ),
            )
        else
            waves = kernel_waves(directions)
            w = [s * w for s in sheet_stage_weights(inp.kernel), w in waves.w]
            push!(
                inputs,
                InputOnSheet(
                    sheet_stages(inp.kernel),
                    Float64[],
                    c / σ,
                    σ .* g.k,
                    waves.a,
                    w,
                    static_correction.(inp.kernel, σ .* g.k, directions),
                    off,
                ),
            )
            off += n_input_states(inputs[end]) * N
        end
    end
    ni = length(m.inputs)
    buf() = zeros(N, ni)
    return SheetRHS(
        m,
        p,
        g,
        inputs,
        Float64.(diffusion_coefficients(m, p)),
        off,
        directions,
        buf(),
        buf(),
        buf(),
        buf(),
        edges,
    )
end

function _sheet_sources!(out, y, source!::S, n, ni, N, p) where {S}
    in_blocks(N, 4096) do points, _
        u, s = zeros(n), zeros(ni)
        @inbounds for x in points
            for i in 1:n
                u[i] = y[(i - 1) * N + x]
            end
            source!(s, u, p)
            for j in 1:ni
                out[x, j] = s[j]
            end
        end
    end
end

function _sheet_local!(dy, y, psi, rhs!::R, n, ni, N, p) where {R}
    in_blocks(N, 4096) do points, _
        u, du, ψ = zeros(n), zeros(n), zeros(ni)
        @inbounds for x in points
            for i in 1:n
                u[i] = y[(i - 1) * N + x]
            end
            for j in 1:ni
                ψ[j] = psi[x, j]
            end
            rhs!(du, u, ψ, p)
            for i in 1:n
                dy[(i - 1) * N + x] = du[i]
            end
        end
    end
end

# one wave of one delayed input; adds its share of ψ to `psi`
function _wave!(dy, y, psi, s, q, a, rate, weights, exact, base, stages, points, N)
    ar, ai = reim(a)
    @inbounds for st in 1:stages
        re, im = base + 2(st - 1) * N, base + (2st - 1) * N
        wr, wi = reim(weights[st])
        if st == 1
            @simd for i in points
                zr, zi, d, b = y[re + i], y[im + i], 1 + ar * q[i], ai * q[i]
                dy[re + i] = rate * (s[i] - d * zr + b * zi)
                dy[im + i] = rate * (-d * zi - b * zr)
            end
        else
            @simd for i in points
                zr, zi, d, b = y[re + i], y[im + i], 1 + ar * q[i], ai * q[i]
                dy[re + i] = rate * (y[re - 2N + i] - d * zr + b * zi)
                dy[im + i] = rate * (y[im - 2N + i] - d * zi - b * zr)
                psi[i] += exact[i] * (wr * zr - wi * zi)
            end
        end
    end
end

function (F::SheetRHS)(dy, y, _, t)
    m, p, g = F.model, F.p, F.g
    N, n, ni = g.N, n_variables(m), length(F.inputs)
    _sheet_sources!(F.source, y, m.source_iip, n, ni, N, p)
    for (j, inp) in enumerate(F.inputs)
        s, ψ̂ = view(F.source_hat, :, j), view(F.psi_hat, :, j)
        to_fourier!(s, view(F.source, :, j), g.transforms)
        if inp.stages == 0
            ψ̂ .= inp.W .* s
        else
            in_blocks(N, 4096) do points, _
                fill!(view(ψ̂, points), 0.0)
                for (d, a) in enumerate(inp.waves)
                    base = inp.offset + 2 * inp.stages * (d - 1) * N
                    _wave!(
                        dy,
                        y,
                        ψ̂,
                        s,
                        inp.q,
                        a,
                        inp.rate,
                        view(inp.weights, :, d),
                        inp.exact,
                        base,
                        inp.stages,
                        points,
                        N,
                    )
                end
            end
        end
        to_grid!(view(F.psi, :, j), ψ̂, g.transforms)
    end
    _sheet_local!(dy, y, F.psi, m.local_rhs_iip, n, ni, N, p)
    for i in 1:n
        iszero(F.D[i]) && continue
        u = y[((i - 1) * N + 1):(i * N)]
        û = to_fourier!(similar(u), u, g.transforms)
        û .*= g.k .^ 2
        dy[((i - 1) * N + 1):(i * N)] .-= F.D[i] .* to_grid!(u, û, g.transforms)
    end
    absorb!(dy, y, F.edges)
    return dy
end

"Set the delay states of every input to their equilibrium for the current fields in `y`."
function equilibrate_delays!(y, F::SheetRHS)
    any(inp -> inp.stages > 0, F.inputs) || return y
    m, g, N = F.model, F.g, F.g.N
    _sheet_sources!(F.source, y, m.source_iip, n_variables(m), length(F.inputs), N, F.p)
    for (j, inp) in enumerate(F.inputs)
        inp.stages == 0 && continue
        s = to_fourier!(zeros(N), view(F.source, :, j), g.transforms)
        for (d, a) in enumerate(inp.waves)
            z = complex.(s)
            for st in 1:inp.stages
                z ./= 1 .+ a .* inp.q
                re = inp.offset + 2 * (inp.stages * (d - 1) + st - 1) * N
                y[(re + 1):(re + N)] .= real.(z)
                y[(re + N + 1):(re + 2N)] .= imag.(z)
            end
        end
    end
    return y
end

"Full state of the sheet for the homogeneous steady state `u`."
function homogeneous_field_state(F::SheetRHS, u)
    y = zeros(F.len)
    y[1:(length(u) * F.g.N)] .= repeat(u; inner=F.g.N)
    return equilibrate_delays!(y, F)
end

"""
    add_field_mode!(y, F::SheetRHS, v, j, a)

Add `a·Re(v e^{i k_j x})` (stripes across x) to the state `y`, where `v` is
an eigenvector of [`field_matrix`](@ref) at k_j = 2πj/L with
`directions = F.directions`.
"""
function add_field_mode!(y, F::SheetRHS, v, j, a)
    g, n = F.g, n_variables(F.model)
    cc, sc = mode_columns(g.axis, j)
    θ = 2π * j / g.L .* g.axis.x
    for i in 1:n
        y[((i - 1) * g.N + 1):(i * g.N)] .+= repeat(
            a .* (real(v[i]) .* cos.(θ) .- imag(v[i]) .* sin.(θ)), g.n
        )
    end
    for r in (n + 1):length(v)          # delay states: coefficients that are constant in y
        base = (r - 1) * g.N
        y[base + cc] += a * real(v[r])
        if sc != 0
            y[base + sc] -= a * imag(v[r])
        end
    end
    return y
end

"""
    choose_sheet(u, m, p, fs, sc)

Side length L, points per side n and target mode number j. L fits
`n_wavelengths` of the target wavenumber, as on the ring. `n_x = "auto"`
chooses n by [`automatic_sheet_points`](@ref).
"""
function choose_sheet(u, m::Model, p, fs::FieldSettings, sc)
    nx, ktarget = get(sc, "n_x", "auto"), get(sc, "k", "critical")
    nw, L = Float64(get(sc, "n_wavelengths", 6)), Float64(get(sc, "domain_length", 0.0))
    growth = real.(dispersion(u, m, p, fs))
    kc = ktarget isa Number ? Float64(ktarget) : fs.ks[argmax(growth)]
    if !(L > 0)
        L = kc > 0 ? nw * 2π / kc : nw * 2π * maximum(_scales(m, p))
    end
    n = nx isa Number ? Int(nx) : automatic_sheet_points(fs, growth, kc, L)
    jmax = n ÷ 2 - 1
    j = clamp(round(Int, kc * L / 2π), 0, jmax)
    if !(ktarget isa Number) && Float64(get(sc, "domain_length", 0.0)) > 0
        j =
            argmax(
                real.(dispersion(u, m, p, FieldSettings([2π * i / L for i in 0:jmax])))
            ) - 1
    end
    return L, n, j
end

"""
    choose_directions(u, m, p, ks; tol = 0.01, tol_other = 0.05, candidates = (0, 6, 8, 12, 16, 24))

The fitted waves (0) or, if they are not good enough, the fewest plane-wave directions for
which the simulated growth rates agree with the exact dispersion relation at the wavenumbers
`ks`. Differences are relative to the largest growth rate: at most `tol` at the fastest
mode, and at most `tol_other` wherever else either of the two is growing. Returns
`(directions, largest difference)`.
"""
function choose_directions(
    u, m::Model, p, ks; tol=0.01, tol_other=0.05, candidates=(0, 6, 8, 12, 16, 24)
)
    delayed_sheet(m, p) || return 1, 0.0
    exact = real.(dispersion(u, m, p, FieldSettings(ks)))
    top = argmax(exact)
    err = Inf
    for d in candidates
        approx = [
            maximum(real, eigvals(field_matrix(u, m, p, k; directions=d))) for k in ks
        ]
        matters = [i == top || exact[i] > 0 || approx[i] > 0 for i in eachindex(ks)]
        differences = abs.(approx .- exact) ./ max(abs(exact[top]), 1e-12)
        err = maximum(differences[matters])
        differences[top] <= tol && err <= tol_other && return d, err
    end
    return last(candidates), err
end

"""
    SheetRun

A finished simulation of a neural field on a sheet. `sol.t` and `sol.u` are
the saved frames (first the start, then the end of the run): each frame is an `N` × (record
variables) Float32 matrix. `trace` holds `t`, the spatial `mean`, `low` and `high` of the
first record variable and `mode`, the size of the target wavenumber, for the whole run. The
remaining fields are those of a run on the ring ([`simulate_field`](@ref)).
"""
struct SheetRun{S,T,R}
    model::Model
    sol::S
    trace::T
    g::SheetGrid
    u::Vector{Float64}
    j::Int
    k::Float64
    λ::ComplexF64
    kind::String
    amplitude::Float64
    F::R
end

"""
Position of `variable` (default: the first) among the saved record variables of a sheet run.
"""
function record_slot(res::SheetRun, variable=nothing)
    isnothing(variable) && return 1
    i = findfirst(==(Symbol(variable)), res.model.record)
    isnothing(i) && error(
        "Only the record variables $(join(res.model.record, ", ")) are kept for a sheet, not $variable",
    )
    return i
end

"Frames a sheet simulation keeps unless `save_from` or `t_plot` says otherwise."
const SHEET_FRAMES = 1000

"""
    simulate_sheet(m, p, fs, sc; state, steady, verbose)

Simulate the neural field on a periodic square. Called by
[`simulate_field`](@ref) when `field.dimension = 2`, with the same settings;
the default perturbation is `"random"` noise, because `"eigenvector"` and
`"cos"` give stripes that stay exactly uniform along y. Extra settings:
`directions` (default `"auto"`, [`choose_directions`](@ref)), `reltol`, and `delays`:
`"history"` sums the conduction delays over the stored past and `"waves"` is faster
([`SheetStepper`](@ref)); `"auto"` is `"history"` unless `directions` is a number, the start
is an eigenvector or the model has diffusion. With `boundary = "absorbing"` activity leaves
at the edges ([`absorbing_edges`](@ref)). Frames are kept from `save_from` on; by default
the last $SHEET_FRAMES, or the last `t_plot` time units if that is longer. Returns a
[`SheetRun`](@ref).

`monitor = (; every, frames, stop)` watches the run instead: only `frames`
evenly spaced frames of the last `every` time units are kept, and
`stop(run)` is called every `every` time units with the run so far; the
simulation ends there if it returns `true`.
"""
function simulate_sheet(
    m::Model,
    p,
    fs::FieldSettings,
    sc;
    state=nothing,
    steady=SteadyStateSettings(),
    verbose=true,
    monitor=nothing,
)
    u = isnothing(state) ? choose_homogeneous_state(m, p, fs, sc; steady, verbose) : state
    n = n_variables(m)
    L, side, j = choose_sheet(u, m, p, fs, sc)
    g = SheetGrid(L, side)
    k = 2π * j / L
    d = get(sc, "directions", "auto")
    method = get(sc, "delays", "auto")
    method in ("auto", "waves", "history") || error(
        "simulate_field.delays must be \"auto\", \"waves\" or \"history\", got \"$method\"",
    )
    # a start along an eigenvector sets the waves too, and a monitored run belongs to a
    # search through many sets
    method == "auto" && (
        method =
            if d isa Number ||
                !isnothing(monitor) ||
                !isempty(m.diffusion) ||
                get(sc, "perturb", "random") == "eigenvector"
                "waves"
            else
                "history"
            end
    )
    err = 0.0
    if !(d isa Number)
        d, err = choose_directions(u, m, p, sort([k; range(0, maximum(g.k); length=24)]))
        err > 0.05 && @warn @sprintf(
            "Conduction delays: growth rates on the grid are off by up to %.2g of the largest one; set simulate_field.directions above %d for more accuracy",
            err,
            d
        )
    end
    method == "history" &&
        delayed_sheet(m, p) &&
        !isempty(m.diffusion) &&
        error(
            "simulate_field.delays = \"history\" does not work with diffusion; use \"waves\"",
        )
    edges = absorbing_edges(u, m, p, sc, L, side; dims=2)
    # the grid that is simulated
    G = SheetGrid(enlarged(edges, L, side)...; fields=max(1, length(m.inputs)))
    F = sheet_rhs(m, p, G; directions=Int(d), edges)
    λ, v = leading_mode(field_matrix(u, m, p, k; directions=F.directions); normalize=1:n)
    kind, a, seed = perturb_settings(sc; default="random")
    patch = patch_state(m, p, fs, sc, u; steady)
    if verbose
        println(describe_grid("sheet", m, p, sc, L, side, k))
        @printf("Target k = %.4g (wavelength %.4g)\n", k, k > 0 ? 2π / k : Inf)
        @printf("Predicted at this k: λ = %.5g %+.5gi\n", real(λ), imag(λ))
        delayed_sheet(m, p) &&
            method == "history" &&
            println("Conduction delays: summed over the stored past")
        delayed_sheet(m, p) &&
            method == "waves" &&
            println(
                "Conduction delays: $(F.directions == 0 ? "$(length(FITTED_WAVES.a)) fitted waves" : "$(F.directions) directions") per kernel, $(F.len) states",
            )
        describe_start(sc)
        describe_patch(m, sc, patch, "disc, WIDTH of the side across,")
        describe_edges(edges, " per side")
        println(describe_perturbation(kind, a, sc))
        t_wanted, t_run = suggested_t_end(λ), Float64(get(sc, "t_end", 500.0))
        real(λ) > 0 &&
            t_run < 0.5t_wanted &&
            @warn @sprintf(
                "t_end = %.4g is short for a growth rate of %.2g: the pattern usually needs about %.2g to form",
                t_run,
                real(λ),
                t_wanted
            )
    end
    y = homogeneous_field_state(F, starting_state(m, u, get(sc, "start", "")))
    x = domain_positions(edges, G.axis)
    if !isnothing(patch)
        across = x .- L / 2
        set_patch!(
            y,
            F,
            vec([hypot(a, b) < patch_width(sc) * L / 2 for a in across, b in across]),
            patch,
        )
    end
    if kind == "eigenvector" && isnothing(edges)
        add_field_mode!(y, F, v, j, a)
    elseif kind == "eigenvector"
        add_open_mode!(y, F, edges, repeat(x, G.n), v, k, a)
    elseif kind in ("cos", "random")
        shapes = if kind == "cos"
            fill(repeat(cos.(k .* g.axis.x), side), n)
        else
            random_shapes(sc, seed, (side, side), L, n)
        end
        for i in 1:n
            y[((i - 1) * G.N + 1):(i * G.N)] .*= 1 .+ a .* in_strips(edges, shapes[i])
        end
        equilibrate_delays!(y, F)
    elseif kind != "none"
        error(
            "simulate_field.perturb must be \"random\", \"eigenvector\", \"cos\" or \"none\", got \"$kind\"",
        )
    end
    for (i, var) in enumerate(m.variables)
        var.positive && (
            y[((i - 1) * G.N + 1):(i * G.N)] .= max.(
                y[((i - 1) * G.N + 1):(i * G.N)], 1e-12
            )
        )
    end
    t_end, dt = Float64(get(sc, "t_end", 500.0)), Float64(get(sc, "save_every", 0.5))
    t_plot = Float64(get(sc, "t_plot", Inf))
    t_from = Float64(
        get(
            sc, "save_from", t_end - max(SHEET_FRAMES * dt, isfinite(t_plot) ? t_plot : 0.0)
        ),
    )
    # steps from one kept frame, or one look of the monitor, to the next
    frame_steps, monitor_steps = 1, 0
    if !isnothing(monitor)
        frame_steps = max(1, round(Int, monitor.every / monitor.frames / dt))
        monitor_steps = frame_steps * monitor.frames
        t_from = 0.0
    end
    kept = [domain_indices(edges, variable_index(m, r), G.N) for r in recorded_variables(m)]
    everything = [domain_indices(edges, i, G.N) for i in 1:n]
    # the recorded quantities, by their place among the recorded variables
    computed = Dict(
        r => quantity_function(m, find_quantity(m, r)) for
        r in setdiff(m.record, recorded_variables(m))
    )
    function saved_values(y, r)
        haskey(computed, r) ||
            return Float32.(view(y, domain_indices(edges, variable_index(m, r), G.N)))
        return Float32.(
            quantity_values(
                computed[r], reduce(hcat, [view(y, i) for i in everything]), F.p
            ),
        )
    end
    # coefficients whose |k| is within half a grid mode of the target
    shell = findall(i -> abs(g.k[i] - k) <= π / L, 1:g.N)
    û = zeros(g.N)
    times, frames = Float64[], Matrix{Float32}[]
    trace = (; t=Float64[], mean=Float64[], low=Float64[], high=Float64[], mode=Float64[])
    function record!(t, y, step)
        field = view(y, kept[1])
        to_fourier!(û, field, g.transforms)
        push!(trace.t, t)
        push!(trace.mean, _mean(field))
        push!(trace.low, minimum(field))
        push!(trace.high, maximum(field))
        push!(
            trace.mode,
            if j == 0
                abs(trace.mean[end] - u[variable_index(m, m.record[1])])
            else
                norm(view(û, shell))
            end,
        )
        (t == 0 || t >= t_from - 1e-9) && step % frame_steps == 0 || return nothing
        # drop frames older than the window, but keep the start
        if !isnothing(monitor) && length(times) > monitor.frames + 1
            deleteat!(times, 2)
            deleteat!(frames, 2)
        end
        push!(times, t)
        return push!(frames, reduce(hcat, [saved_values(y, r) for r in m.record]))
    end
    record!(0.0, y, 0)
    run_so_far(ok) = SheetRun(
        m,
        (; t=times, u=frames, retcode=ok ? :Success : :Unstable),
        trace,
        g,
        collect(Float64, u),
        j,
        k,
        ComplexF64(λ),
        kind,
        a,
        F,
    )
    ok = with_progress("t =", t_end; shown=verbose) do bar
        reltol, abstol = Float64(get(sc, "reltol", 1e-6)), 1e-8
        stepper = if can_step(F)
            SheetStepper(F, y; abstol, reltol, delays=Symbol(method))
        else
            ODE.init(
                ODE.ODEProblem(F, y, (0.0, t_end)),
                ODE.Tsit5();
                save_everystep=false,
                dense=false,
                abstol,
                reltol,
                maxiters=10^9,
                callback=progress_callback(bar),
            )
        end
        for i in 1:round(Int, t_end / dt)
            ok, now = advance_sheet!(stepper, min(i * dt, t_end), n * G.N, bar)
            ok || return false
            record!(stepper_time(stepper), now, i)
            monitor_steps > 0 &&
                i % monitor_steps == 0 &&
                monitor.stop(run_so_far(true)) &&
                break
        end
        return true
    end
    return run_so_far(ok)
end

"""
    measured_growth(res::SheetRun)

Growth rate of the target wavenumber (all directions together). After an
`"eigenvector"` start it is fitted from t = 0 until the mode has grown or
shrunk 20-fold; after another start, from three times its smallest value
before its peak to 5 % of the peak (NaN if it never grows that much).
"""
function measured_growth(res::SheetRun)
    amp, t = res.trace.mode, res.trace.t
    if res.kind == "eigenvector"
        a, b = 1,
        something(findfirst(x -> !(amp[1] / 20 < x < 20amp[1]), amp), length(amp) + 1) - 1
    else
        # only before the peak: a moving pattern can later pass through smaller values
        peak = argmax(amp)
        i0, top = argmin(view(amp, 1:peak)), 0.05 * amp[peak]
        a = findfirst(i -> i >= i0 && amp[i] > 3amp[i0], eachindex(amp))
        b = findfirst(i -> i >= i0 && amp[i] > top, eachindex(amp))
    end
    (isnothing(a) || isnothing(b) || b - a < 10) && return NaN
    x, ly = t[a:b], log.(amp[a:b])
    x̄, l̄ = _mean(x), _mean(ly)
    return sum((x .- x̄) .* (ly .- l̄)) / sum((x .- x̄) .^ 2)
end

"""
    wave_directions(g::SheetGrid, field)

Plane waves in a field on the sheet: a vector of `(kx, ky, power)` with
kx ≥ 0, without the mean and the Nyquist modes.
"""
function wave_directions(g::SheetGrid, field)
    C = reshape(to_fourier!(zeros(g.N), Float64.(field), g.transforms), g.n, g.n)
    out = NTuple{3,Float64}[]
    δ, jmax = 2π / g.L, g.n ÷ 2 - 1
    for a in 0:jmax, b in 0:jmax
        a == b == 0 && continue
        (ca, sa), (cb, sb) = mode_columns(g.axis, a), mode_columns(g.axis, b)
        cc, ss = C[ca, cb], (sa == 0 || sb == 0) ? 0.0 : C[sa, sb]
        cs, sc = sb == 0 ? 0.0 : C[ca, sb], sa == 0 ? 0.0 : C[sa, cb]
        if a == 0 || b == 0
            push!(out, (a * δ, b * δ, (cc^2 + cs^2 + sc^2) / 2))
        else
            push!(out, (a * δ, b * δ, ((cc - ss)^2 + (cs + sc)^2) / 8))
            push!(out, (a * δ, -b * δ, ((cc + ss)^2 + (cs - sc)^2) / 8))
        end
    end
    return out
end

"""
    still_developing(t, sizes, λ)

Whether a run from an unstable state (predicted eigenvalue `λ`) has not
settled yet: over the times `t` the size of the activity changes, on
average, by more than 10 % in total and at more than a quarter of the
predicted growth rate.
"""
function still_developing(t, sizes, λ)
    (real(λ) > 0 && length(t) >= 4 && all(>(0), sizes)) || return false
    s, x = log.(sizes), t .- _mean(t)
    rate = sum(x .* s) / sum(abs2, x)
    return abs(rate) * (t[end] - t[1]) > 0.1 && abs(rate) > 0.25 * real(λ)
end

"""
Run length that usually lets a mode with eigenvalue `λ` grow out of small noise and
saturate.
"""
suggested_t_end(λ) = 15 / real(λ)

"""
    burst_statistics(t, x)

Bursts in the time series `x(t)`: groups of pulses separated by quiet
phases. A pulse is an upward crossing of the level a quarter of the way from
the smallest to the largest value; a quiet phase is a wait between pulses
more than three times the usual (lower quartile) one. Returns
`(; period, pulses, wait)`, the time from burst to burst, the pulses in each
and the usual wait between pulses, or `nothing` if fewer than two bursts start inside the
series.
"""
function burst_statistics(t, x)
    low, high = extrema(x)
    level = low + 0.25 * (high - low)
    pulses = [i for i in 2:length(x) if x[i - 1] < level <= x[i]]
    length(pulses) < 4 && return nothing
    waits = diff(t[pulses])
    usual = sort(waits)[cld(length(waits), 4)]
    starts = findall(>(3usual), waits) .+ 1        # first pulse after each quiet phase
    length(starts) < 2 && return nothing
    n = length(starts) - 1
    (starts[end] - starts[1]) / n < 2 && return nothing     # single pulses, not bursts
    return (;
        period=(t[pulses[starts[end]]] - t[pulses[starts[1]]]) / n,
        pulses=(starts[end] - starts[1]) / n,
        wait=usual,
    )
end

"""
    synchrony(frames)

How far all points of a field move in step over the given frames: the
variance of the spatial mean in time over the average variance of a single
point. 1: identical everywhere; near 0: unrelated phases, or a travelling
wave. NaN if nothing changes in time.
"""
function synchrony(frames)
    variance(X) = (M=sum(X) ./ length(X); sum(x -> (x .- M) .^ 2, X) ./ length(X))
    single = _mean(variance(frames))
    return single > 0 ? variance(_mean.(frames)) / single : NaN
end

"Frames averaged over a sliding stretch of `width` time units (equally spaced times `t`)."
function smooth_frames(t, frames, width)
    h = max(1, round(Int, width / (t[2] - t[1]) / 2))
    2h + 1 < length(frames) || return frames
    return [
        sum(view(frames, (i - h):(i + h))) ./ (2h + 1) for i in (h + 1):(length(frames) - h)
    ]
end

"""
    classify_dynamics(res::SheetRun; window = Inf, variable = nothing, tol = 1e-4)

The same labels as on the ring (`steady`, `hopf`, `turing`, `turing_hopf`,
`irregular`, `diverged`), from the frames in the last `window` time units,
which should leave out the starting noise. One more label, `developing`,
means the run is too short to say: the starting state is unstable and the
activity is still growing or shrinking at a good part of the predicted rate
([`still_developing`](@ref)). And `bursting`: most points fire groups of
pulses separated by quiet phases ([`burst_statistics`](@ref)); `burst_period`
and `burst_pulses` describe them. The frames have to cover at least two or
three bursts for this. `sync` (0 to 1) says how far the whole sheet moves in
step ([`synchrony`](@ref)); `burst_sync` is the same with the single pulses
smoothed out, so it compares the bursts only: rings or fronts of pulses
inside bursts that come everywhere at once give a small `sync` and a large
`burst_sync`.
A pattern moves if its shape changes and most points cross their own time
average at least three times; one that only rearranges slowly is still
`turing`. `k_dom` is the wavenumber |k| holding the most power, `irregular`
means less than half of the power lies within 30 % of it, and
`stripes` (0 to 1) says how far the waves share one direction.
"""
function classify_dynamics(res::SheetRun; window=Inf, variable=nothing, tol=1e-4)
    g, sol, r = res.g, res.sol, record_slot(res, variable)
    idx = [i for i in 2:length(sol.t) if sol.t[i] >= sol.t[end] - window]
    failed = (;
        label="diverged",
        detail="solver stopped at t = $(res.trace.t[end])",
        k_dom=NaN,
        omega=NaN,
        pattern_amp=NaN,
        bulk_amp=NaN,
        mean=NaN,
        stripes=NaN,
        sync=NaN,
        burst_period=NaN,
        burst_pulses=NaN,
        burst_sync=NaN,
    )
    (sol.retcode == :Success && length(idx) >= 4) || return failed
    t, frames = sol.t[idx], [Float64.(view(sol.u[i], :, r)) for i in idx]
    μ = _mean.(frames)
    P = [f .- m for (f, m) in zip(frames, μ)]
    thr = tol * (1 + abs(_mean(μ)))
    spread = [maximum(f) - minimum(f) for f in P]
    pattern_amp, bulk_amp = maximum(spread), maximum(μ) - minimum(μ)
    drifting = bulk_amp > thr && isnan(oscillation_frequency(t, μ))
    has_bulk = bulk_amp > max(thr, 0.01pattern_amp) && !drifting
    has_pattern = pattern_amp > max(thr, has_bulk ? 0.2bulk_amp : 0.0)
    third = max(1, length(t) ÷ 3)
    size_of(c) = maximum(spread[c]) + maximum(μ[c]) - minimum(μ[c])
    a1, a2, a3 = size_of(1:third),
    size_of((third + 1):2third),
    size_of((2third + 1):length(t))
    decaying, growing = a3 < 0.7a2 && a2 < 0.7a1, a3 > 1.4a2 && a2 > 1.4a1 && a1 > thr
    k_dom, stripes, share, moving, rearranging, ω = 0.0, NaN, 1.0, false, false, NaN
    points = 1:max(1, g.N ÷ 200):g.N
    changing = has_bulk || has_pattern
    sync = changing ? synchrony(frames) : NaN
    bursts = if changing
        filter(!isnothing, [burst_statistics(t, [f[x] for f in frames]) for x in points])
    else
        []
    end
    bursting = length(bursts) > length(points) / 2
    middle(x) = sort(x)[(end + 1) ÷ 2]
    burst_period, burst_pulses, burst_sync = NaN, NaN, NaN
    if bursting
        burst_period, burst_pulses = middle([b.period for b in bursts]),
        middle([b.pulses for b in bursts])
        burst_sync = synchrony(
            smooth_frames(
                t, [f[points] for f in frames], 2 * middle([b.wait for b in bursts])
            ),
        )
    end
    if has_pattern
        # wavenumber and direction, averaged over up to 20 frames
        picks = unique(round.(Int, range(1, length(P); length=20)))
        waves = [wave_directions(g, P[i]) for i in picks]
        power = _mean([[w[3] for w in ws] for ws in waves])
        kx, ky = [w[1] for w in waves[1]], [w[2] for w in waves[1]]
        kk, δ = hypot.(kx, ky), 2π / g.L
        shell_power = zeros(round(Int, maximum(kk) / δ) + 1)
        for i in eachindex(kk)
            shell_power[round(Int, kk[i] / δ) + 1] += power[i]
        end
        k_dom = δ * (argmax(shell_power) - 1)
        near = findall(x -> abs(x - k_dom) <= max(0.3k_dom, 1.01δ), kk)
        share = sum(power[near]) / sum(power)
        stripes = _mean([
            abs(sum(w[i][3] * cis(2atan(ky[i], kx[i])) for i in near)) /
            sum(w[i][3] for i in near) for w in waves
        ])
        # does it move? Growth or decay of a fixed shape does not count
        shapes = [f ./ norm(f) for f in P]
        reshaping = maximum(norm(s .- shapes[end]) for s in shapes) > 0.05
        ωs = filter(
            !isnan, [oscillation_frequency(t, [f[x] for f in shapes]) for x in points]
        )
        oscillating = length(ωs) > length(points) / 2
        moving, rearranging = reshaping && oscillating, reshaping && !oscillating
        moving && (ω = middle(ωs))
    end
    if has_bulk
        ω = oscillation_frequency(t, μ)
    end
    if bursting
        ω = 2π / burst_period
    end
    # deviation from the starting state: pattern and mean together
    u0 = isempty(res.u) ? _mean(μ) : res.u[variable_index(res.model, res.model.record[r])]
    developing = !bursting && still_developing(t, [norm(f .- u0) for f in frames], res.λ)
    look = if isnan(stripes)
        ""
    elseif stripes > 0.7
        "stripes"
    else
        "no single direction"
    end
    in_step(s) =
        if s > 0.8
            "the whole sheet nearly in step"
        elseif s > 0.3
            "the sheet partly in step"
        else
            "different places at different times"
        end
    label, detail = if bursting
        "bursting",
        @sprintf(
            "a burst every %.3g time units with about %.0f pulses, then quiet; %s%s",
            burst_period,
            burst_pulses,
            in_step(burst_sync),
            if burst_sync > 0.8 && sync < 0.8
                ", but the pulses inside a burst pass over it as waves"
            else
                ""
            end
        )
    elseif developing
        "developing",
        @sprintf(
            "not settled yet: raise t_end to about %.2g or more", suggested_t_end(res.λ)
        )
    elseif !has_pattern && !has_bulk
        "steady",
        if abs(μ[end] - u0) < 1e-3 * (1 + abs(μ[end]))
            "starting state"
        else
            "other homogeneous state"
        end
    elseif decaying
        "steady", "still decaying: raise t_end"
    elseif !has_pattern
        "hopf", "bulk oscillation"
    elseif !moving && !has_bulk
        "turing",
        "stationary pattern, " * look * (rearranging ? ", still rearranging slowly" : "")
    elseif moving && share < 0.5
        "irregular", "no dominant wavelength"
    else
        "turing_hopf",
        (moving ? "waves, " : "pattern with bulk oscillation, ") *
        look *
        (moving && sync > 0.3 ? "; " * in_step(sync) : "")
    end
    if growing && !developing && !bursting
        detail *= "; still growing: raise t_end"
    end
    if drifting && !bursting
        detail *= "; mean still drifting: raise t_end"
    end
    if has_pattern && 0 < k_dom < 1.5 * 2π / g.L && res.k > 1.5 * 2π / g.L
        detail *= "; as large as the sheet: raise n_wavelengths to see its own size"
    end
    return (;
        label,
        detail,
        k_dom,
        omega=ω,
        pattern_amp,
        bulk_amp,
        mean=_mean(μ),
        stripes,
        sync,
        burst_period,
        burst_pulses,
        burst_sync,
    )
end

"""
    unresolved_power(res::SheetRun; window = Inf)

Share of the pattern's power above half the largest wavenumber of the grid
(large: raise n_x), over up to 20 frames of the last `window` time units.
"""
function unresolved_power(res::SheetRun; window=Inf)
    idx = findall(>=(res.sol.t[end] - window), res.sol.t)
    kcut = π * res.g.n / res.g.L / 2
    total = fine = 0.0
    for i in unique(round.(Int, range(idx[1], idx[end]; length=20)))
        w = wave_directions(res.g, view(res.sol.u[i], :, 1))
        total += sum(x[3] for x in w)
        fine += sum((x[3] for x in w if max(abs(x[1]), abs(x[2])) > kcut); init=0.0)
    end
    return total == 0 ? 0.0 : fine / total
end

"""
    save_field_run(res::SheetRun, dir; title = "", t_plot = Inf, gif = false, gif_frames = 150, gif_fps = 15, show = Symbol[])

Save a sheet simulation: `trace.csv` (mean, range and target mode over the
whole run), `final_<variable>.csv` (the last frame on the grid),
`frames_<variable>.f32` (all kept frames: Float32, x fastest, then y, then
time; `frame_times.csv` lists the times), `summary.txt` and, with Plots
loaded, `sheet.png` (and `sheet.gif` with `gif = true`) of the last `t_plot`
time units. `show` lists the variables to draw (default: the first two record
variables); sheet.png draws the first of them. Returns the summary.
"""
function save_field_run(res::SheetRun, dir; title="", kw...)
    # the last fifth of the run: an earlier window would include the starting noise
    window = res.trace.t[end] / 5
    g, growth, rough = res.g, measured_growth(res), unresolved_power(res; window)
    c = classify_dynamics(res; window)
    @printf(
        "Measured growth at the target k: %s (predicted %.4g)\n",
        isnan(growth) ? "n/a" : @sprintf("%.4g", growth),
        real(res.λ)
    )
    @printf(
        "End state: %s (%s)%s\n",
        c.label,
        c.detail,
        c.k_dom > 0 ? @sprintf(", dominant k = %.4g", c.k_dom) : ""
    )
    c.pattern_amp > 1e-3 && warn_unresolved(rough)
    tr = res.trace
    open(joinpath(dir, "trace.csv"), "w") do io
        println(io, "t,mean,min,max,target_mode")
        for i in eachindex(tr.t)
            println(
                io,
                join(
                    (
                        @sprintf("%.8g", x[i]) for
                        x in (tr.t, tr.mean, tr.low, tr.high, tr.mode)
                    ),
                    ",",
                ),
            )
        end
    end
    write(
        joinpath(dir, "frame_times.csv"),
        "t\n" * join((@sprintf("%.8g", t) for t in res.sol.t), "\n") * "\n",
    )
    remove_stale_variables(dir, res.model, v -> ("frames_$v.f32", "final_$v.csv"))
    for (r, name) in enumerate(res.model.record)
        open(joinpath(dir, "frames_$name.f32"), "w") do io
            return foreach(f -> write(io, htol.(f[:, r])), res.sol.u)
        end
        X = reshape(res.sol.u[end][:, r], g.n, g.n)
        open(joinpath(dir, "final_$name.csv"), "w") do io
            println(io, "y\\x,", join((@sprintf("%.6g", x) for x in g.axis.x), ","))
            for b in 1:g.n
                println(
                    io,
                    @sprintf("%.6g", g.axis.x[b]),
                    ",",
                    join((@sprintf("%.8g", v) for v in view(X, :, b)), ","),
                )
            end
        end
    end
    summary = (;
        label=c.label,
        detail=c.detail,
        k_dom=c.k_dom,
        omega=c.omega,
        stripes=c.stripes,
        sync=c.sync,
        burst_period=c.burst_period,
        burst_pulses=c.burst_pulses,
        burst_sync=c.burst_sync,
        k_target=res.k,
        lambda_re=real(res.λ),
        lambda_im=imag(res.λ),
        growth_measured=growth,
        dimension=2,
        L=g.L,
        n_x=g.n,
        directions=res.F.directions,
        frames=length(res.sol.t),
        boundary=boundary_name(res.F.edges),
        perturb=res.kind,
        amplitude=res.amplitude,
    )
    open(joinpath(dir, "summary.txt"), "w") do io
        for (key, val) in pairs(summary)
            println(io, key, " = ", val)
        end
    end
    plot_field_run(res, dir; title, kw...)
    return summary
end

function last_window(res::SheetRun, t_plot)
    t = res.sol.t
    (length(t) < 2 || !isfinite(t_plot)) && return res
    idx = findall(>=(t[end] - t_plot), t)
    return setproperties(
        res, (; sol=(; t=t[idx], u=res.sol.u[idx], retcode=res.sol.retcode))
    )
end

function plot_field_run(
    res::SheetRun,
    dir;
    title="",
    t_plot=Inf,
    gif=false,
    gif_frames=150,
    gif_fps=15,
    show=Symbol[],
)
    # the start is kept for the classification, not for the plots
    t = res.sol.t
    kept = length(t) > 2 ? t[end] - t[2] : Inf
    w = last_window(res, min(t_plot, kept))
    vars = plotted_variables(res.model, show)
    out = save_plot(:sheet, (; res=w, title, vars), joinpath(dir, "sheet.png"))
    isnothing(out) && return nothing
    if gif
        file = save_plot(
            :sheet_gif,
            (; res=w, title, vars, frames=gif_frames, fps=gif_fps),
            joinpath(dir, "sheet.gif"),
        )
        isnothing(file) || println("Animation: ", file)
    end
    return out
end

"A sheet simulation saved by [`save_field_run`](@ref) in `dir`, read back to plot it again."
function read_sheet_run(cfg, dir)
    m = cfg["_model"]
    isfile(joinpath(dir, "trace.csv")) || error(
        "No saved sheet simulation in $dir: run make sim MODE=field first (same PARAMS and SET)",
    )
    summ = Dict(
        strip(a) => strip(b) for (a, b) in (
            split(l, '='; limit=2) for
            l in eachline(joinpath(dir, "summary.txt")) if occursin('=', l)
        )
    )
    num(key) = parse(Float64, summ[key])
    g = SheetGrid(num("L"), parse(Int, summ["n_x"]))
    t = [
        parse(Float64, l) for
        l in Iterators.drop(eachline(joinpath(dir, "frame_times.csv")), 1)
    ]
    for name in m.record
        isfile(joinpath(dir, "frames_$name.f32")) || error(
            "$name was not saved in $dir: simulate again with show = \"$name\" (forca sim … --show $name)",
        )
    end
    data = [
        ltoh.(
            reshape(
                reinterpret(Float32, read(joinpath(dir, "frames_$name.f32"))),
                g.N,
                length(t),
            ),
        ) for name in m.record
    ]
    rows = [
        parse.(Float64, split(l, ',')) for
        l in Iterators.drop(eachline(joinpath(dir, "trace.csv")), 1)
    ]
    col(i) = [r[i] for r in rows]
    trace = (; t=col(1), mean=col(2), low=col(3), high=col(4), mode=col(5))
    k = num("k_target")
    return SheetRun(
        m,
        (;
            t,
            u=[reduce(hcat, [X[:, i] for X in data]) for i in eachindex(t)],
            retcode=:Success,
        ),
        trace,
        g,
        Float64[],
        round(Int, k * g.L / 2π),
        k,
        complex(num("lambda_re"), num("lambda_im")),
        String(summ["perturb"]),
        num("amplitude"),
        nothing,
    )
end
