# Make isola.dat, the cycle that neural-mass.auto starts from:  julia start_cycle.jl
# A plain simulation of the paper's equations (arXiv 1607.06251, equations 23 to 27, Figure 5) at
# etaI = 25, without Forca, until it has settled on a cycle; then the time and the 12 variables of
# neural-mass.f90 over one period.

using Printf

const ETA = (20.0, 25.0)
const DELTA = 0.5
const KAPPA = [1.5 2.0; 1.0 3.0]         # onto E (row 1) or I (row 2) from E or I (column)
const ALPHA = [1.0 0.7; 1.4 0.4]
const V_SYN = [10.0 -8.0; 8.0 -12.0]

rate(Z) = (1 - abs2(Z)) / (1 + 2real(Z) + abs2(Z))

function slope(u)
    Z = (complex(u[1], u[2]), complex(u[3], u[4]))
    du = similar(u)
    for a in 1:2
        z = Z[a]
        dz = -im * (z - 1)^2 / 2 + (z + 1)^2 / 2 * (-DELTA + im * ETA[a])
        for b in 1:2
            i = 5 + 4(a - 1) + 2(b - 1)
            g, h, α = u[i], u[i + 1], ALPHA[a, b]
            dz += im * (z + 1)^2 / 2 * V_SYN[a, b] * g - (z^2 - 1) / 2 * g
            du[i], du[i + 1] = h, α^2 * (KAPPA[a, b] * rate(Z[b]) - g) - 2α * h
        end
        du[2a - 1], du[2a] = real(dz), imag(dz)
    end
    return du
end

function step(u, dt)
    a = slope(u)
    b = slope(u .+ dt / 2 .* a)
    c = slope(u .+ dt / 2 .* b)
    d = slope(u .+ dt .* c)
    return u .+ dt / 6 .* (a .+ 2 .* b .+ 2 .* c .+ d)
end

function settled_cycle(u; dt=1e-3, settle=300.0)
    for _ in 1:round(Int, settle / dt)
        u = step(u, dt)
    end
    # from here on until it is back (the period is between 1 and 20)
    start, path, closest = u, [u], (Inf, 0)
    for i in 1:round(Int, 20 / dt)
        u = step(u, dt)
        push!(path, u)
        away = maximum(abs, u .- start)
        i * dt > 1 && away < closest[1] && (closest = (away, i))
        closest[1] < 0.02 && away > 0.5 && break
    end
    closest[1] < 0.02 || error("it has not settled on a cycle")
    return dt, path[1:(closest[2] + 1)]
end

dt, path = settled_cycle([0.1, 0.1, 0.1, 0.1, 1, 0, 1, 0, 1, 0, 1, 0])
shown = unique([1:12:length(path); length(path)])
open(joinpath(@__DIR__, "isola.dat"), "w") do io
    for i in shown
        println(io, join((@sprintf("%.6g", x) for x in [(i - 1) * dt; path[i]]), " "))
    end
end
println("One period: ", (length(path) - 1) * dt)
