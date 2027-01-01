# fold_curves.jl
# Folds of the uniform steady state followed as curves in the plane of two parameters.

# F(u, p) = 0 and the bordered test function σ(u, p) = 0 (σ = 0 where the Jacobian is
# singular)
function _fold_system(P::_Plane, z, b, c)
    n = length(z) - 2
    u, X = z[1:n], z[(n + 1):(n + 2)]
    q = _params(P, X)
    J = jacobian(u, P.L.model, q)
    M = [J b; c' 0.0]
    s = try
        (M \ vcat(zeros(n), 1.0))[end]
    catch
        NaN
    end
    return vcat(rhs(u, P.L.model, q), s)
end

function _fd_jacobian(f, z; h=1e-7)
    f0 = f(z)
    D = zeros(length(f0), length(z))
    for j in eachindex(z)
        e = zeros(length(z))
        e[j] = h * (1 + abs(z[j]))
        D[:, j] = (f(z .+ e) .- f(z .- e)) ./ (2e[j])
    end
    return D, f0
end

function _border(P::_Plane, z)
    n = length(z) - 2
    F = svd(jacobian(z[1:n], P.L.model, _params(P, z[(n + 1):(n + 2)])))
    return F.V[:, end], F.U[:, end]
end

# Newton on the fold system plus τ ⋅ (z - zp) = 0
function _fold_newton(P::_Plane, zp, τ, b, c; tol=1e-10)
    z = copy(zp)
    for _ in 1:20
        f(w) = vcat(_fold_system(P, w, b, c), dot(τ, w .- zp))
        D, f0 = _fd_jacobian(f, z)
        all(isfinite, f0) || return nothing
        norm(f0) < tol && return z
        δ = try
            D \ f0
        catch
            return nothing
        end
        z = z .- δ
        norm(δ) < 1e-12 * (1 + norm(z)) && return z
    end
    return norm(vcat(_fold_system(P, z, b, c))) < 1e-8 ? z : nothing
end

function _fold_tangent(P::_Plane, z, b, c, old)
    D, _ = _fd_jacobian(w -> _fold_system(P, w, b, c), z)
    t = nullspace(D)[:, end]
    if !(isnothing(old) || dot(t, old) >= 0)
        t = -t
    end
    return t ./ norm(t)
end

# Follow the fold curve through (u0, X0) in direction dir
function _follow_fold(
    P::_Plane, X0, u0::AbstractVector, dir; step=0.02, max_points=500, start=X0
)
    n = length(u0)
    z = vcat(u0, X0)
    b, c = _border(P, z)
    # land on the fold: Newton with the second parameter fixed
    z = _fold_newton(P, z, vcat(zeros(n + 1), 1.0), b, c)
    isnothing(z) && return Vector{Float64}[], Vector{Float64}[], "lost"
    τ = dir .* _fold_tangent(P, z, b, c, nothing)
    zs = [z]
    ds = step / 4
    ending = "max_points"
    while length(zs) < max_points
        zn = _fold_newton(P, zs[end] .+ ds .* τ, τ, b, c)
        if isnothing(zn) || norm(zn[(n + 1):end] .- zs[end][(n + 1):end]) > 2step
            ds /= 2
            if ds < 1e-6
                ending = "lost"
                break
            end
            continue
        end
        if !_inside(zn[(n + 1):end])
            X, Y = zs[end][(n + 1):end], zn[(n + 1):end]
            t = 1.0
            for i in 1:2, bd in (0.0, 1.0)
                if (Y[i] - bd) * (X[i] - bd) < 0
                    t = min(t, (bd - X[i]) / (Y[i] - X[i]))
                end
            end
            ze = zs[end] .+ t .* (zn .- zs[end])
            # onto the curve, on the edge: the coordinate that reached it is held there
            i = argmin([min(abs(ze[n + j]), abs(ze[n + j] - 1)) for j in 1:2])
            ze[n + i] = round(ze[n + i])
            e = zeros(n + 2)
            e[n + i] = 1.0
            zf = _fold_newton(P, ze, e, b, c)
            push!(zs, isnothing(zf) ? ze : zf)
            ending = "edge"
            break
        end
        push!(zs, zn)
        b, c = _border(P, zn)
        τ = _fold_tangent(P, zn, b, c, τ)
        if length(zs) > 10 && norm(zn[(n + 1):end] .- start) < 1.5ds
            push!(zs, zs[1])
            ending = "closed"
            break
        end
        ds = min(1.5ds, step)
    end
    return [z[(n + 1):end] for z in zs], [z[1:n] for z in zs], ending
end
