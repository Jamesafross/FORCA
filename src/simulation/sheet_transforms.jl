# sheet_transforms.jl
# Fast real Fourier transforms on a square or rectangular grid, for sheets
# (sheet_equations.jl), and the loop that shares work between threads.
#
# The basis of a sheet is the product of the ring's real basis {1, cos, sin, …}
# in x and in y. Its coefficients are, up to order and scale, what FFTW calls a
# half-complex transform, so a transform costs n² log n and not n³. One
# transform is done along x and then along y, a few lines at a time, and those
# blocks of lines are what the threads share.

"""
    in_blocks(f, n, size)

Call `f(range, task)` for the pieces of `1:n` of at most `size` numbers, on
every thread. A thread takes the next piece when it has finished one, so fast
and slow cores both stay busy. `task` (1 to the number of threads) tells
pieces that run at the same time apart, for work buffers.
"""
function in_blocks(f::F, n, size) where {F}
    pieces = cld(n, size)
    piece(i) = ((i - 1) * size + 1):min(i * size, n)
    tasks = min(Threads.nthreads(), pieces)
    if tasks <= 1
        for i in 1:pieces
            f(piece(i), 1)
        end
        return nothing
    end
    next = Threads.Atomic{Int}(1)
    @sync for task in 1:tasks
        Threads.@spawn while true
            i = Threads.atomic_add!(next, 1)
            i > pieces && break
            f(piece(i), task)
        end
    end
    return nothing
end

# Transforms of lines of `n` points
struct LineTransforms{P,Q}
    n::Int
    lines::Int                            # lines transformed at once
    forward::P
    backward::Q
    place::Vector{Int}                    # where FFTW puts each coefficient
    scale_forward::Vector{Float64}
    scale_backward::Vector{Float64}
    lines_in::Vector{Matrix{Float64}}     # work buffers of each task
    lines_out::Vector{Matrix{Float64}}
end

function LineTransforms(n)
    # at least 4 kB, so that Julia aligns every buffer alike
    lines = max(8, cld(512, n))
    buffers() = [zeros(n, lines) for _ in 1:Threads.nthreads()]
    a = zeros(n, lines)
    before = FFTW.get_num_threads()
    FFTW.set_num_threads(1)
    forward, backward = FFTW.plan_r2r(a, FFTW.R2HC, 1; flags=FFTW.MEASURE),
    FFTW.plan_r2r(a, FFTW.HC2R, 1; flags=FFTW.MEASURE)
    FFTW.set_num_threads(before)
    # coefficient 1, then cos and sin of mode j, then the Nyquist cosine;
    # FFTW: real parts of modes 0 to n/2, then imaginary parts of n/2 - 1 to 1
    place, to, from = zeros(Int, n), zeros(n), zeros(n)
    place[1], to[1], from[1] = 1, 1 / n, 1.0
    place[n], to[n], from[n] = n ÷ 2 + 1, 1 / n, 1.0
    for j in 1:(n ÷ 2 - 1)
        place[2j], to[2j], from[2j] = j + 1, 2 / n, 0.5
        place[2j + 1], to[2j + 1], from[2j + 1] = n - j + 1, -2 / n, -0.5
    end
    return LineTransforms(
        n, lines, forward, backward, place, to, from, buffers(), buffers()
    )
end

struct SheetTransforms{X,Y}
    along_x::X
    along_y::Y
    half::Matrix{Float64}                 # points × fields: transformed along x only
end

function SheetTransforms(nx, ny=nx; fields=1)
    x = LineTransforms(nx)
    return SheetTransforms(x, ny == nx ? x : LineTransforms(ny), zeros(nx * ny, fields))
end

"""
Fourier coefficients `out` of the fields `X` on the grid, one field per column (or a single
vector).
"""
to_fourier!(out, X, F::SheetTransforms) = _transform_fields!(out, X, F, Val(true))
"The fields `out` on the grid that have the Fourier coefficients `X`."
to_grid!(out, X, F::SheetTransforms) = _transform_fields!(out, X, F, Val(false))

function _transform_fields!(out, X, F::SheetTransforms, direction)
    fields = size(X, 2)
    fields <= size(F.half, 2) || return (
        foreach(
            j -> _transform_fields!(view(out, :, j), view(X, :, j), F, direction),
            1:fields,
        );
        out
    )
    nx, ny = F.along_x.n, F.along_y.n
    _transform_side!(F.half, X, F.along_x, direction, fields, nx * ny, 1, nx, ny)
    _transform_side!(out, F.half, F.along_y, direction, fields, nx * ny, nx, 1, nx)
    return out
end

# All `n_lines` lines of one side of the sheet, in every field of `N` points
function _transform_side!(
    out, X, F::LineTransforms, direction, fields, N, step, stride, n_lines
)
    blocks = cld(n_lines, F.lines)
    in_blocks(fields * blocks, 1) do piece, task
        for q in piece
            field, block = divrem(q - 1, blocks)
            first_line = block * F.lines
            _transform_lines!(
                out,
                X,
                F,
                direction,
                field * N + first_line * stride,
                step,
                stride,
                min(F.lines, n_lines - first_line),
                task,
            )
        end
    end
end

# `count` lines: points `step` apart, from line to line `stride` apart
@inline function _transform_lines!(
    out, X, F::LineTransforms, ::Val{forward}, offset, step, stride, count, task
) where {forward}
    a, b, n = F.lines_in[task], F.lines_out[task], F.n
    if forward
        @inbounds for i in 1:n, l in 1:count
            a[i, l] = X[offset + (i - 1) * step + (l - 1) * stride + 1]
        end
        mul!(b, F.forward, a)
        @inbounds for i in 1:n, l in 1:count
            out[offset + (i - 1) * step + (l - 1) * stride + 1] =
                F.scale_forward[i] * b[F.place[i], l]
        end
    else
        @inbounds for i in 1:n, l in 1:count
            a[F.place[i], l] =
                F.scale_backward[i] * X[offset + (i - 1) * step + (l - 1) * stride + 1]
        end
        mul!(b, F.backward, a)
        @inbounds for i in 1:n, l in 1:count
            out[offset + (i - 1) * step + (l - 1) * stride + 1] = b[i, l]
        end
    end
    return nothing
end
