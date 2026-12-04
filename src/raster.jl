const EDGES = ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))

"Tolerance, in grid spacings, by which index ranges are widened so that points on a boundary are always tested."
const PAD = 1e-9

###############################################################################
# grid specification: (xs, ys, zs), each a scalar (slice), range or evenly spaced vector
###############################################################################

"A scalar becomes a one-point range; a range stays a range; an evenly spaced vector becomes a range."
as_range(x::Real) = range(float(x), float(x); length = 1)
as_range(r::AbstractRange) = r
function as_range(v::AbstractVector{<:Real})
    length(v) > 1 || return range(float(v[1]), float(v[1]); length = 1)
    r = range(float(first(v)), float(last(v)); length = length(v))
    maximum(abs, collect(r) .- v) <= 1e-9 * abs(step(r)) || throw(ArgumentError("grid coordinates must be evenly spaced"))
    return r
end

"Split `grid = (xs, ys, zs)` into three ranges and a flag per axis telling whether it was given as a scalar."
function grid_axes(grid)
    length(grid) == 3 || throw(ArgumentError("grid must hold three coordinates (xs, ys, zs), got $(length(grid))"))
    xs, ys, zs = grid
    return as_range(xs), as_range(ys), as_range(zs), (xs isa Real, ys isa Real, zs isa Real)
end

"Drop the singleton axes among the first three axes of A that were given as scalars."
function squeeze_axes(A, sc)
    dims = Tuple(d for d in 1:3 if sc[d])
    return isempty(dims) ? A : dropdims(A; dims)
end
maybe_squeeze(A::Nothing, sc, squeeze) = nothing
maybe_squeeze(A, sc, squeeze) = squeeze ? squeeze_axes(A, sc) : A

const GridSpec = Union{Tuple, AbstractVector}

###############################################################################
# geometry of the rasterisation
###############################################################################

"First and last index of the grid range r (spacing Δ) inside [lo, hi], widened by PAD spacings."
@inline function index_range(lo, hi, r, Δ)
    i0 = ceil(Int, (lo - first(r)) / Δ - PAD) + 1
    i1 = floor(Int, (hi - first(r)) / Δ + PAD) + 1
    return max(1, i0), min(length(r), i1)
end

"Spacing of a grid range (1 for a single point, where it does not matter)."
gridstep(r) = length(r) > 1 ? step(r) : one(float(eltype(r)))

"Whether the grid range is usable: a single point or increasing."
valid_range(r) = length(r) <= 1 || step(r) > 0

"""
Range of integer periodic shifts k for which [lo, hi] + k L overlaps the grid range r, widened by PAD box sizes, so that
a grid point on the boundary of [lo, hi] + k L is never lost to rounding of the cross-sections (the inside test of
`raster_visit!` decides).
"""
shift_range(lo, hi, r, L) = ceil(Int, (first(r) - hi) / L - PAD):floor(Int, (last(r) - lo) / L + PAD)

"""
    section!(px, py, c, z)

Corners of the cross-section of the tetrahedron with corners `c` and the plane at height `z`, written to `px`, `py`; returns their number (0 if the plane misses the tetrahedron). The cross-section is a triangle or a quadrilateral.
"""
@inline function section!(px, py, c, z)
    n = 0
    @inbounds for (a, b) in EDGES
        za, zb = c[a][3] - z, c[b][3] - z
        if za * zb < 0
            s = za / (za - zb)
            n += 1
            px[n], py[n] = c[a][1] + s * (c[b][1] - c[a][1]), c[a][2] + s * (c[b][2] - c[a][2])
        end
    end
    @inbounds for a in 1:4
        if c[a][3] == z
            n += 1
            px[n], py[n] = c[a][1], c[a][2]
        end
    end
    return n
end

"""
    project!(px, py, c)

The corners of the tetrahedron `c` projected on the plane, written to `px`, `py`; returns 4. Used in place of the
cross-section when a plane within `PAD` of the tetrahedron misses it through rounding, as when the plane passes through a
corner or an edge: `row_extent` of the projection spans the convex hull of the corners, which contains every
cross-section, and the inside test of `raster_visit!` decides.
"""
@inline function project!(px, py, c)
    @inbounds for a in 1:4
        px[a], py[a] = c[a][1], c[a][2]
    end
    return 4
end

"Minimum and maximum of v[1:n]."
@inline function extent(v, n)
    lo, hi = Inf, -Inf
    @inbounds for a in 1:n
        lo, hi = min(lo, v[a]), max(hi, v[a])
    end
    return lo, hi
end

"Extent [xlo, xhi] of the convex polygon with corners (px, py)[1:n] along the line at height y (xlo > xhi if missed)."
@inline function row_extent(px, py, n, y)
    xlo, xhi = Inf, -Inf
    @inbounds for a in 1:n
        if py[a] == y
            xlo, xhi = min(xlo, px[a]), max(xhi, px[a])
        end
        for b in a + 1:n
            ya, yb = py[a] - y, py[b] - y
            if ya * yb < 0
                x = px[a] + ya / (ya - yb) * (px[b] - px[a])
                xlo, xhi = min(xlo, x), max(xhi, x)
            end
        end
    end
    return xlo, xhi
end

"""
    raster_tetrahedron!(ρ, ns, xs, ys, zs, zr, o, E, B, f, L, coords, wrapped; images = :all)

Add one tetrahedron — first corner `o`, edge matrix `E` (columns), its inverse `B` and vertex values `f` — to the grid
arrays `ρ[ix, iy, iz]` and `ns[ix, iy, iz]` (either may be `nothing`) for the z-planes with indices in `zr`; see
`raster_visit!`.
"""
function raster_tetrahedron!(ρ, ns, xs, ys, zs, zr, o, E, B, f, L, coords, wrapped; images::Symbol = :all)
    raster_visit!(xs, ys, zs, zr, o, E, B, L, coords, wrapped; images) do ix, iy, iz, λ1, λ2, λ3
        @inbounds begin
            ρ === nothing || (ρ[ix, iy, iz] += f[1] + λ1 * (f[2] - f[1]) + λ2 * (f[3] - f[1]) + λ3 * (f[4] - f[1]))
            ns === nothing || (ns[ix, iy, iz] += 1)
        end
    end
end

"""
    raster_visit!(visit, xs, ys, zs, zr, o, E, B, L, coords, wrapped; images = :all)

Call `visit(ix, iy, iz, λ1, λ2, λ3)` at every grid point (ix, iy, iz), with z-index in `zr`, that lies in the
tetrahedron with first corner `o`, edge matrix `E` and its inverse `B`, with the barycentric coordinates λ of the point.
Every plane cuts the tetrahedron, at every periodic image that overlaps the grid, in a convex polygon; for every grid
row the x-interval of the polygon is computed (scanline) and the grid points in it, with a tolerance of `PAD` grid
spacings, are tested with the barycentric coordinates. `coords` are the grid coordinates and `wrapped` the same modulo
L. The barycentric coordinates are computed exactly as in a point query of an estimator with the same `images` (see
`PS_DTFE`), so that the result equals point queries at the grid points:

  * `:all`: from the separation of the wrapped coordinate from the first corner at its nearest periodic image.
  * `:modulo`: from the plain separation of the wrapped coordinate; the image shifted by k L along an axis is only
    tested at the grid points g with `fld(g, L) == k`, the others cannot lie in it.
  * `:none`: from the plain separation of the grid coordinate; only the unshifted tetrahedron.
"""
function raster_visit!(visit, xs, ys, zs, zr, o, E, B, L, (xv, yv, zv), (xm, ym, zm); images::Symbol = :all)
    c = (o, o + E[:, 1], o + E[:, 2], o + E[:, 3])
    lo, hi = min.(c[1], c[2], c[3], c[4]), max.(c[1], c[2], c[3], c[4])
    Δx, Δy, Δz = gridstep(xs), gridstep(ys), gridstep(zs)
    px, py = MVector{10, Float64}(undef), MVector{10, Float64}(undef)
    shifts(a, b, r) = images == :none ? (0:0) : shift_range(a, b, r, L)
    modulo = images == :modulo
    # separation of grid coordinate a (wrapped: am) from the first-corner coordinate b, as in a point query
    sep(a, am, b) = images == :all ? unwrap_box(am - b, L) : images == :modulo ? am - b : a - b
    @inbounds for kz in shifts(lo[3], hi[3], zs)
        sz = kz * L
        iz0, iz1 = index_range(lo[3] + sz, hi[3] + sz, zs, Δz)
        iz0, iz1 = max(iz0, first(zr)), min(iz1, last(zr))
        for iz in iz0:iz1
            modulo && fld(zv[iz], L) != kz && continue
            zp = zv[iz] - sz                                   # plane in the coordinates of the tetrahedron
            dz = sep(zv[iz], zm[iz], o[3])
            n = section!(px, py, c, zp)
            n == 0 && (n = project!(px, py, c))                # plane within PAD of a corner or edge: see `project!`
            ylo, yhi = extent(py, n)
            for ky in shifts(ylo, yhi, ys)
                sy = ky * L
                iy0, iy1 = index_range(ylo + sy, yhi + sy, ys, Δy)
                for iy in iy0:iy1
                    modulo && fld(yv[iy], L) != ky && continue
                    yp = yv[iy] - sy
                    dy = sep(yv[iy], ym[iy], o[2])
                    xlo, xhi = row_extent(px, py, n, yp)
                    if xlo > xhi                                    # row within PAD of a corner of the polygon
                        xlo, xhi = extent(px, n)
                    end
                    for kx in shifts(xlo, xhi, xs)
                        sx = kx * L
                        ix0, ix1 = index_range(xlo + sx, xhi + sx, xs, Δx)
                        for ix in ix0:ix1
                            modulo && fld(xv[ix], L) != kx && continue
                            λ1, λ2, λ3 = barycentric_coordinates(B, sep(xv[ix], xm[ix], o[1]), dy, dz)
                            inside(λ1, λ2, λ3) || continue
                            visit(ix, iy, iz, λ1, λ2, λ3)
                        end
                    end
                end
            end
        end
    end
    return nothing
end

"Whether the tetrahedron with z-extent [zlo, zhi] has an image overlapping the z-planes zs[zr]."
@inline function overlaps(zlo, zhi, zs, zr, L)
    z0, z1 = zs[first(zr)], zs[last(zr)]
    return !isempty(ceil(Int, (z0 - zhi) / L):floor(Int, (z1 - zlo) / L))
end

"""
    default_images(estimator)

The periodic images to rasterise so that grids equal the point queries of the estimator: its `images` (see `PS_DTFE`).
"""
default_images(est::PS_DTFE) = est.images

"""
    rasterise!(ρ, ns, estimator, xs, ys, zs; threads = true)

Add the density and the number of streams of the estimator on the grid xs × ys × zs (three ranges) to the arrays
`ρ[ix, iy, iz]` and `ns[ix, iy, iz]`, without allocating a grid. Either array may be `nothing` when it is not needed, and
the element types are free (e.g. `Float32` densities, `UInt16` stream counts).
"""
function rasterise!(ρ, ns, est::PS_DTFE, xs::AbstractRange, ys::AbstractRange, zs::AbstractRange; threads = true,
                    images::Symbol = default_images(est))
    dims = (length(xs), length(ys), length(zs))
    all(a -> a === nothing || size(a) == dims, (ρ, ns)) || throw(ArgumentError("the grid arrays must have size $dims"))
    foreach_raster_tet(est, xs, ys, zs; threads, images) do t, v, zr, o, E, B, coords, wrapped
        @inbounds f = (est.rho[v[1]], est.rho[v[2]], est.rho[v[3]], est.rho[v[4]])
        raster_tetrahedron!(ρ, ns, xs, ys, zs, zr, o, E, B, f, est.L, coords, wrapped; images)
    end
    return ρ, ns
end

"""
    foreach_raster_tet(g, estimator, xs, ys, zs; threads = true, images = default_images(estimator))

Call `g(t, v, zr, o, E, B, coords, wrapped)` for every tetrahedron t of the estimator that reaches the grid
xs × ys × zs, with its corners `v`, the z-planes `zr` of the calling thread, its first corner `o`, edge matrix `E` and
inverse `B` (as in a point query, see `tet_frame`), and the grid coordinates `coords` and `wrapped` (modulo L); pass
these on to `raster_visit!`. With `threads = true` the z-planes are split over the threads, so that every grid point is
visited by one thread only.
"""
function foreach_raster_tet(g, est::PS_DTFE, xs::AbstractRange, ys::AbstractRange, zs::AbstractRange; threads = true,
                            images::Symbol = default_images(est))
    images in (:all, :modulo, :none) || throw(ArgumentError("images must be :all, :modulo or :none, got :$images"))
    any(isempty, (xs, ys, zs)) && return nothing
    all(valid_range, (xs, ys, zs)) || throw(ArgumentError("the grid ranges must be increasing"))
    L, xt, corners = est.L, est.xt, est.corners
    coords = (collect(xs), collect(ys), collect(zs))           # exact range elements, without range arithmetic
    wrapped = map(c -> mod.(c, L), coords)
    T = size(corners, 2)
    parts = threads ? chunks(length(zs)) : [1:length(zs)]
    # z-extent of every tetrahedron, computed once, whether it reaches the grid in x and y at all (so that a slice in
    # x or y skips the tetrahedra that miss it), and the tetrahedra that reach each slab of planes
    zext = Vector{NTuple{2, Float64}}(undef, T)
    reach = Vector{Bool}(undef, T)
    tol = 1e-9 * L                                               # never lose a grid point on a boundary to rounding
    Threads.@threads for t in 1:T
        o, E = tet_frame(xt, corners, t, L, images)
        lo, hi = o .+ min.(0, E[:, 1], E[:, 2], E[:, 3]), o .+ max.(0, E[:, 1], E[:, 2], E[:, 3])
        @inbounds zext[t] = (lo[3], hi[3])
        @inbounds reach[t] = overlaps(lo[1] - tol, hi[1] + tol, xs, 1:length(xs), L) &&
                             overlaps(lo[2] - tol, hi[2] + tol, ys, 1:length(ys), L)
    end
    buckets = [Int32[] for _ in parts]
    for (t, (zlo, zhi)) in enumerate(zext)
        @inbounds reach[t] || continue
        for (b, zr) in enumerate(parts)
            overlaps(zlo, zhi, zs, zr, L) && push!(buckets[b], t)
        end
    end
    Threads.@threads for b in eachindex(parts)
        zr = parts[b]
        @inbounds for t in buckets[b]
            o, E = tet_frame(xt, corners, t, L, images)
            D, B = edge_inverse(E)
            D == 0 && continue
            v = (corners[1, t], corners[2, t], corners[3, t], corners[4, t])
            g(t, v, zr, o, E, B, coords, wrapped)
        end
    end
    return nothing
end

###############################################################################
# density and number of streams
###############################################################################

"""
    rasterise(grid, estimator; threads = true, squeeze = true, density_type = Float64, streams_type = Int)

Density and number of streams on the grid `grid = (xs, ys, zs)`, as arrays indexed `[ix, iy, iz]`. Each entry is a range,
an evenly spaced vector, or a scalar for a slice; scalar axes are dropped unless `squeeze = false`. Pass `nothing` as a
type to skip an array.
"""
function rasterise(grid::GridSpec, est::PS_DTFE; threads = true, squeeze = true,
                   density_type = Float64, streams_type = Int)
    xs, ys, zs, sc = grid_axes(grid)
    dims = (length(xs), length(ys), length(zs))
    ρ  = density_type === nothing ? nothing : zeros(density_type, dims)
    ns = streams_type === nothing ? nothing : zeros(streams_type, dims)
    rasterise!(ρ, ns, est, xs, ys, zs; threads)       # rasterise! still takes three ranges
    return maybe_squeeze(ρ, sc, squeeze), maybe_squeeze(ns, sc, squeeze)
end

"""
    density_grid(grid, estimator; threads = true, squeeze = true, density_type = Float64)

Density on the grid `(xs, ys, zs)`; equal to `[density([x, y, z], estimator) for x in xs, y in ys, z in zs]`.
`density_grid((xval, ys, zs), est)` is an `(ny, nz)` matrix.
"""
density_grid(grid::GridSpec, est::PS_DTFE; kwargs...) = rasterise(grid, est; streams_type = nothing, kwargs...)[1]

"""
    numberOfStreams_grid(grid, estimator; threads = true, squeeze = true, streams_type = Int)

Number of streams on the grid `(xs, ys, zs)`; equal to the point queries `numberOfStreams` at the grid points.
"""
numberOfStreams_grid(grid::GridSpec, est::PS_DTFE; kwargs...) = rasterise(grid, est; density_type = nothing, kwargs...)[2]







"""
    velocity_grid(grid, estimator; threads = true, squeeze = true)

Velocity of every stream on the grid `(xs, ys, zs)` (ranges, evenly spaced vectors, or scalars for slices), as an array
with the shape of the grid whose entry at each grid point is the `(n, 3)` matrix `velocity([x, y, z], estimator)`, up to
the order of the streams; `zeros(0, 3)` where there is no stream. Scalar axes are dropped unless `squeeze = false`.
"""
function velocity_grid(grid::GridSpec, est::PS_DTFE; threads = true, squeeze = true)
    isempty(est.velocities) && throw(ArgumentError("the estimator was constructed without velocities"))
    xs, ys, zs, sc = grid_axes(grid)
    dims = (length(xs), length(ys), length(zs))

    # pass 1: number of streams at every grid point
    ns = zeros(Int32, dims)
    rasterise!(nothing, ns, est, xs, ys, zs; threads)

    # allocate exactly one (n, 3) matrix per grid point
    field = Array{Matrix{Float64}, 3}(undef, dims)
    for I in eachindex(field)
        field[I] = Matrix{Float64}(undef, ns[I], 3)
    end
    fill!(ns, 0)                                          # reused as the number of rows written so far

    # pass 2: write the velocity of every stream into the next free row of its grid point
    V, L = est.velocities, est.L
    images = default_images(est)
    foreach_raster_tet(est, xs, ys, zs; threads, images) do t, v, zr, o, E, B, coords, wrapped
        @inbounds fv = ntuple(d -> (V[v[1], d], V[v[2], d], V[v[3], d], V[v[4], d]), 3)
        raster_visit!(xs, ys, zs, zr, o, E, B, L, coords, wrapped; images) do ix, iy, iz, λ1, λ2, λ3
            @inbounds begin
                row = (ns[ix, iy, iz] += 1)
                M = field[ix, iy, iz]
                for d in 1:3
                    f = fv[d]
                    M[row, d] = f[1] + λ1 * (f[2] - f[1]) + λ2 * (f[3] - f[1]) + λ3 * (f[4] - f[1])
                end
            end
        end
    end
    return maybe_squeeze(field, sc, squeeze)
end

"""
    deformation_grid(f, T, grid, est; threads = true, squeeze = true)

For every grid point, the vector (element type `T`) of `f(J)` over the streams, where `J` is the velocity gradient of the
tetrahedron containing the point. Two passes: count the streams, then fill. Used by `divergence_grid`, `shear_grid`
and `vorticity_grid`.
"""
function deformation_grid(f, ::Type{T}, grid::GridSpec, est::PS_DTFE; threads = true, squeeze = true) where {T}
    isempty(est.velocities) && throw(ArgumentError("the estimator was constructed without velocities"))
    xs, ys, zs, sc = grid_axes(grid)
    dims = (length(xs), length(ys), length(zs))

    ns = zeros(Int32, dims)                                # pass 1: streams per grid point
    rasterise!(nothing, ns, est, xs, ys, zs; threads)

    field = Array{Vector{T}, 3}(undef, dims)
    for I in eachindex(field)
        field[I] = Vector{T}(undef, ns[I])
    end
    fill!(ns, 0)

    V, L = est.velocities, est.L                           # pass 2: constant per tetrahedron
    images = default_images(est)
    foreach_raster_tet(est, xs, ys, zs; threads, images) do t, v, zr, o, E, B, coords, wrapped
        val = f(velocity_gradient(V, v, B))
        raster_visit!(xs, ys, zs, zr, o, E, B, L, coords, wrapped; images) do ix, iy, iz, λ1, λ2, λ3
            @inbounds begin
                row = (ns[ix, iy, iz] += 1)
                field[ix, iy, iz][row] = val
            end
        end
    end
    return maybe_squeeze(field, sc, squeeze)
end

"""
    divergence_grid(grid, estimator; threads = true, squeeze = true)

∇·v of every stream on the grid: an array with the shape of the grid whose entries are the vectors
`divergence([x, y, z], estimator)`, up to the order of the streams.
"""
divergence_grid(grid::GridSpec, est::PS_DTFE; kwargs...) = deformation_grid(tr, Float64, grid, est; kwargs...)

"""
    shear_grid(grid, estimator; threads = true, squeeze = true)

Shear tensor of every stream on the grid: entries are the vectors of 3×3 matrices `shear([x, y, z], estimator)`, up to
the order of the streams.
"""
shear_grid(grid::GridSpec, est::PS_DTFE; kwargs...) =
    deformation_grid(shear_tensor, SMatrix{3, 3, Float64, 9}, grid, est; kwargs...)

"""
    vorticity_grid(grid, estimator; threads = true, squeeze = true)

Vorticity ω = ∇×v of every stream on the grid: entries are the vectors of 3-vectors `vorticity([x, y, z], estimator)`,
up to the order of the streams.
"""
vorticity_grid(grid::GridSpec, est::PS_DTFE; kwargs...) =
    deformation_grid(vorticity_vector, SVector{3, Float64}, grid, est; kwargs...)


###############################################################################
# per-stream fields: StreamVelocityGrid
###############################################################################

#=
"""
    StreamVelocityGrid

Velocities of all streams on the regular grid xs × ys × zs, stored compactly since the number of streams differs between grid points:

    nstreams::Array{Int32, 3}    # number of streams at every grid point [ix, iy, iz]
    offsets::Vector{Int}         # the streams of the grid point with linear index I are rows offsets[I]:offsets[I + 1] - 1
    velocity::Matrix{T}          # (S, 3): velocity of every stream
    density::Vector{T}           # (S,): density of every stream
    divergence::Vector{T}        # (S,): ∇·v of every stream                       (empty without `deformation`)
    shear::Matrix{T}             # (S, 6): shear tensor σ, components xx yy zz xy xz yz   (empty without `deformation`)
    vorticity::Matrix{T}         # (S, 3): vorticity ω = ∇×v                        (empty without `deformation`)

`G[ix, iy, iz]` is the `(n, 3)` view of the velocities of the n streams at the grid point, as `velocity([x, y, z], estimator)` (the streams in no particular order), and `stream_density(G, ix, iy, iz)` their densities. With `deformation = true`, `stream_divergence`, `stream_shear` and `stream_vorticity` give the velocity deformation of every stream, as `divergence`, `shear` and `vorticity`; `stream_average` gives density-weighted means over the streams. Construct it with `velocity_grid` or `velocity_grid_sb`.
"""
struct StreamVelocityGrid{T <: AbstractFloat, R <: AbstractRange}
    xs::R
    ys::R
    zs::R
    nstreams::Array{Int32, 3}
    offsets::Vector{Int}
    velocity::Matrix{T}
    density::Vector{T}
    divergence::Vector{T}
    shear::Matrix{T}
    vorticity::Matrix{T}
end

"Rows of the streams at grid point (ix, iy, iz)."
@inline stream_rows(G::StreamVelocityGrid, ix, iy, iz) =
    (I = LinearIndices(G.nstreams)[ix, iy, iz]; G.offsets[I]:G.offsets[I + 1] - 1)

Base.size(G::StreamVelocityGrid) = size(G.nstreams)
Base.getindex(G::StreamVelocityGrid, ix::Integer, iy::Integer, iz::Integer) = view(G.velocity, stream_rows(G, ix, iy, iz), :)
Base.getindex(G::StreamVelocityGrid, I::CartesianIndex{3}) = G[Tuple(I)...]
Base.CartesianIndices(G::StreamVelocityGrid) = CartesianIndices(G.nstreams)

"""
    stream_density(G::StreamVelocityGrid, ix, iy, iz)

Density of every stream at grid point (ix, iy, iz), in the order of the rows of `G[ix, iy, iz]`.
"""
stream_density(G::StreamVelocityGrid, ix::Integer, iy::Integer, iz::Integer) = view(G.density, stream_rows(G, ix, iy, iz))

"Whether the grid holds the velocity deformation of the streams."
has_deformation(G::StreamVelocityGrid) = size(G.vorticity, 1) == size(G.velocity, 1)

function check_deformation(G::StreamVelocityGrid)
    has_deformation(G) || throw(ArgumentError("the grid was constructed without `deformation = true`"))
end

"""
    stream_divergence(G::StreamVelocityGrid, ix, iy, iz)

Divergence ∇·v of every stream at grid point (ix, iy, iz), in the order of the rows of `G[ix, iy, iz]`; as
`divergence([x, y, z], estimator)`. Requires `deformation = true`.
"""
stream_divergence(G::StreamVelocityGrid, ix::Integer, iy::Integer, iz::Integer) =
    (check_deformation(G); view(G.divergence, stream_rows(G, ix, iy, iz)))

"""
    stream_shear(G::StreamVelocityGrid, ix, iy, iz)

Shear tensor σ = (J + Jᵀ)/2 - (∇·v / 3) I of every stream at grid point (ix, iy, iz), as a vector of symmetric 3 × 3
matrices in the order of the rows of `G[ix, iy, iz]`; as `shear([x, y, z], estimator)`. Requires `deformation = true`.
"""
function stream_shear(G::StreamVelocityGrid{T}, ix::Integer, iy::Integer, iz::Integer) where {T}
    check_deformation(G)
    σ = G.shear
    return [SMatrix{3, 3, T}(σ[r, 1], σ[r, 4], σ[r, 5], σ[r, 4], σ[r, 2], σ[r, 6], σ[r, 5], σ[r, 6], σ[r, 3])
            for r in stream_rows(G, ix, iy, iz)]
end

"""
    stream_vorticity(G::StreamVelocityGrid, ix, iy, iz)

Vorticity ω = ∇×v of every stream at grid point (ix, iy, iz), one row per stream (an `(n, 3)` view) in the order of the
rows of `G[ix, iy, iz]`; as `vorticity([x, y, z], estimator)`. Requires `deformation = true`.
"""
stream_vorticity(G::StreamVelocityGrid, ix::Integer, iy::Integer, iz::Integer) =
    (check_deformation(G); view(G.vorticity, stream_rows(G, ix, iy, iz), :))

"""
    stream_average(G::StreamVelocityGrid, field)

Density-weighted mean over the streams, Σᵢ ρᵢ fᵢ / Σᵢ ρᵢ, of `field` at every grid point; `NaN` where there is no
stream. `field` is `:velocity` (an `(nx, ny, nz, 3)` array, as `velocitySum`), `:divergence` (an `(nx, ny, nz)` array,
as `divergenceSum`), `:shear` (an `(nx, ny, nz, 6)` array of the components xx yy zz xy xz yz, as `shearSum`) or
`:vorticity` (an `(nx, ny, nz, 3)` array, as `vorticitySum`).
"""
function stream_average(G::StreamVelocityGrid{T}, field::Symbol) where {T}
    field in (:velocity, :divergence, :shear, :vorticity) ||
        throw(ArgumentError("field must be :velocity, :divergence, :shear or :vorticity, got :$field"))
    field == :velocity || check_deformation(G)
    data = field == :velocity ? G.velocity : field == :divergence ? reshape(G.divergence, :, 1) :
           field == :shear ? G.shear : G.vorticity
    k = size(data, 2)
    out = fill(T(NaN), size(G)..., k)
    Threads.@threads for I in CartesianIndices(G.nstreams)
        rows = stream_rows(G, Tuple(I)...)
        isempty(rows) && continue
        ρsum = sum(view(G.density, rows))
        for c in 1:k
            out[I, c] = sum(G.density[r] * data[r, c] for r in rows) / ρsum
        end
    end
    return field == :divergence ? dropdims(out; dims = 4) : out
end

"""
    StreamVelocityGrid(xs, ys, zs, nstreams, velocity_type; deformation = false)

Empty grid for the streams counted in `nstreams[ix, iy, iz]`: the rows are laid out, and `nstreams` is reset to zero, to count the rows filled by `fill_streams!`. With `deformation = true` it has room for the divergence, shear and vorticity of every stream.
"""
function StreamVelocityGrid(xs::AbstractRange, ys::AbstractRange, zs::AbstractRange, nstreams::AbstractArray{<:Integer, 3},
                            ::Type{T}; deformation::Bool = false) where {T}
    offsets = Vector{Int}(undef, length(nstreams) + 1)
    offsets[1] = 1
    for I in eachindex(nstreams)
        offsets[I + 1] = offsets[I] + nstreams[I]
    end
    S = offsets[end] - 1
    xs, ys, zs = promote(xs, ys, zs)
    Sd = deformation ? S : 0
    return StreamVelocityGrid(xs, ys, zs, zeros(Int32, size(nstreams)), offsets, Matrix{T}(undef, S, 3), Vector{T}(undef, S),
                              Vector{T}(undef, Sd), Matrix{T}(undef, Sd, 6), Matrix{T}(undef, Sd, 3))
end

"""
    fill_streams!(G, estimator; threads = true)

Write the density and the velocity of every stream of the estimator at the grid points of `G` into the next free rows of the grid point, counting them in `G.nstreams`; also its divergence, shear and vorticity, when `G` has room for them.
"""
function fill_streams!(G::StreamVelocityGrid, est::PS_DTFE; threads = true)
    isempty(est.velocities) && throw(ArgumentError("the estimator was constructed without velocities"))
    ρ, V, L = est.rho, est.velocities, est.L
    lin = LinearIndices(G.nstreams)
    images = default_images(est)
    deform = has_deformation(G)
    foreach_raster_tet(est, G.xs, G.ys, G.zs; threads, images) do t, v, zr, o, E, B, coords, wrapped
        @inbounds fρ = (ρ[v[1]], ρ[v[2]], ρ[v[3]], ρ[v[4]])
        @inbounds fv = ntuple(d -> (V[v[1], d], V[v[2], d], V[v[3], d], V[v[4], d]), 3)
        # velocity deformation, constant on the tetrahedron, as in the point queries
        J = velocity_gradient(V, v, B)
        div, σ, ω = tr(J), shear_tensor(J), vorticity_vector(J)
        raster_visit!(G.xs, G.ys, G.zs, zr, o, E, B, L, coords, wrapped; images) do ix, iy, iz, λ1, λ2, λ3
            @inbounds begin
                I = lin[ix, iy, iz]
                row = G.offsets[I] + G.nstreams[I]
                row < G.offsets[I + 1] || error("more streams at grid point ($ix, $iy, $iz) than counted")
                G.nstreams[I] += 1
                interp(f) = f[1] + λ1 * (f[2] - f[1]) + λ2 * (f[3] - f[1]) + λ3 * (f[4] - f[1])
                G.density[row] = interp(fρ)
                G.velocity[row, 1], G.velocity[row, 2], G.velocity[row, 3] = interp(fv[1]), interp(fv[2]), interp(fv[3])
                if deform
                    G.divergence[row] = div
                    G.shear[row, 1], G.shear[row, 2], G.shear[row, 3] = σ[1, 1], σ[2, 2], σ[3, 3]
                    G.shear[row, 4], G.shear[row, 5], G.shear[row, 6] = σ[1, 2], σ[1, 3], σ[2, 3]
                    G.vorticity[row, 1], G.vorticity[row, 2], G.vorticity[row, 3] = ω[1], ω[2], ω[3]
                end
            end
        end
    end
    return G
end

"Check that every grid point received the streams counted when the grid was laid out."
function check_filled(G::StreamVelocityGrid)
    all(I -> G.nstreams[I] == G.offsets[I + 1] - G.offsets[I], eachindex(G.nstreams)) ||
        error("the streams found while filling the grid differ from those counted")
    return G
end

"""
    velocity_grid(grid, estimator; threads = true, velocity_type = Float64, deformation = false)

Velocities of all streams on the grid `(xs, ys, zs)`, as a `StreamVelocityGrid` `G`: `G[ix, iy, iz]` equals
`velocity([x, y, z], estimator)`, up to the order of the streams. With `deformation = true` the divergence, shear and
vorticity of every stream are stored too (see `stream_divergence`, `stream_shear`, `stream_vorticity`,
`stream_average`). The axes of a `StreamVelocityGrid` are never dropped: a scalar coordinate gives a single plane (use
`dropdims` on results of `stream_average`). The tetrahedra are rasterised twice, to count the streams and to fill them
in. The grid takes 12 bytes per grid point and `4 sizeof(velocity_type)` bytes per stream, `14 sizeof(velocity_type)`
with `deformation`.
"""
function velocity_grid(grid::GridSpec, est::PS_DTFE; threads = true,
                       velocity_type::Type{<:AbstractFloat} = Float64, deformation::Bool = false)
    isempty(est.velocities) && throw(ArgumentError("the estimator was constructed without velocities"))
    xs, ys, zs, _ = grid_axes(grid)
    ns = zeros(Int32, length(xs), length(ys), length(zs))
    rasterise!(nothing, ns, est, xs, ys, zs; threads)
    G = StreamVelocityGrid(xs, ys, zs, ns, velocity_type; deformation)
    return check_filled(fill_streams!(G, est; threads))
end

"""
    divergence_grid(grid, estimator; kwargs...)
    shear_grid(grid, estimator; kwargs...)
    vorticity_grid(grid, estimator; kwargs...)

Per-stream ∇·v, shear tensor and vorticity on the grid, as a `StreamVelocityGrid` with `deformation = true`; read them
with `stream_divergence(G, ix, iy, iz)`, `stream_shear(G, ix, iy, iz)` and `stream_vorticity(G, ix, iy, iz)`, the same
streams and order as `divergence`, `shear` and `vorticity` at a point. All three return the same object, so construct it
once with `velocity_grid(grid, est; deformation = true)` if you want more than one.
"""
divergence_grid(grid::GridSpec, est::PS_DTFE; kwargs...) = velocity_grid(grid, est; kwargs..., deformation = true)
shear_grid(grid::GridSpec, est::PS_DTFE; kwargs...)      = velocity_grid(grid, est; kwargs..., deformation = true)
vorticity_grid(grid::GridSpec, est::PS_DTFE; kwargs...)  = velocity_grid(grid, est; kwargs..., deformation = true)
=#



"""
    weighted_grid!(num, ρsum, tetdata, value, est, xs, ys, zs; threads = true)

Add Σρ f and Σρ of the streams of the estimator at the grid points (three ranges) to `num` and `ρsum`, without normalising.
"""
function weighted_grid!(num, ρsum, tetdata, value, est::PS_DTFE, xs, ys, zs; threads = true)
    isempty(est.velocities) && throw(ArgumentError("the estimator was constructed without velocities"))
    ρ, V, L = est.rho, est.velocities, est.L
    images = default_images(est)
    foreach_raster_tet(est, xs, ys, zs; threads, images) do t, v, zr, o, E, B, coords, wrapped
        @inbounds fρ = (ρ[v[1]], ρ[v[2]], ρ[v[3]], ρ[v[4]])
        data = tetdata(V, v, B)
        raster_visit!(xs, ys, zs, zr, o, E, B, L, coords, wrapped; images) do ix, iy, iz, λ1, λ2, λ3
            @inbounds begin
                ρp = fρ[1] + λ1 * (fρ[2] - fρ[1]) + λ2 * (fρ[3] - fρ[1]) + λ3 * (fρ[4] - fρ[1])
                ρsum[ix, iy, iz] += ρp
                num[ix, iy, iz] = num[ix, iy, iz] + ρp * value(data, λ1, λ2, λ3)
            end
        end
    end
    return nothing
end

function weighted_grid(tetdata, value, zero_val, grid::GridSpec, est::PS_DTFE; threads = true, squeeze = true)
    xs, ys, zs, sc = grid_axes(grid)
    dims = (length(xs), length(ys), length(zs))
    num, ρsum = fill(zero_val, dims), zeros(Float64, dims)
    weighted_grid!(num, ρsum, tetdata, value, est, xs, ys, zs; threads)
    return maybe_squeeze(num ./ ρsum, sc, squeeze)          # 0/0 = NaN where there is no stream
end


# velocity: linear in the tetrahedron, so keep the corner velocities and interpolate at every point
@inline corner_velocities(V, v, B) =
    @inbounds ntuple(a -> SVector(V[v[a], 1], V[v[a], 2], V[v[a], 3]), 4)
@inline interpolate_velocity(c, λ1, λ2, λ3) = c[1] + λ1 * (c[2] - c[1]) + λ2 * (c[3] - c[1]) + λ3 * (c[4] - c[1])

# deformation: constant in the tetrahedron
@inline constant_data(f) = (V, v, B) -> f(velocity_gradient(V, v, B))
@inline constant_value(data, λ1, λ2, λ3) = data

"""
    velocitySum_grid(grid, estimator; threads = true, squeeze = true)

Density-weighted mean velocity of the streams on the grid `(xs, ys, zs)`: an array with the shape of the grid whose entries
are `SVector{3}` (the row of `velocitySum([x, y, z], estimator)`), NaN where there is no stream. Scalar axes are dropped
unless `squeeze = false`.
"""
velocitySum_grid(grid::GridSpec, est::PS_DTFE; kwargs...) =
    weighted_grid(corner_velocities, interpolate_velocity, zero(SVector{3, Float64}), grid, est; kwargs...)

"""
    divergenceSum_grid(grid, estimator; ...)

Density-weighted mean ∇·v on the grid, as `divergenceSum`: a `Float64` array with the shape of the grid.
"""
divergenceSum_grid(grid::GridSpec, est::PS_DTFE; kwargs...) =
    weighted_grid(constant_data(tr), constant_value, 0.0, grid, est; kwargs...)

"""
    shearSum_grid(grid, estimator; ...)

Density-weighted mean shear tensor on the grid, as `shearSum`: an array of 3×3 `SMatrix` with the shape of the grid.
"""
shearSum_grid(grid::GridSpec, est::PS_DTFE; kwargs...) =
    weighted_grid(constant_data(shear_tensor), constant_value, zero(SMatrix{3, 3, Float64, 9}), grid, est; kwargs...)

"""
    vorticitySum_grid(grid, estimator; ...)

Density-weighted mean vorticity on the grid, as `vorticitySum`: an array of `SVector{3}` with the shape of the grid.
"""
vorticitySum_grid(grid::GridSpec, est::PS_DTFE; kwargs...) =
    weighted_grid(constant_data(vorticity_vector), constant_value, zero(SVector{3, Float64}), grid, est; kwargs...)


###############################################################################
# density-weighted means over the streams: velocitySum, divergenceSum, shearSum, vorticitySum
###############################################################################

#=
ncomponents(::Val{:velocity}) = 3
ncomponents(::Val{:divergence}) = 1
ncomponents(::Val{:shear}) = 6                 # xx yy zz xy xz yz
ncomponents(::Val{:vorticity}) = 3

# per-tetrahedron data: the corner velocities (interpolated at every point), or the constant deformation
@inline tet_components(::Val{:velocity}, V, v, B) =
    @inbounds ntuple(d -> (V[v[1], d], V[v[2], d], V[v[3], d], V[v[4], d]), 3)
@inline tet_components(::Val{:divergence}, V, v, B) = (tr(velocity_gradient(V, v, B)),)
@inline tet_components(::Val{:vorticity}, V, v, B) = Tuple(vorticity_vector(velocity_gradient(V, v, B)))
@inline function tet_components(::Val{:shear}, V, v, B)
    σ = shear_tensor(velocity_gradient(V, v, B))
    return (σ[1, 1], σ[2, 2], σ[3, 3], σ[1, 2], σ[1, 3], σ[2, 3])
end

@inline component(::Val{:velocity}, cst, c, λ1, λ2, λ3) =
    (f = cst[c]; f[1] + λ1 * (f[2] - f[1]) + λ2 * (f[3] - f[1]) + λ3 * (f[4] - f[1]))
@inline component(::Val, cst, c, λ1, λ2, λ3) = cst[c]

"Σρ f / Σρ on the grid for `kind` (a `Val`), as an `(nx, ny, nz, k)` array, `NaN` where there is no stream."
function weighted_grid(kind::Val, est::PS_DTFE, xs, ys, zs; threads = true, accumulate_type::Type{<:AbstractFloat} = Float64)
    isempty(est.velocities) && throw(ArgumentError("the estimator was constructed without velocities"))
    k = ncomponents(kind)
    dims = (length(xs), length(ys), length(zs))
    num, ρsum = zeros(accumulate_type, dims..., k), zeros(accumulate_type, dims)
    ρ, V, L = est.rho, est.velocities, est.L
    images = default_images(est)
    foreach_raster_tet(est, xs, ys, zs; threads, images) do t, v, zr, o, E, B, coords, wrapped
        @inbounds fρ = (ρ[v[1]], ρ[v[2]], ρ[v[3]], ρ[v[4]])
        cst = tet_components(kind, V, v, B)
        raster_visit!(xs, ys, zs, zr, o, E, B, L, coords, wrapped; images) do ix, iy, iz, λ1, λ2, λ3
            @inbounds begin
                ρp = fρ[1] + λ1 * (fρ[2] - fρ[1]) + λ2 * (fρ[3] - fρ[1]) + λ3 * (fρ[4] - fρ[1])
                ρsum[ix, iy, iz] += ρp
                for c in 1:k
                    num[ix, iy, iz, c] += ρp * component(kind, cst, c, λ1, λ2, λ3)
                end
            end
        end
    end
    return num ./ ρsum                                     # 0/0 = NaN where no stream
end

function weighted_grid(kind::Symbol, grid::GridSpec, est::PS_DTFE; squeeze = true, kwargs...)
    kind in (:velocity, :divergence, :shear, :vorticity) || throw(ArgumentError("unknown field :$kind"))
    xs, ys, zs, sc = grid_axes(grid)
    out = weighted_grid(Val(kind), est, xs, ys, zs; kwargs...)
    kind == :divergence && (out = dropdims(out; dims = 4))
    return squeeze ? squeeze_axes(out, sc) : out
end

"""
    velocitySum_grid(grid, estimator; threads = true, squeeze = true)
    divergenceSum_grid(grid, estimator; ...)
    shearSum_grid(grid, estimator; ...)
    vorticitySum_grid(grid, estimator; ...)

Density-weighted mean over the streams, Σρf/Σρ, on the grid `(xs, ys, zs)`, as `velocitySum`, `divergenceSum`, `shearSum`
and `vorticitySum` at the grid points, `NaN` where there is no stream. Accumulated in one pass over the tetrahedra,
without storing the individual streams. Shapes (before dropping scalar axes): `(nx, ny, nz, 3)` for velocity and
vorticity, `(nx, ny, nz)` for the divergence, and `(nx, ny, nz, 6)` for the shear, with components xx yy zz xy xz yz.
Scalar axes of `grid` are dropped unless `squeeze = false`. Keyword `accumulate_type = Float32` halves the memory.
"""
velocitySum_grid(grid::GridSpec, est::PS_DTFE; kwargs...)   = weighted_grid(:velocity,   grid, est; kwargs...)
divergenceSum_grid(grid::GridSpec, est::PS_DTFE; kwargs...) = weighted_grid(:divergence, grid, est; kwargs...)
shearSum_grid(grid::GridSpec, est::PS_DTFE; kwargs...)      = weighted_grid(:shear,      grid, est; kwargs...)
vorticitySum_grid(grid::GridSpec, est::PS_DTFE; kwargs...)  = weighted_grid(:vorticity,  grid, est; kwargs...)
=#