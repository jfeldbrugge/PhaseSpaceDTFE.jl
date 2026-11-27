using ProgressMeter, Serialization

###############################################################################
# particles of a sub-box
###############################################################################

"""
    subbox_range(a, N_sub, L, pad, h)

Range of the initial positions along one axis of the particles of sub-box `a` (0-based): the core [a/N_sub, (a+1)/N_sub) L widened by `pad` lattice spacings `h`, open towards the faces of the box for the first and last sub-box.
"""
subbox_range(a, N_sub, L, pad, h) = (a == 0 ? -Inf : a / N_sub * L - pad * h, a == N_sub - 1 ? Inf : (a + 1) / N_sub * L + pad * h)

"""
    subbox_particles(coords_q, coords_x, sim_box, (i, j, k); N_sub, pad = 5, periodicity = true)

The particles of sub-box (i, j, k), selected from the whole simulation one particle at a time, so that only the particles of the sub-box are copied. Returns their initial and final positions, as `(n, 3)` matrices, and the row of `coords_q` of every selected particle.

With `periodicity = true` the particles are first wrapped as for a periodic box: the final position is unwrapped to the image nearest to the initial position (displacement in [-L/2, L/2)), particles with a final position outside the box are translated by ±L (initial and final position alike), and particles within `pad` lattice spacings of a face are copied to the opposite side of the box, as a frame of periodic images. A particle may thus be selected several times, with different shifts. With `periodicity = false` the positions are taken as given. Particles are selected when their (shifted) initial position lies in the `subbox_range` of the sub-box along every axis.
"""
function subbox_particles(coords_q::AbstractMatrix, coords_x::AbstractMatrix, sim_box::SimBox, (i, j, k);
                          N_sub, pad = 5, periodicity = true)
    L, h, w = sim_box.L, sim_box.L / sim_box.Ni, pad / sim_box.Ni
    ranges = (subbox_range(i, N_sub, L, pad, h), subbox_range(j, N_sub, L, pad, h), subbox_range(k, N_sub, L, pad, h))
    parts = chunks(size(coords_q, 1))
    found = [(Int[], NTuple{3, Float64}[], NTuple{3, Float64}[]) for _ in parts]
    Threads.@threads for c in eachindex(parts)
        local rows, qs, xs = found[c]                   # local: the loop body is a closure over the function's variables
        cand = MMatrix{3, 4, Float64}(undef)            # per axis: up to two candidates (q, x), as columns (q₁, x₁, q₂, x₂)
        ncand = MVector{3, Int}(undef)
        @inbounds for r in parts[c]
            ok = true
            for d in 1:3
                local q, x = Float64(coords_q[r, d]), Float64(coords_x[r, d])
                if periodicity
                    x = unwrap_s(x - q, L) + q                          # final position nearest to the initial one
                    if x < 0                                            # translate into the box
                        q, x = q + L, x + L
                    elseif x > L
                        q, x = q - L, x - L
                    end
                end
                lo, hi = ranges[d]
                n = 0
                if lo < q < hi
                    n += 1; cand[d, 2n - 1], cand[d, 2n] = q, x
                end
                if periodicity                                          # frame: copy to the opposite side of the box
                    if x > (1. - w) * L
                        qc, xc = q - L, x - L
                    elseif x < w * L
                        qc, xc = q + L, x + L
                    else
                        qc = NaN
                    end
                    if lo < qc < hi
                        n += 1; cand[d, 2n - 1], cand[d, 2n] = qc, xc
                    end
                end
                ncand[d] = n
                n == 0 && (ok = false; break)
            end
            ok || continue
            for a in 1:ncand[1], b in 1:ncand[2], e in 1:ncand[3]
                push!(rows, r)
                push!(qs, (cand[1, 2a - 1], cand[2, 2b - 1], cand[3, 2e - 1]))
                push!(xs, (cand[1, 2a], cand[2, 2b], cand[3, 2e]))
            end
        end
    end
    sel_rows = reduce(vcat, (f[1] for f in found))
    sel_q = [t[d] for t in reduce(vcat, (f[2] for f in found)), d in 1:3]
    sel_x = [t[d] for t in reduce(vcat, (f[3] for f in found)), d in 1:3]
    return sel_q, sel_x, sel_rows
end



###############################################################################
# subbox estimators
###############################################################################

"Accept `periodicity` as `:periodic` / `:nonperiodic` (as `PS_DTFE`) or as a Bool; returns a Bool."
function periodic_flag(periodicity)
    #periodicity isa Bool && return periodicity
    periodicity === :periodic && return true
    periodicity === :nonperiodic && return false
    throw(ArgumentError("periodicity must be :periodic or :nonperiodic, got $(repr(periodicity))"))
end

"""
    get_subbox_estimator(coords_q, coords_x, velocities, m, sim_box, (i, j, k); N_sub, pad = 5, periodicity = true)

The estimator of sub-box (i, j, k): the Delaunay tessellation of the particles of the sub-box (see `subbox_particles`), of which the tetrahedra with their Lagrangian centroid in the core of the sub-box are kept.
"""
function get_subbox_estimator(coords_q, coords_x, velocities, m, sim_box, (i, j, k); N_sub, pad = 5, periodicity = true)
    q, x, rows = subbox_particles(coords_q, coords_x, sim_box, (i, j, k); N_sub, pad, periodicity)
    v = isempty(velocities) ? velocities : velocities[rows, :]
    m_sb = m isa Number ? m : m[rows]

    # subbox boundaries
    L = sim_box.L
    lo_c = [i == 0 ? -Inf : i/N_sub*L, j == 0 ? -Inf : j/N_sub*L, k == 0 ? -Inf : k/N_sub*L]
    hi_c = [i == N_sub-1 ? Inf : (i+1)/N_sub*L, j == N_sub-1 ? Inf : (j+1)/N_sub*L, k == N_sub-1 ? Inf : (k+1)/N_sub*L]

    construct = periodicity ? PS_DTFE_wrapped : PS_DTFE_nonperiodic
    construct(q, x, v, m_sb, sim_box; core = (lo_c, hi_c), ids = rows)
end

"Whether the sub-box routines show progress bars: unless the environment variable `JULIA_PROGRESS` is `\"false\"` (as when building the documentation)."
show_progress() = get(ENV, "JULIA_PROGRESS", "true") != "false"

"The sub-boxes (i, j, k), in the order of the loops over i, j and k (k fastest)."
subbox_list(N_sub) = vec([(i, j, k) for k in 0:N_sub-1, j in 0:N_sub-1, i in 0:N_sub-1])

"""
    foreach_batch(f, make, boxes, parallel, prog)

For the sub-boxes `boxes`, in batches of `parallel`: make the estimators of a batch concurrently with `make(ijk)`, then
call `f(est, ijk)` on each of them in the order of `boxes`, and release them before the next batch. At most `parallel`
estimators are held in memory at a time; the results do not depend on `parallel`, since `f` is called in order.
"""
function foreach_batch(f, make, boxes, parallel::Integer, prog)
    parallel >= 1 || throw(ArgumentError("parallel must be at least 1, got $parallel"))
    n = 0
    for batch in Iterators.partition(boxes, parallel)
        update!(prog, n; showvalues = [(:subboxes, "$(n + 1)–$(n + length(batch)) / $(length(boxes))"), (:stage, "constructing estimators")])
        ests = Vector{Any}(undef, length(batch))
        if length(batch) == 1
            ests[1] = make(batch[1])
        else
            @sync for (b, ijk) in enumerate(batch)
                Threads.@spawn ests[b] = make(ijk)
            end
        end
        for (b, ijk) in enumerate(batch)
            n += 1
            update!(prog, n - 1; showvalues = [(:subbox, "$n / $(length(boxes)) $ijk"), (:stage, "evaluating")])
            f(ests[b], ijk)
            ests[b] = nothing
        end
        GC.gc()
    end
    finish!(prog)
end

struct PS_DTFE_subbox
    sim_box::SimBox
    N_sub::Int64
    dir::String
end

"""
    PS_DTFE_subbox(coords_q, coords_x, velocities, m, sim_box; N_sub = 2, pad = 5, periodicity = true, dir = "./ps_dtfe", parallel = 1)
    PS_DTFE_subbox(coords_q, coords_x, m, sim_box; ...)

Construct the N_sub³ sub-box estimators and save them in `dir` (replacing the estimators of an earlier run, and no other
files), for repeated use with `density_grid_sb`, `numberOfStreams_grid_sb` and `velocity_grid_sb`. With `parallel = k`,
k estimators are constructed concurrently, which needs k times the memory of one.
"""
function PS_DTFE_subbox(coords_q::AbstractMatrix, coords_x::AbstractMatrix, velocities::AbstractMatrix, m, sim_box::SimBox;
                 N_sub=2, pad=5, periodicity=:periodic, dir="./ps_dtfe", parallel::Integer = 1)

    periodicity = periodic_flag(periodicity)

    # remove only the estimators of an earlier run, never other files in `dir`
    mkpath(dir)
    for f in readdir(dir)
        startswith(f, "est_") && rm(joinpath(dir, f))
    end

    prog = Progress(N_sub^3; desc = "subboxes: ", showspeed = true, enabled = show_progress())
    make(ijk) = get_subbox_estimator(coords_q, coords_x, velocities, m, sim_box, ijk; N_sub, pad, periodicity)
    foreach_batch(make, subbox_list(N_sub), parallel, prog) do est, (i, j, k)
        serialize(joinpath(dir, "est_$(i)_$(j)_$(k)"), est)
    end

    return PS_DTFE_subbox(sim_box, N_sub, dir)
end

PS_DTFE_subbox(coords_q::AbstractMatrix, coords_x::AbstractMatrix, m, sim_box::SimBox; kwargs...) =
    PS_DTFE_subbox(coords_q, coords_x, zeros(0, 3), m, sim_box; kwargs...)



#= Commented out: sub-box routines that loop over the points, evaluating every point in every sub-box.
   The grid routines below (density_grid_sb, numberOfStreams_grid_sb, velocity_grid_sb) loop over the
   tetrahedra instead and give the same values at the grid points.

###############################################################################
# on-the-fly methods
###############################################################################

function density_sb(points::AbstractArray{<:AbstractVector}, coords_q::AbstractMatrix, coords_x::AbstractMatrix, velocities::AbstractMatrix, m, sim_box::SimBox;
                 N_sub=2, pad=5, periodicity=true)


    field = zeros(Float64, size(points))
    prog  = Progress(N_sub^3; desc = "subboxes: ", showspeed = true, enabled = show_progress())

    n = 0
    for i in 0:N_sub-1, j in 0:N_sub-1, k in 0:N_sub-1
        n += 1
        status(s) = update!(prog, n - 1; showvalues = [(:subbox, "$n / $(N_sub^3) ($i, $j, $k)"), (:stage, s)])

        status("constructing estimator")
        est     = get_subbox_estimator(coords_q, coords_x, velocities, m, sim_box, (i, j, k); N_sub, pad, periodicity)
        
        status("evaluating density")
        field .+= density.(points, Ref(est))

        est = nothing
        GC.gc()
        #@info "block $n" live_GB = Base.gc_live_bytes()/1e9 rss_GB = Sys.maxrss()/1e9

    end
    finish!(prog)
    return field
end

function density_sb(points::AbstractArray{<:AbstractVector}, coords_q::AbstractMatrix, coords_x::AbstractMatrix, m, sim_box::SimBox;
                     kwargs...)
    density_sb(points, coords_q, coords_x, zeros(0,3), m, sim_box; kwargs...)
end

function numberOfStreams_sb(points::AbstractArray{<:AbstractVector}, coords_q::AbstractMatrix, coords_x::AbstractMatrix, velocities::AbstractMatrix, m, sim_box::SimBox;
                 N_sub=2, pad=5, periodicity=true)


    field = zeros(Float64, size(points))
    prog  = Progress(N_sub^3; desc = "subboxes: ", showspeed = true, enabled = show_progress())

    n = 0
    for i in 0:N_sub-1, j in 0:N_sub-1, k in 0:N_sub-1
        n += 1
        status(s) = update!(prog, n - 1; showvalues = [(:subbox, "$n / $(N_sub^3) ($i, $j, $k)"), (:stage, s)])

        status("constructing estimator")
        est     = get_subbox_estimator(coords_q, coords_x, velocities, m, sim_box, (i, j, k); N_sub, pad, periodicity)
        
        status("evaluating number of streams")
        field .+= numberOfStreams.(points, Ref(est))

        est = nothing
        GC.gc()
        #@info "block $n" live_GB = Base.gc_live_bytes()/1e9 rss_GB = Sys.maxrss()/1e9

    end
    finish!(prog)
    return field
end

function numberOfStreams_sb(points::AbstractArray{<:AbstractVector}, coords_q::AbstractMatrix, coords_x::AbstractMatrix, m, sim_box::SimBox;
                     kwargs...)
    numberOfStreams_sb(points, coords_q, coords_x, zeros(0,3), m, sim_box; kwargs...)
end

function velocity_sb(points::AbstractArray{<:AbstractVector}, coords_q::AbstractMatrix, coords_x::AbstractMatrix,
                  velocities::AbstractMatrix, m, sim_box::SimBox; N_sub = 2, pad = 5, periodicity=true)
    

    field = [zeros(0, 3) for _ in points]
    prog  = Progress(N_sub^3; desc = "subboxes: ", showspeed = true, enabled = show_progress())

    n = 0
    for i in 0:N_sub-1, j in 0:N_sub-1, k in 0:N_sub-1
        n += 1
        status(s) = update!(prog, n - 1; showvalues = [(:subbox, "$n / $(N_sub^3) ($i, $j, $k)"), (:stage, s)])

        status("constructing estimator")
        est = get_subbox_estimator(coords_q, coords_x, velocities, m, sim_box, (i, j, k); N_sub, pad, periodicity)
        
        status("evaluating velocity")
        for idx in eachindex(points)
            vs = velocity(points[idx], est)          # (streams in this block, 3), maybe (0, 3)
            isempty(vs) || (field[idx] = vcat(field[idx], vs))
        end

        est = nothing
        GC.gc()
        #@info "block $n" live_GB = Base.gc_live_bytes()/1e9 rss_GB = Sys.maxrss()/1e9
    end
    finish!(prog)
    return field
end

function velocitySum_parts(p::AbstractVector{<:Real}, est::PS_DTFE)
    isempty(est.velocities) && throw(ArgumentError("the estimator was constructed without velocities"))
    x, y, z = query_point(est, p)
    V = est.velocities
    ρsum = 0.
    num  = zeros(3)
    for t in cell_tetrahedra(est.index, x, y, z)
        λ1, λ2, λ3, in = barycentric(est, t, x, y, z)
        in || continue
        ρ = interpolate(est.rho, est, t, λ1, λ2, λ3)
        ρsum += ρ
        for d in 1:3
            num[d] += ρ * interpolate(@view(V[:, d]), est, t, λ1, λ2, λ3)
        end
    end
    return ρsum, num
end

function velocitySum_sb(points::AbstractArray{<:AbstractVector}, coords_q::AbstractMatrix, coords_x::AbstractMatrix,
                        velocities::AbstractMatrix, m, sim_box::SimBox; N_sub = 2, pad = 5, periodicity=true)
    
    
    ρsum = zeros(Float64, size(points))               # denominator: Σρ over all streams and blocks
    vel  = zeros(Float64, size(points)..., 3)         # numerator:   Σρ·v

    prog  = Progress(N_sub^3; desc = "subboxes: ", showspeed = true, enabled = show_progress())
    n = 0
    for i in 0:N_sub-1, j in 0:N_sub-1, k in 0:N_sub-1
        n += 1
        status(s) = update!(prog, n - 1; showvalues = [(:subbox, "$n / $(N_sub^3) ($i, $j, $k)"), (:stage, s)])

        status("constructing estimator")
        est = get_subbox_estimator(coords_q, coords_x, velocities, m, sim_box, (i, j, k); N_sub, pad, periodicity)
        
        status("evaluating velocity")
        for idx in CartesianIndices(points)
            ρ, vp = velocitySum_parts(points[idx], est)
            ρ == 0 && continue                        # no stream of this block at the point
            ρsum[idx] += ρ
            vel[idx, :] .+= vp
        end

        est = nothing                                 # release the estimator before building the next one
        GC.gc()
    end
    finish!(prog)

    for n in CartesianIndices(points)
        vel[n, :] ./= ρsum[n]                         # 0/0 = NaN where no block has a stream
    end
    return vel                                        # (size(points)..., 3)
end
=#



# deformation of velocity ----------------------------------------------------------

"""
    foreach_subbox(f, coords_q, coords_x, velocities, m, sim_box; N_sub = 2, pad = 5, periodicity = true, parallel = 1)
    foreach_subbox(f, ps_dtfe_sb::PS_DTFE_subbox; parallel = 1)

Call `f(est)` on the estimator of every sub-box, in a fixed order, constructing it (or loading it from disk) and
releasing it again, so that at most `parallel` estimators are held in memory at a time. With `parallel = k`, k
estimators are constructed (or loaded) concurrently.
"""
function foreach_subbox(f, coords_q, coords_x, velocities, m, sim_box::SimBox;
                        N_sub = 2, pad = 5, periodicity = :periodic, parallel::Integer = 1)
    periodicity = periodic_flag(periodicity)
    prog = Progress(N_sub^3; desc = "subboxes: ", showspeed = true, enabled = show_progress())
    make(ijk) = get_subbox_estimator(coords_q, coords_x, velocities, m, sim_box, ijk; N_sub, pad, periodicity)
    foreach_batch((est, _) -> f(est), make, subbox_list(N_sub), parallel, prog)
end

function foreach_subbox(f, sb::PS_DTFE_subbox; parallel::Integer = 1)
    prog = Progress(sb.N_sub^3; desc = "subboxes: ", showspeed = true, enabled = show_progress())
    make((i, j, k)) = deserialize(joinpath(sb.dir, "est_$(i)_$(j)_$(k)"))
    foreach_batch((est, _) -> f(est), make, subbox_list(sb.N_sub), parallel, prog)
end

#Commented out: sub-box routines that loop over the points, evaluating every point in every sub-box.
#   The grid routines below (density_grid_sb, numberOfStreams_grid_sb, velocity_grid_sb) loop over the
#   tetrahedra instead and give the same values at the grid points.

# ---- generic per-stream field: concatenates the streams of all blocks ----
# eval(p, est) must return a Vector (one entry per stream), e.g. velocityDivergence
function perstream_sb(eval, points, args...; kwargs...)
    field = [Any[] for _ in points]
    foreach_subbox(args...; kwargs...) do est
        for idx in eachindex(points)
            append!(field[idx], eval(points[idx], est))
        end
    end
    return field
end

# ---- generic density-weighted field: Σρ·f / Σρ over streams and blocks ----
# parts(p, est) must return (ρsum, num), e.g. shear_parts
function weighted_sb(parts, zero_val, points, args...; kwargs...)
    ρsum = zeros(Float64, size(points))
    num  = fill(zero_val, size(points))              # same shape as points, entries of type typeof(zero_val)
    foreach_subbox(args...; kwargs...) do est
        for idx in eachindex(points)
            ρ, nm = parts(points[idx], est)
            ρ == 0 && continue
            ρsum[idx] += ρ
            num[idx]   = num[idx] + nm
        end
    end
    return num ./ ρsum                               # NaN where no block has a stream
end

divergence_sb(points, cq, cx, v, m, sb::SimBox; kw...) = perstream_sb(divergence, points, cq, cx, v, m, sb; kw...)
shear_sb(points, cq, cx, v, m, sb::SimBox; kw...)      = perstream_sb(shear,      points, cq, cx, v, m, sb; kw...)
#velocityShearSq_sb(points, cq, cx, v, m, sb::SimBox; kw...)    = perstream_sb(shearSq,    points, cq, cx, v, m, sb; kw...)
vorticity_sb(points, cq, cx, v, m, sb::SimBox; kw...)  = perstream_sb(vorticity,  points, cq, cx, v, m, sb; kw...)

# density-weighted
divergenceSum_sb(points, cq, cx, v, m, sb::SimBox; kw...) = weighted_sb(divergenceSum_parts, 0.0,                         points, cq, cx, v, m, sb; kw...)
shearSum_sb(points, cq, cx, v, m, sb::SimBox; kw...)      = weighted_sb(shear_parts,         zero(SMatrix{3,3,Float64}),  points, cq, cx, v, m, sb; kw...)
#shearSqSum_sb(points, cq, cx, v, m, sb::SimBox; kw...)    = weighted_sb(shearSq_parts,       0.0,                         points, cq, cx, v, m, sb; kw...)
vorticitySum_sb(points, cq, cx, v, m, sb::SimBox; kw...)  = weighted_sb(vorticity_parts,     zero(SVector{3,Float64}),    points, cq, cx, v, m, sb; kw...)











###############################################################################
# from-estimator methods
###############################################################################

#=
function density_sb(points::AbstractArray{<:AbstractVector}, ps_dtfe_sb::PS_DTFE_subbox)

    field = zeros(Float64, size(points))
    prog  = Progress(ps_dtfe_sb.N_sub^3; desc = "subboxes: ", showspeed = true, enabled = show_progress())

    n = 0
    for i in 0:ps_dtfe_sb.N_sub-1, j in 0:ps_dtfe_sb.N_sub-1, k in 0:ps_dtfe_sb.N_sub-1
        n += 1
        update!(prog, n - 1; showvalues = [(:subbox, "$n / $(ps_dtfe_sb.N_sub^3)  ($i, $j, $k)")])
        #status(s) = update!(prog, n - 1; showvalues = [(:subbox, "$n / $(ps_dtfe_sb.N_sub^3) ($i, $j, $k)"), (:stage, s)])

        #status("get estimator")
        est     = deserialize(ps_dtfe_sb.dir * "/est_$(i)_$(j)_$(k)")
        
        #status("evaluating density")
        field .+= density.(points, Ref(est))

        est = nothing
        GC.gc()
        Sys.islinux() && ccall(:malloc_trim, Cint, (Cint,), 0)
    end
    finish!(prog)
    return field
end

function numberOfStreams_sb(points::AbstractArray{<:AbstractVector}, ps_dtfe_sb::PS_DTFE_subbox)

    field = zeros(Float64, size(points))
    prog  = Progress(ps_dtfe_sb.N_sub^3; desc = "subboxes: ", showspeed = true, enabled = show_progress())

    n = 0
    for i in 0:ps_dtfe_sb.N_sub-1, j in 0:ps_dtfe_sb.N_sub-1, k in 0:ps_dtfe_sb.N_sub-1
        n += 1
        update!(prog, n - 1; showvalues = [(:subbox, "$n / $(ps_dtfe_sb.N_sub^3)  ($i, $j, $k)")])
        #status(s) = update!(prog, n - 1; showvalues = [(:subbox, "$n / $(ps_dtfe_sb.N_sub^3) ($i, $j, $k)"), (:stage, s)])

        #status("get estimator")
        est     = deserialize(ps_dtfe_sb.dir * "/est_$(i)_$(j)_$(k)")
        
        #status("evaluating density")
        field .+= numberOfStreams.(points, Ref(est))

        est = nothing
        GC.gc()
        Sys.islinux() && ccall(:malloc_trim, Cint, (Cint,), 0)
    end
    finish!(prog)
    return field
end

#=
function velocity_sb(points::AbstractArray{<:AbstractVector}, ps_dtfe_sb::PS_DTFE_subbox)
    field = [zeros(0, 3) for _ in points] 
    prog  = Progress(ps_dtfe_sb.N_sub^3; desc = "subboxes: ", showspeed = true, enabled = show_progress())

    n = 0
    for i in 0:ps_dtfe_sb.N_sub-1, j in 0:ps_dtfe_sb.N_sub-1, k in 0:ps_dtfe_sb.N_sub-1
        n += 1
        update!(prog, n - 1; showvalues = [(:subbox, "$n / $(ps_dtfe_sb.N_sub^3)  ($i, $j, $k)")])
        #status(s) = update!(prog, n - 1; showvalues = [(:subbox, "$n / $(ps_dtfe_sb.N_sub^3) ($i, $j, $k)"), (:stage, s)])

        #status("get estimator")
        est     = deserialize(ps_dtfe_sb.dir * "/est_$(i)_$(j)_$(k)")
        
        #status("evaluating density")
        for p_idx in eachindex(points)
            v = velocity(points[p_idx], est)
            isempty(v) || (field[p_idx] = vcat(field[p_idx], v))
        end

        est = nothing
        GC.gc()
    end
    finish!(prog)
    return field
end

function velocitySum_sb(points::AbstractArray{<:AbstractVector}, ps_dtfe_sb::PS_DTFE_subbox)
    ρsum = zeros(Float64, size(points))               # denominator: Σρ over all streams and blocks
    vel  = zeros(Float64, size(points)..., 3)         # numerator:   Σρ·v

    prog  = Progress(ps_dtfe_sb.N_sub^3; desc = "subboxes: ", showspeed = true, enabled = show_progress())

    n = 0
    for i in 0:ps_dtfe_sb.N_sub-1, j in 0:ps_dtfe_sb.N_sub-1, k in 0:ps_dtfe_sb.N_sub-1
        n += 1
        update!(prog, n - 1; showvalues = [(:subbox, "$n / $(ps_dtfe_sb.N_sub^3)  ($i, $j, $k)")])
        #status(s) = update!(prog, n - 1; showvalues = [(:subbox, "$n / $(ps_dtfe_sb.N_sub^3) ($i, $j, $k)"), (:stage, s)])

        #status("get estimator")
        est     = deserialize(ps_dtfe_sb.dir * "/est_$(i)_$(j)_$(k)")
        
        #status("evaluating density")
        for n in CartesianIndices(points)
            ρ, v = velocitySum_parts(points[n], est)
            ρ == 0 && continue                        # no stream of this block at the point
            ρsum[n] += ρ
            vel[n, :] .+= v
        end

        est = nothing                                 # release the estimator before loading the next one
        GC.gc()
    end
    finish!(prog)

    for n in CartesianIndices(points)
        vel[n, :] ./= ρsum[n]                         # 0/0 = NaN where no block has a stream
    end
    return vel                                        # (size(points)..., 3)
end
=#

"""
    velocity_sb(points, ps_dtfe_sb; parallel = 1)

Velocity of every stream at the points, from the sub-box estimators: an array shaped like `points` whose entries are the
`(n, 3)` matrices of the streams of all sub-boxes (zeros(0, 3) where there is none).
"""
function velocity_sb(points::AbstractArray{<:AbstractVector}, sb::PS_DTFE_subbox; kwargs...)
    field = [zeros(0, 3) for _ in points]
    foreach_subbox(sb; kwargs...) do est
        for idx in eachindex(points)
            vs = velocity(points[idx], est)
            isempty(vs) || (field[idx] = vcat(field[idx], vs))
        end
    end
    return field
end

"""
    velocitySum_sb(points, ps_dtfe_sb; parallel = 1)

Density-weighted mean velocity at the points over the streams of all sub-boxes: an array shaped like `points` of
`SVector{3}`, NaN where there is no stream.
"""
velocitySum_sb(points::AbstractArray{<:AbstractVector}, sb::PS_DTFE_subbox; kwargs...) =
    weighted_sb(velocitySum_parts, zero(SVector{3, Float64}), points, sb; kwargs...)


#velocity_sb(points, sb::PS_DTFE_subbox)          = perstream_sb(velocityStreams,   points, sb)
divergence_sb(points, sb::PS_DTFE_subbox) = perstream_sb(divergence, points, sb)
shear_sb(points, sb::PS_DTFE_subbox)     = perstream_sb(shear,     points, sb)
#shearSq_sb(points, sb::PS_DTFE_subbox)   = perstream_sb(shearSq,   points, sb)
vorticity_sb(points, sb::PS_DTFE_subbox) = perstream_sb(vorticity, points, sb)

# ---------- density-weighted: Σρ·f / Σρ over streams and blocks ----------
#velocitySum_sb(points, sb::PS_DTFE_subbox)   = weighted_sb(velocitySum_parts_s, zero(SVector{3, Float64}),   points, sb)
divergenceSum_sb(points, sb::PS_DTFE_subbox) = weighted_sb(divergenceSum_parts, 0.0,                          points, sb)
shearSum_sb(points, sb::PS_DTFE_subbox)      = weighted_sb(shear_parts,         zero(SMatrix{3, 3, Float64}), points, sb)
#shearSqSum_sb(points, sb::PS_DTFE_subbox)    = weighted_sb(shearSq_parts,       0.0,                          points, sb)
vorticitySum_sb(points, sb::PS_DTFE_subbox)  = weighted_sb(vorticity_parts,     zero(SVector{3, Float64}),    points, sb)
=#




###############################################################################
# point queries from the sub-box estimators, on the fly or from a saved PS_DTFE_subbox
# args... is either (ps_dtfe_sb,) or (coords_q, coords_x, velocities, m, sim_box)
###############################################################################

# plain sum over sub-boxes (density, number of streams)
function sum_sb(eval, init, points, args...; kwargs...)
    field = fill(init, size(points))
    foreach_subbox(args...; kwargs...) do est
        for idx in eachindex(points)
            field[idx] += eval(points[idx], est)
        end
    end
    return field
end

# per-stream matrices (n, 3), streams of all sub-boxes stacked
function velocity_sb(points::AbstractArray{<:AbstractVector}, args...; kwargs...)
    field = [zeros(0, 3) for _ in points]
    foreach_subbox(args...; kwargs...) do est
        for idx in eachindex(points)
            vs = velocity(points[idx], est)
            isempty(vs) || (field[idx] = vcat(field[idx], vs))
        end
    end
    return field
end

# Σρ and Σρ·v of one estimator, to be summed over sub-boxes (put this next to shear_parts in the estimator file)
function velocitySum_parts(p::AbstractVector{<:Real}, est::PS_DTFE)
    isempty(est.velocities) && throw(ArgumentError("the estimator was constructed without velocities"))
    x, y, z = query_point(est, p)
    V = est.velocities
    ρsum, num = 0., zero(SVector{3, Float64})
    for t in cell_tetrahedra(est.index, x, y, z)
        λ1, λ2, λ3, in = barycentric(est, t, x, y, z)
        in || continue
        ρ = interpolate(est.rho, est, t, λ1, λ2, λ3)
        ρsum += ρ
        num  += ρ * SVector(interpolate(@view(V[:, 1]), est, t, λ1, λ2, λ3),
                            interpolate(@view(V[:, 2]), est, t, λ1, λ2, λ3),
                            interpolate(@view(V[:, 3]), est, t, λ1, λ2, λ3))
    end
    return ρsum, num
end

const PointArray = AbstractArray{<:AbstractVector}

# scalar fields
density_sb(points::PointArray, args...; kwargs...)         = sum_sb(density, 0.0, points, args...; kwargs...)
numberOfStreams_sb(points::PointArray, args...; kwargs...) = sum_sb(numberOfStreams, 0, points, args...; kwargs...)

# per-stream fields (vectors of streams per point)
divergence_sb(points::PointArray, args...; kwargs...) = perstream_sb(divergence, points, args...; kwargs...)
shear_sb(points::PointArray, args...; kwargs...)      = perstream_sb(shear,      points, args...; kwargs...)
vorticity_sb(points::PointArray, args...; kwargs...)  = perstream_sb(vorticity,  points, args...; kwargs...)

# density-weighted means
velocitySum_sb(points::PointArray, args...; kwargs...)   = weighted_sb(velocitySum_parts,    zero(SVector{3, Float64}),    points, args...; kwargs...)
divergenceSum_sb(points::PointArray, args...; kwargs...) = weighted_sb(divergenceSum_parts,  0.0,                          points, args...; kwargs...)
shearSum_sb(points::PointArray, args...; kwargs...)      = weighted_sb(shear_parts,          zero(SMatrix{3, 3, Float64}), points, args...; kwargs...)
vorticitySum_sb(points::PointArray, args...; kwargs...)  = weighted_sb(vorticity_parts,      zero(SVector{3, Float64}),    points, args...; kwargs...)

# velocity-free on-the-fly form (points, coords_q, coords_x, m, sim_box) for density and streams
for f in (:density_sb, :numberOfStreams_sb)
    @eval $f(points::PointArray, cq::AbstractMatrix, cx::AbstractMatrix, m, sim_box::SimBox; kwargs...) =
        $f(points, cq, cx, zeros(0, 3), m, sim_box; kwargs...)
end


###############################################################################
# fields on regular grids
###############################################################################

#=
## grid specification: a tuple or vector (xs, ys, zs), each a scalar (slice), range or evenly spaced vector

"A scalar becomes a one-point range; a range stays a range; an evenly spaced vector becomes a range."
as_range(x::Real) = range(float(x), float(x); length = 1)
as_range(r::AbstractRange) = r
function as_range(v::AbstractVector{<:Real})
    length(v) > 1 || return range(float(v[1]), float(v[1]); length = 1)
    r = range(float(first(v)), float(last(v)); length = length(v))
    maximum(abs, collect(r) .- v) <= 1e-9 * abs(step(r)) || throw(ArgumentError("grid coordinates must be evenly spaced"))
    return r
end

"""
    grid_axes(grid)

Split `grid = (xs, ys, zs)` (a tuple or a vector of three coordinates) into the three ranges and a flag per axis telling
whether it was given as a scalar (these axes are dropped from the results unless `squeeze = false`).
"""
function grid_axes(grid)
    length(grid) == 3 || throw(ArgumentError("grid must hold three coordinates (xs, ys, zs), got $(length(grid))"))
    xs, ys, zs = grid
    return as_range(xs), as_range(ys), as_range(zs), (xs isa Real, ys isa Real, zs isa Real)
end

"Drop the singleton axes of A that correspond to scalar coordinates (`sc`), if any."
function squeeze_axes(A, sc)
    dims = Tuple(d for d in 1:3 if sc[d])
    return isempty(dims) ? A : dropdims(A; dims)
end

maybe_squeeze(A::Nothing, sc, squeeze) = nothing
maybe_squeeze(A, sc, squeeze) = squeeze ? squeeze_axes(A, sc) : A
=#

## grids from the sub-box estimators

"""
    rasterise_sb(grid, coords_q, coords_x, m, sim_box; N_sub = 2, pad = 5, periodicity = true, threads = true,
                 density_type = Float64, streams_type = Int, parallel = 1, squeeze = true)
    rasterise_sb(grid, ps_dtfe_sb::PS_DTFE_subbox; threads = true, density_type = Float64, streams_type = Int, parallel = 1, squeeze = true)

Density and number of streams on the regular grid `grid = (xs, ys, zs)` (a tuple or vector; each entry a range, an evenly
spaced vector, or a scalar for a slice), as arrays indexed `[ix, iy, iz]`, from the sub-box estimators: the tetrahedra of
every sub-box are rasterised into the same grid (see `rasterise!`), holding one estimator in memory at a time. Equal at every
grid point to the sum over the sub-boxes of the point queries `density` and `numberOfStreams` of the sub-box estimators.

Axes given as a scalar are dropped from the result (`squeeze = false` keeps them as singleton axes), so that
`density_grid_sb((L/4, ys, zs), sb)` is an `(ny, nz)` matrix.

The grid takes `sizeof(density_type) + sizeof(streams_type)` bytes per point; `density_type = Float32` and `streams_type = UInt16` (at most 65535 streams) reduce it from 16 to 6 bytes. Pass `nothing` for an array that is not needed. With `parallel = k`, k sub-box estimators are constructed (or loaded) concurrently, which needs k times the memory of one; the result does not depend on k. The same keywords apply to `density_grid_sb`, `numberOfStreams_grid_sb` and `velocity_grid_sb`.
"""
function rasterise_sb(grid::Union{Tuple, AbstractVector}, args...; threads = true, squeeze = true,
                      density_type = Float64, streams_type = Int, kwargs...)
    xs, ys, zs, sc = grid_axes(grid)
    dims = (length(xs), length(ys), length(zs))
    ρ  = density_type === nothing ? nothing : zeros(density_type, dims)
    ns = streams_type === nothing ? nothing : zeros(streams_type, dims)
    foreach_subbox(args...; kwargs...) do est
        rasterise!(ρ, ns, est, xs, ys, zs; threads)
    end
    return maybe_squeeze(ρ, sc, squeeze), maybe_squeeze(ns, sc, squeeze)
end

rasterise_sb(grid::Union{Tuple, AbstractVector}, coords_q::AbstractMatrix, coords_x::AbstractMatrix, m, sim_box::SimBox; kwargs...) =
    rasterise_sb(grid, coords_q, coords_x, zeros(0, 3), m, sim_box; kwargs...)

"""
    density_grid_sb(grid, coords_q, coords_x, m, sim_box; N_sub = 2, pad = 5, periodicity = true, threads = true, density_type = Float64, squeeze = true)
    density_grid_sb(grid, ps_dtfe_sb::PS_DTFE_subbox; threads = true, density_type = Float64, squeeze = true)

Density on the regular grid `grid = (xs, ys, zs)`, as an array indexed `[ix, iy, iz]` (scalar axes dropped, see `rasterise_sb`); equal at every grid point to the sum of `density` over the sub-box estimators, but computed by rasterising the tetrahedra of every sub-box. Only the density grid is allocated.
"""
density_grid_sb(grid::Union{Tuple, AbstractVector}, args...; kwargs...) =
    rasterise_sb(grid, args...; streams_type = nothing, kwargs...)[1]

"""
    numberOfStreams_grid_sb(grid, coords_q, coords_x, m, sim_box; N_sub = 2, pad = 5, periodicity = true, threads = true, streams_type = Int, squeeze = true)
    numberOfStreams_grid_sb(grid, ps_dtfe_sb::PS_DTFE_subbox; threads = true, streams_type = Int, squeeze = true)

Number of streams on the regular grid `grid = (xs, ys, zs)`, as an array indexed `[ix, iy, iz]` (scalar axes dropped, see `rasterise_sb`); equal at every grid point to the sum of `numberOfStreams` over the sub-box estimators. Only the stream grid is allocated.
"""
numberOfStreams_grid_sb(grid::Union{Tuple, AbstractVector}, args...; kwargs...) =
    rasterise_sb(grid, args...; density_type = nothing, kwargs...)[2]


"""
    fill_velocity!(field, est, xs, ys, zs; threads = true)

Append the velocity (an `SVector{3}`) of every stream of the estimator at the grid points to the vectors
`field[ix, iy, iz]`, which grow as needed.
"""
function fill_velocity!(field, est::PS_DTFE, xs, ys, zs; threads = true)
    isempty(est.velocities) && throw(ArgumentError("the estimator was constructed without velocities"))
    V, L = est.velocities, est.L
    images = default_images(est)
    foreach_raster_tet(est, xs, ys, zs; threads, images) do t, v, zr, o, E, B, coords, wrapped
        @inbounds c = ntuple(a -> SVector(V[v[a], 1], V[v[a], 2], V[v[a], 3]), 4)
        raster_visit!(xs, ys, zs, zr, o, E, B, L, coords, wrapped; images) do ix, iy, iz, λ1, λ2, λ3
            @inbounds push!(field[ix, iy, iz], c[1] + λ1 * (c[2] - c[1]) + λ2 * (c[3] - c[1]) + λ3 * (c[4] - c[1]))
        end
    end
    return nothing
end

"""
    fill_deformation!(f, field, est, xs, ys, zs; threads = true)

Append `f(J)` of every stream of the estimator (J = its velocity gradient) at the grid points to the vectors
`field[ix, iy, iz]`, which grow as needed.
"""
function fill_deformation!(f, field, est::PS_DTFE, xs, ys, zs; threads = true)
    isempty(est.velocities) && throw(ArgumentError("the estimator was constructed without velocities"))
    V, L = est.velocities, est.L
    images = default_images(est)
    foreach_raster_tet(est, xs, ys, zs; threads, images) do t, v, zr, o, E, B, coords, wrapped
        val = f(velocity_gradient(V, v, B))                 # constant on the tetrahedron
        raster_visit!(xs, ys, zs, zr, o, E, B, L, coords, wrapped; images) do ix, iy, iz, λ1, λ2, λ3
            @inbounds push!(field[ix, iy, iz], val)
        end
    end
    return nothing
end

"An array of empty vectors with element type T, one per grid point."
function empty_field(::Type{T}, dims) where {T}
    field = Array{Vector{T}, 3}(undef, dims)
    for I in eachindex(field)
        field[I] = T[]
    end
    return field
end

"The `(n, 3)` matrix with the vectors `vs` as rows."
function rows_matrix(vs::Vector{<:SVector{3}})
    M = Matrix{Float64}(undef, length(vs), 3)
    @inbounds for (r, p) in enumerate(vs), d in 1:3
        M[r, d] = p[d]
    end
    return M
end

"""
    velocity_grid_sb(grid, coords_q, coords_x, velocities, m, sim_box; N_sub = 2, pad = 5, periodicity = true,
                     parallel = 1, threads = true, squeeze = true)
    velocity_grid_sb(grid, ps_dtfe_sb::PS_DTFE_subbox; parallel = 1, threads = true, squeeze = true)

Velocity of every stream on the grid `(xs, ys, zs)` from the sub-box estimators, as an array with the shape of the grid
whose entry at each grid point is the `(n, 3)` matrix of the streams of all sub-boxes (as `velocity_sb`, up to the order
of the streams); `zeros(0, 3)` where there is no stream. Scalar axes are dropped unless `squeeze = false`. One pass over
the sub-boxes, each estimator held in memory once; the streams are collected in growing vectors and converted to matrices
at the end.
"""
function velocity_grid_sb(grid::GridSpec, args...; threads = true, squeeze = true, kwargs...)
    xs, ys, zs, sc = grid_axes(grid)
    dims = (length(xs), length(ys), length(zs))
    streams = empty_field(SVector{3, Float64}, dims)
    foreach_subbox(args...; kwargs...) do est
        fill_velocity!(streams, est, xs, ys, zs; threads)
    end
    field = Array{Matrix{Float64}, 3}(undef, dims)
    for I in eachindex(field)
        field[I] = rows_matrix(streams[I])
        streams[I] = SVector{3, Float64}[]                  # release the vector as soon as it is converted
    end
    return maybe_squeeze(field, sc, squeeze)
end

"""
    deformation_grid_sb(f, T, grid, args...; threads = true, squeeze = true, kwargs...)

For every grid point, the vector (element type `T`) of `f(J)` over the streams of all sub-boxes, in one pass over the
sub-boxes. `args...` is either `(ps_dtfe_sb,)` or `(coords_q, coords_x, velocities, m, sim_box)`. Used by
`divergence_grid_sb`, `shear_grid_sb` and `vorticity_grid_sb`.
"""
function deformation_grid_sb(f, ::Type{T}, grid::GridSpec, args...; threads = true, squeeze = true, kwargs...) where {T}
    xs, ys, zs, sc = grid_axes(grid)
    dims = (length(xs), length(ys), length(zs))
    field = empty_field(T, dims)
    foreach_subbox(args...; kwargs...) do est
        fill_deformation!(f, field, est, xs, ys, zs; threads)
    end
    return maybe_squeeze(field, sc, squeeze)
end

"""
    divergence_grid_sb(grid, ps_dtfe_sb; parallel = 1, threads = true, squeeze = true)
    divergence_grid_sb(grid, coords_q, coords_x, velocities, m, sim_box; N_sub = 2, pad = 5, periodicity = true, parallel = 1, ...)

∇·v of every stream on the grid `(xs, ys, zs)` from the sub-box estimators: an array with the shape of the grid whose
entries are the vectors of the streams of all sub-boxes (as `divergence_sb`, up to the order of the streams).
"""
divergence_grid_sb(grid::GridSpec, args...; kwargs...) = deformation_grid_sb(tr, Float64, grid, args...; kwargs...)

"""
    shear_grid_sb(grid, ps_dtfe_sb; ...)

Shear tensor of every stream on the grid: entries are vectors of 3×3 `SMatrix` (as `shear_sb`).
"""
shear_grid_sb(grid::GridSpec, args...; kwargs...) =
    deformation_grid_sb(shear_tensor, SMatrix{3, 3, Float64, 9}, grid, args...; kwargs...)

"""
    vorticity_grid_sb(grid, ps_dtfe_sb; ...)

Vorticity ω = ∇×v of every stream on the grid: entries are vectors of `SVector{3}` (as `vorticity_sb`).
"""
vorticity_grid_sb(grid::GridSpec, args...; kwargs...) =
    deformation_grid_sb(vorticity_vector, SVector{3, Float64}, grid, args...; kwargs...)

"""
    weighted_grid_sb(tetdata, value, zero_val, grid, args...; threads = true, squeeze = true, kwargs...)

Σρ f / Σρ over the streams of all sub-boxes at every grid point, in one pass over the sub-boxes. `args...` is either
`(ps_dtfe_sb,)` or `(coords_q, coords_x, velocities, m, sim_box)`. Used by `velocitySum_grid_sb` and the other sums.
"""
function weighted_grid_sb(tetdata, value, zero_val, grid::GridSpec, args...; threads = true, squeeze = true, kwargs...)
    xs, ys, zs, sc = grid_axes(grid)
    dims = (length(xs), length(ys), length(zs))
    num, ρsum = fill(zero_val, dims), zeros(Float64, dims)
    foreach_subbox(args...; kwargs...) do est
        weighted_grid!(num, ρsum, tetdata, value, est, xs, ys, zs; threads)
    end
    return maybe_squeeze(num ./ ρsum, sc, squeeze)          # NaN where no sub-box has a stream
end

"""
    velocitySum_grid_sb(grid, ps_dtfe_sb; parallel = 1, threads = true, squeeze = true)
    velocitySum_grid_sb(grid, coords_q, coords_x, velocities, m, sim_box; N_sub = 2, pad = 5, periodicity = true, parallel = 1, ...)

Density-weighted mean velocity of the streams of all sub-boxes on the grid `(xs, ys, zs)`: an array with the shape of the
grid whose entries are `SVector{3}`, NaN where there is no stream. Scalar axes are dropped unless `squeeze = false`.
"""
velocitySum_grid_sb(grid::GridSpec, args...; kwargs...) =
    weighted_grid_sb(corner_velocities, interpolate_velocity, zero(SVector{3, Float64}), grid, args...; kwargs...)

"Density-weighted mean ∇·v on the grid, from the sub-boxes: a `Float64` array with the shape of the grid."
divergenceSum_grid_sb(grid::GridSpec, args...; kwargs...) =
    weighted_grid_sb(constant_data(tr), constant_value, 0.0, grid, args...; kwargs...)

"Density-weighted mean shear tensor on the grid, from the sub-boxes: an array of 3×3 `SMatrix`."
shearSum_grid_sb(grid::GridSpec, args...; kwargs...) =
    weighted_grid_sb(constant_data(shear_tensor), constant_value, zero(SMatrix{3, 3, Float64, 9}), grid, args...; kwargs...)

"Density-weighted mean vorticity on the grid, from the sub-boxes: an array of `SVector{3}`."
vorticitySum_grid_sb(grid::GridSpec, args...; kwargs...) =
    weighted_grid_sb(constant_data(vorticity_vector), constant_value, zero(SVector{3, Float64}), grid, args...; kwargs...)
