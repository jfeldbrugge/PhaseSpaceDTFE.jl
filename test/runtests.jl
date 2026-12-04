ENV["JULIA_PROGRESS"] = "false"   # no progress bars of the sub-box routines in the test log

using PhaseSpaceDTFE
using Test, Random, HDF5, LinearAlgebra
const P = PhaseSpaceDTFE

"Integral of the estimator over the box, Σ_t V_t ⟨ρ⟩_t, over the tetrahedra (each stored once)."
integral(est) = sum(axes(est.simplices, 1)) do t
    v = est.simplices[t, :]
    abs(det(P.tet_edges(est.positions, v..., est.L))) / 6 * sum(est.rho[v]) / 4
end

"Lattice of N³ particles in a box of size L, offset by `offset` lattice spacings, rows in random order."
function lattice(N, L; offset = 0.5, rng = MersenneTwister(1))
    h = L / N
    q = [((i - 1 + offset) * h, (j - 1 + offset) * h, (k - 1 + offset) * h) for i in 1:N, j in 1:N, k in 1:N]
    Q = permutedims(reduce(hcat, [collect(p) for p in vec(q)]))
    return Q[randperm(rng, N^3), :]
end

@testset verbose = true "PhaseSpaceDTFE.jl" begin

    @testset "N-body simulation" begin
        ## set up simulation box
        Ni = 64
        L  = 100.
        sim_box = SimBox(L, Ni)

        ## load data
        function load_data(file)
            fid = h5open(file, "r")
            pos = convert.(Float64, read(fid["PartType1"]["Coordinates"]))
            vel = convert.(Float64, read(fid["PartType1"]["Velocities"]))
            ids = read(fid["PartType1"]["ParticleIDs"])
            close(fid)

            ordering = sortperm(ids)
            return (copy(pos[:, ordering]'), copy(vel[:, ordering]'))
        end

        function load_mass(file)
            f = h5open(file, "r")
            read_attribute(f["Header"], "MassTable")[2]  # particle type 1
        end

        data = joinpath(@__DIR__, "data")
        m = load_mass(joinpath(data, "snapshot_000.hdf5"))
        (coords_q, _) = load_data(joinpath(data, "snapshot_000.hdf5"))
        (coords_x, vels) = load_data(joinpath(data, "snapshot_002.hdf5"))
        M = m * Ni^3
        centre = [L/2., L/2., L/2.]

        ## DTFE: the estimator on the final positions alone
        dtfe = PS_DTFE(coords_x, coords_x, vels, m, sim_box)
        @test density(centre, dtfe) ≈ 6.626781014509928        # as PhaseSpaceDTFE v1
        @test numberOfStreams(centre, dtfe) == 1
        @test integral(dtfe) ≈ M

        ## PS-DTFE
        ps_dtfe = PS_DTFE(coords_q, coords_x, vels, m, sim_box)
        @test ps_dtfe.tessellation == :delaunay
        @test density([5., 7., 4.], ps_dtfe) ≈ 1.5741253121052377
        @test numberOfStreams([5., 7., 4.], ps_dtfe) == 1
        @test density(centre, ps_dtfe) ≈ 18.340397513345412
        @test numberOfStreams(centre, ps_dtfe) == 3
        @test size(velocity(centre, ps_dtfe)) == (3, 3)
        @test all(isnan, velocity(centre, ps_dtfe, true))
        @test vec(velocitySum(centre, ps_dtfe)) ≈ [14.209633852250965, -323.07651752343077, 190.00828416161292]
        @test length(P.inSimplices(centre, ps_dtfe)) == 3
        @test density(centre .+ [L, -2L, 3L], ps_dtfe) ≈ density(centre, ps_dtfe)   # points are taken modulo the box
        @test integral(ps_dtfe) ≈ M

        ## PS_DTFE_periodic without velocities gives the same densities (the other call forms: "defaults and call signatures")
        p = [L/4., L/4., L/4.]
        @test density(p, PS_DTFE_periodic(coords_q, coords_x, m, sim_box)) ≈ density(p, ps_dtfe)

        ## density and number of streams in a slice
        Range = 0:5.:100.
        density_field = [density([L/2., y, z], ps_dtfe) for y in Range, z in Range]
        number_field = [numberOfStreams([L/2., y, z], ps_dtfe) for y in Range, z in Range]
        @test all(>(0), density_field)
        @test all(isodd, number_field)

        ## density and number of streams on a grid that extends beyond the box equal the point queries
        Range = -10:5.:100.
        grid = (Range, Range, Range)
        density_field = density_grid(grid, ps_dtfe)
        number_field = numberOfStreams_grid(grid, ps_dtfe)
        @test density_field ≈ [density([x, y, z], ps_dtfe) for x in Range, y in Range, z in Range]
        @test number_field == [numberOfStreams([x, y, z], ps_dtfe) for x in Range, y in Range, z in Range]
        @test density_grid((L/2, Range, Range), ps_dtfe) ≈ [density([L/2, y, z], ps_dtfe) for y in Range, z in Range]   # a slice
        @test density_grid(grid, ps_dtfe; threads = false) ≈ density_field

        ## the Kuhn split of the Lagrangian lattice
        kuhn = PS_DTFE_periodic(coords_q, coords_x, vels, m, sim_box; tessellation = :kuhn)
        @test kuhn.tessellation == :kuhn
        @test density(centre, kuhn) ≈ 18.890736143434097
        @test numberOfStreams(centre, kuhn) == 3
        @test integral(kuhn) ≈ M
        @test density_grid(grid, kuhn) ≈ [density([x, y, z], kuhn) for x in Range, y in Range, z in Range]

        ## without periodic boundaries: equal to the periodic estimator away from the faces of the box
        nonperiodic = PS_DTFE(coords_q, coords_x, vels, m, sim_box; periodicity = :nonperiodic)
        for p in ([5., 7., 4.], centre, [L/4., L/4., L/4.])
            @test density(p, nonperiodic) ≈ density(p, ps_dtfe)
            @test numberOfStreams(p, nonperiodic) == numberOfStreams(p, ps_dtfe)
            @test velocitySum(p, nonperiodic) ≈ velocitySum(p, ps_dtfe)
        end
        @test !nonperiodic.periodicity && ps_dtfe.periodicity && nonperiodic.images == :none
        @test density(centre, PS_DTFE_nonperiodic(coords_q, coords_x, m, sim_box)) ≈ density(centre, nonperiodic)
        # grids equal the point queries, also where matter has crossed a face of the box
        @test density([95., 5., 5.], nonperiodic) == 0 < density([95., 5., 5.], ps_dtfe)
        @test density_grid(grid, nonperiodic) ≈ [density([x, y, z], nonperiodic) for x in Range, y in Range, z in Range]
        @test numberOfStreams_grid(grid, nonperiodic) == [numberOfStreams([x, y, z], nonperiodic) for x in Range, y in Range, z in Range]
        @test_throws ArgumentError PS_DTFE(coords_q, coords_x, m, sim_box; periodicity = :open)
        @test_throws ArgumentError PS_DTFE(coords_q, coords_x, m, sim_box; periodicity = :nonperiodic, tessellation = :kuhn)

        ## sub-boxes, built once and saved: the grids equal the summed point queries of the sub-box estimators, for any
        ## `parallel` (building from the particles on the fly: "sub-box grids" below)
        Range = -10:10.:100.
        grid = (Range, Range, Range)
        sb = P.PS_DTFE_subbox(coords_q, coords_x, vels, m, sim_box; N_sub = 2, dir = mktempdir(), parallel = 2)
        pts = [[x, y, z] for x in Range, y in Range, z in Range]
        ρpts, npts = zeros(size(pts)), zeros(Int, size(pts))
        P.foreach_subbox(sb) do est
            ρpts .+= density.(pts, Ref(est)); npts .+= numberOfStreams.(pts, Ref(est))
        end
        ρsb, nsb = P.rasterise_sb(grid, sb)
        @test ρsb ≈ ρpts && nsb == npts
        @test density_sb(pts, sb) == ρpts && numberOfStreams_sb(pts, sb) == npts
        @test density_grid_sb(grid, sb; parallel = 4) == ρsb
        # the sub-boxes agree with the estimator of the whole box, up to nearly degenerate cells that the two split differently
        @test count(isapprox.(ρsb, density_grid(grid, ps_dtfe); rtol = 1e-9)) > 0.95 * length(ρsb)
    end

    N, L, m = 12, 1.0, 2.0
    box = SimBox(L, N)
    q = lattice(N, L)
    ρ̄ = m * N^3 / L^3
    pts = [[0.013, 0.977, 0.5013], [0.5013, 0.4987, 0.2511], [0.731, 0.264, 0.919], [0.998, 0.002, 0.4997], [1.37, -0.41, 2.08]]

    @testset "lattice and Kuhn triangulation" begin
        site = P.lattice_sites(q .+ 0.2 * (L / N) .* (rand(MersenneTwister(2), N^3, 3) .- 0.5), box)
        @test sort(vec(site)) == 1:N^3
        tets = P.lattice_tetrahedra(site)
        @test size(tets) == (6N^3, 4)
        @test all(count(==(i), tets) == 24 for i in 1:N^3)
        @test_throws ArgumentError P.lattice_sites(q[1:end - 1, :], box)
    end

    @testset "exact for translations and shears, also after several wraps" begin
        shift = [2.3, -3.6, 0.7] .* L
        maps = [("translation", q .+ shift'),
                ("shear 0.2 L", hcat(q[:, 1] .+ 0.2L .* sin.(2π .* q[:, 3] ./ L), q[:, 2], q[:, 3])),
                ("shear 0.6 L", hcat(q[:, 1], q[:, 2] .+ 0.6L .* sin.(2π .* q[:, 1] ./ L), q[:, 3]))]   # edges stay < L/2
        for (name, x) in maps, wrapped in (false, true)
            X = wrapped ? mod.(x, L) : x
            est = PS_DTFE_periodic(q, X, m, box; tessellation = :kuhn)   # every particle has the same star
            @test all(density(p, est) ≈ ρ̄ for p in pts)
            @test all(numberOfStreams(p, est) == 1 for p in pts)
        end
    end

    @testset "velocities" begin
        v = hcat(q[:, 2], 2 .* q[:, 3], -q[:, 1])                 # linear velocity field (y, 2z, -x), single stream
        est = PS_DTFE_periodic(q, q, v, m, box)
        p = [0.3013, 0.4521, 0.6017]
        @test vec(velocity(p, est)) ≈ [p[2], 2p[3], -p[1]]
        @test vec(velocitySum(p, est)) ≈ [p[2], 2p[3], -p[1]]
        @test size(P.inSimplices(p, est)) == (1,)
        @test velocity(p, est, true) ≈ reshape([p[2], 2p[3], -p[1]], 1, 3)
    end

    @testset "multistream: grids equal point queries, mass is conserved" begin
        # shell crossing around x = L/2, where 1 + 2πA cos(2πq/L) < 0 for A > 1/2π
        x = hcat(q[:, 1] .+ 0.25L .* sin.(2π .* q[:, 1] ./ L), q[:, 2] .+ 0.05L .* sin.(2π .* q[:, 3] ./ L), q[:, 3])
        est = PS_DTFE_periodic(q, x, m, box)
        @test maximum(numberOfStreams(p, est) for p in ([0.49, 0.3, 0.7], [0.51, 0.62, 0.2])) == 3
        xs, ys, zs = range(-0.11, 1.07, length = 23), range(0.003, 0.997, length = 17), range(-0.5, 0.6, length = 13)
        ρg, ng = P.rasterise((xs, ys, zs), est)
        @test ρg ≈ [density([a, b, c], est) for a in xs, b in ys, c in zs]
        @test ng == [numberOfStreams([a, b, c], est) for a in xs, b in ys, c in zs]
        @test density_grid((xs, ys, zs), est; threads = false) ≈ ρg
        # a scalar coordinate gives a slice, whose axis is dropped unless squeeze = false
        @test density_grid((xs, ys, 0.37), est) ≈ [density([a, b, 0.37], est) for a in xs, b in ys]
        @test size(density_grid((xs, ys, 0.37), est; squeeze = false)) == (length(xs), length(ys), 1)
        @test density_grid((xs, ys, 0.37:0.37), est)[:, :, 1] == density_grid((xs, ys, 0.37), est)   # a range keeps its axis
        # an evenly spaced vector acts as a range; an uneven one is refused
        @test density_grid([collect(xs), ys, zs], est) ≈ ρg
        @test_throws ArgumentError density_grid(([0.0, 0.1, 0.3], ys, zs), est)
        @test_throws ArgumentError density_grid((xs, ys), est)
        # grid points on the faces of the box and on the planes of the lattice, where the planes of the grid graze
        # corners and edges of the tetrahedra: still equal to the point queries, bit for bit
        kuhn = PS_DTFE_periodic(q, x, m, box; tessellation = :kuhn)
        for e in (est, kuhn), g in ((1.0, range(0, 1, length = 25), range(0, 1, length = 25)),
                                    (range(0, 1, length = 13), 0.5L / N, range(-1, 1, length = 49)))
            a, b, c, _ = P.grid_axes(g)
            ρf, nf = P.rasterise(g, e; squeeze = false)
            @test nf == [numberOfStreams([u, v, w], e) for u in a, v in b, w in c]
            @test ρf == [density([u, v, w], e) for u in a, v in b, w in c]
        end
        # the integral of the estimator over the box, Σ_t V_t ⟨ρ⟩_t, is the total mass
        M = sum(axes(est.simplices, 1)) do t
            v = est.simplices[t, :]
            abs(P.det(P.tet_edges(est.positions, v..., L))) / 6 * sum(est.rho[v]) / 4
        end
        @test M ≈ m * N^3
    end

    @testset "exact cell index, compact storage" begin
        x = hcat(q[:, 1] .+ 0.25L .* sin.(2π .* q[:, 1] ./ L), q[:, 2] .+ 0.05L .* sin.(2π .* q[:, 3] ./ L), q[:, 3])
        est = PS_DTFE_periodic(q, x, m, box; G = 7, tessellation = :kuhn)
        rng = MersenneTwister(5)
        probe = [L .* rand(rng, 3) for _ in 1:3000]
        # the index finds every tetrahedron that contains a point, compared with testing all tetrahedra
        all_tets = 1:size(est.simplices, 1)
        @test all(sort(P.inSimplices(p, est)) == [t for t in all_tets if P.barycentric(est, t, mod.(p, L)...)[4]] for p in probe[1:300])
        # the overlap test is exact up to the margin: fewer references than bounding-box binning
        @test length(est.index.tets) < sum(all_tets) do t
            o, E = P.frame(est.xt, est.corners, t, L)
            c = (o, o + E[:, 1], o + E[:, 2], o + E[:, 3])
            lo, hi = min.(c...), max.(c...)
            prod(floor.(Int, hi ./ (L / 7)) .- floor.(Int, lo ./ (L / 7)) .+ 1)
        end
        # every Lagrangian tetrahedron is stored once
        rows(A) = sort([sort(collect(r)) for r in eachrow(A)])
        @test rows(est.simplices) == rows(P.lattice_tetrahedra(P.lattice_sites(q, box)))
        @test size(est.simplices) == (6N^3, 4) && size(est.positions) == (N^3, 3) && est.positions ≈ x
        # compact storage gives identical results
        cmp = PS_DTFE_periodic(q, x, m, box; G = 7, tessellation = :kuhn, compact = true)
        @test size(cmp.geometry, 2) == 0
        @test all(density(p, cmp) === density(p, est) && numberOfStreams(p, cmp) == numberOfStreams(p, est) for p in probe)
        xs = range(-0.11, 1.07, length = 15)
        @test density_grid((xs, xs, xs), cmp) == density_grid((xs, xs, xs), est)
        @test density_grid((xs, xs, xs), est) == [density([a, b, c], est) for a in xs, b in xs, c in xs]   # bit for bit
    end

    @testset "Delaunay tessellation, for glass initial conditions" begin
        rng = MersenneTwister(3)
        glass = q .+ 0.3 * (L / N) .* (rand(rng, N^3, 3) .- 0.5)            # irregular, non-lattice initial positions
        tets, VL = P.periodic_delaunay(glass, L)
        @test sum(VL) ≈ L^3                                                # the tetrahedra tile the periodic box
        @test sort(unique(vec(tets))) == 1:N^3
        lat = P.periodic_delaunay(q, L)[1]                                 # degenerate case: an exact lattice
        @test sum(P.periodic_delaunay(q, L)[2]) ≈ L^3
        for (name, x) in (("translation", glass .+ [2.3, -3.6, 0.7]' .* L), ("translation of the lattice", q .+ [0.4, 1.3, -2.2]' .* L))
            Q = startswith(name, "translation of") ? q : glass
            est = PS_DTFE_periodic(Q, mod.(x, L), m, box; tessellation = :delaunay, vertex_density = :lagrangian)
            @test est.tessellation == :delaunay
            @test all(density(p, est) ≈ ρ̄ for p in pts)                    # exact for a uniform initial density
            @test all(numberOfStreams(p, est) == 1 for p in pts)
        end
        # with :mass the vertex densities scatter for irregular stars, but the total mass is conserved
        est = PS_DTFE_periodic(glass, glass, m, box; tessellation = :delaunay)
        @test !all(density(p, est) ≈ ρ̄ for p in pts)
        M = sum(axes(est.simplices, 1)) do t
            v = est.simplices[t, :]
            abs(P.det(P.tet_edges(est.positions, v..., L))) / 6 * sum(est.rho[v]) / 4
        end
        @test M ≈ m * N^3
        # velocities, grids and the streaming grid with the Delaunay tessellation
        v = hcat(glass[:, 2], 2 .* glass[:, 3], -glass[:, 1])
        est = PS_DTFE_periodic(glass, glass, v, m, box; tessellation = :delaunay, vertex_density = :lagrangian)
        p = [0.3013, 0.4521, 0.6017]
        @test vec(velocity(p, est)) ≈ [p[2], 2p[3], -p[1]]
        x = hcat(glass[:, 1] .+ 0.25L .* sin.(2π .* glass[:, 1] ./ L), glass[:, 2], glass[:, 3])
        est = PS_DTFE_periodic(glass, x, m, box; tessellation = :delaunay, vertex_density = :lagrangian)
        xs, ys, zs = range(-0.11, 1.07, length = 19), range(0.003, 0.997, length = 13), range(-0.5, 0.6, length = 11)
        ρg, ng = P.rasterise((xs, ys, zs), est)
        @test ρg ≈ [density([a, b, c], est) for a in xs, b in ys, c in zs]
        @test ng == [numberOfStreams([a, b, c], est) for a in xs, b in ys, c in zs]
        @test maximum(ng) >= 3
    end

    @testset "without periodic boundaries" begin
        glass = q .+ 0.3 * (L / N) .* (rand(MersenneTwister(5), N^3, 3) .- 0.5)
        tets, VL = P.delaunay(glass)
        tets, VL, _ = P.drop_long_tets(glass, tets, VL, 3L / N)
        inner = [[0.5013, 0.4987, 0.2511], [0.431, 0.564, 0.619], [0.31, 0.72, 0.45]]       # away from the faces of the box
        # under a translation, :lagrangian gives the mean density over the volume covered by the tetrahedra
        est = PS_DTFE_nonperiodic(glass, glass .+ 0.01L, m, box; vertex_density = :lagrangian)
        @test all(density(p, est) ≈ m * N^3 / sum(VL) for p in inner)
        @test all(numberOfStreams(p, est) == 1 for p in inner)
        # displacements are taken modulo the box
        @test density(inner[1], PS_DTFE_nonperiodic(glass, mod.(glass .+ 0.01L, L), m, box)) ≈
              density(inner[1], PS_DTFE_nonperiodic(glass, glass .+ 0.01L, m, box))
        v = hcat(glass[:, 2], 2 .* glass[:, 3], -glass[:, 1])
        est = PS_DTFE(glass, glass, v, m, box; periodicity = :nonperiodic)
        @test vec(velocity(inner[2], est)) ≈ [inner[2][2], 2inner[2][3], -inner[2][1]]
        # grids equal the point queries for a flow that crosses the faces of the box
        x = hcat(glass[:, 1] .+ 0.25L .* sin.(2π .* glass[:, 1] ./ L) .+ 0.1L, glass[:, 2] .- 0.07L, glass[:, 3])
        est = PS_DTFE_nonperiodic(glass, x, m, box)
        xs, ys, zs = range(-0.11, 1.07, length = 19), range(0.003, 0.997, length = 13), range(-0.5, 0.6, length = 11)
        ρg, ng = P.rasterise((xs, ys, zs), est)
        @test ρg ≈ [density([a, b, c], est) for a in xs, b in ys, c in zs]
        @test ng == [numberOfStreams([a, b, c], est) for a in xs, b in ys, c in zs]
        @test maximum(ng) >= 3
    end

    @testset "particles of different mass" begin
        rng = MersenneTwister(4)
        glass = q .+ 0.3 * (L / N) .* (rand(rng, N^3, 3) .- 0.5)
        x = hcat(q[:, 1] .+ 0.25L .* sin.(2π .* q[:, 1] ./ L), q[:, 2], q[:, 3])
        xg = hcat(glass[:, 1] .+ 0.25L .* sin.(2π .* glass[:, 1] ./ L), glass[:, 2], glass[:, 3])
        masses = m .* (0.5 .+ rand(rng, N^3))
        integral(est) = sum(axes(est.simplices, 1)) do t
            v = est.simplices[t, :]
            abs(P.det(P.tet_edges(est.positions, v..., L))) / 6 * sum(est.rho[v]) / 4
        end
        for (Q, X, tess) in ((q, x, :kuhn), (glass, xg, :delaunay)), mode in (:mass, :lagrangian)
            est = PS_DTFE_periodic(Q, X, masses, box; tessellation = tess, vertex_density = mode)
            @test integral(est) ≈ sum(masses)                              # the total mass is conserved
        end
        # :mass is linear in the masses
        e1 = PS_DTFE_periodic(q, x, masses, box)
        e2 = PS_DTFE_periodic(q, x, 3 .* masses, box)
        @test all(density(p, e2) ≈ 3density(p, e1) for p in pts)
        # zoom-like initial conditions: masses proportional to the Lagrangian star volume represent a uniform density,
        # which :lagrangian recovers exactly under a translation
        VL = P.periodic_delaunay(glass, L)[2]; tets = P.periodic_delaunay(glass, L)[1]
        W = zeros(N^3); for t in axes(tets, 1), c in tets[t, :]; W[c] += VL[t]; end
        zoom = sum(masses) .* W ./ sum(W)
        est = PS_DTFE_periodic(glass, glass .+ 1.3L, zoom, box; tessellation = :delaunay, vertex_density = :lagrangian)
        @test all(density(p, est) ≈ sum(zoom) / L^3 for p in pts)
        xs, ys, zs = range(0, 1, length = 9), range(0, 1, length = 7), range(0, 1, length = 5)
        @test density_grid((xs, ys, zs), e1) ≈ [density([a, b, c], e1) for a in xs, b in ys, c in zs]
        @test_throws ArgumentError PS_DTFE_periodic(q, x, masses[1:end - 1], box)
        @test_throws ArgumentError PS_DTFE_periodic(q, x, -1.0, box)
    end

    @testset "sub-box grids" begin
        glass = q .+ 0.3 * (L / N) .* (rand(MersenneTwister(6), N^3, 3) .- 0.5)
        x = hcat(glass[:, 1] .+ 0.25L .* sin.(2π .* glass[:, 1] ./ L) .+ 0.07L, glass[:, 2], glass[:, 3])   # crosses the faces
        xs, ys, zs = range(-0.13, 1.11, length = 15), range(0.002, 0.998, length = 11), 0.37:0.37          # a slice in z
        for periodicity in (:periodic, :nonperiodic)
            ests = [P.get_subbox_estimator(glass, x, zeros(0, 3), m, box, (i, j, k); N_sub = 2, periodicity = periodicity == :periodic)
                    for i in 0:1, j in 0:1, k in 0:1]
            pts = [[a, b, c] for a in xs, b in ys, c in zs]
            ρ, n = P.rasterise_sb((xs, ys, zs), glass, x, m, box; N_sub = 2, periodicity)
            @test ρ ≈ sum(density.(pts, Ref(e)) for e in ests) && n == sum(numberOfStreams.(pts, Ref(e)) for e in ests)
            @test density_sb(pts, glass, x, m, box; N_sub = 2, periodicity) ≈ ρ
            @test density_grid_sb((xs, ys, zs), glass, x, m, box; N_sub = 2, periodicity, parallel = 4) == ρ
            @test numberOfStreams_grid_sb((xs, ys, zs), glass, x, m, box; N_sub = 2, periodicity, streams_type = UInt16) == n
            @test density_grid_sb((xs, ys, 0.37), glass, x, m, box; N_sub = 2, periodicity) == ρ[:, :, 1]   # scalar: squeezed
        end
        @test_throws ArgumentError density_grid_sb((xs, ys, zs), glass, x, m, box; N_sub = 2, periodicity = true)
    end

    # The four variants of every field: point query, grid, sub-box points (_sb) and sub-box grid (_grid_sb).
    # the streams at a point, sorted, to compare per-stream fields up to the order of the streams
    streams(M::AbstractMatrix) = sortslices(M, dims = 1)
    streams(v::AbstractVector) = sort([s isa Number ? [s] : collect(vec(s)) for s in v])
    # equal up to round-off, or both NaN where there is no stream
    same(a, b) = (all(isnan, a) && all(isnan, b)) || isapprox(a, b; atol = 1e-10)
    flat(a) = a isa Number ? [a] : vec(collect(a))

    @testset "velocity and deformation: grids equal the point queries" begin
        # linear velocity field (y, 2z, -x): J = [0 1 0; 0 0 2; -1 0 0], ∇·v = 0, ω = (-2, 1, -1), σ = (J + Jᵀ)/2
        vl = hcat(q[:, 2], 2 .* q[:, 3], -q[:, 1])
        lin = PS_DTFE_periodic(q, q, vl, m, box)
        g = (range(0.213, 0.791, length = 5), range(0.237, 0.773, length = 5), range(0.271, 0.829, length = 5))   # off the faces
        @test all(d -> length(d) == 1 && abs(d[1]) < 1e-12, divergence_grid(g, lin))
        @test all(w -> length(w) == 1 && w[1] ≈ [-2, 1, -1], vorticity_grid(g, lin))
        @test all(σ -> isapprox(σ[1], [0 0.5 -0.5; 0.5 0 1; -0.5 1 0]; atol = 1e-12), shear_grid(g, lin))
        @test all(abs.(divergenceSum_grid(g, lin)) .< 1e-12)
        @test all(I -> velocitySum_grid(g, lin)[I] ≈ [g[2][I[2]], 2g[3][I[3]], -g[1][I[1]]], CartesianIndices(velocitySum_grid(g, lin)))
        # multistream: every stream equals the point queries, bit for bit; the means equal the *Sum point queries
        x = hcat(q[:, 1] .+ 0.25L .* sin.(2π .* q[:, 1] ./ L), q[:, 2] .+ 0.05L .* sin.(2π .* q[:, 3] ./ L), q[:, 3])
        v = hcat(x[:, 1] .- q[:, 1] .+ 0.2 .* sin.(2π .* q[:, 2]), 0.3 .* q[:, 3], -0.2 .* q[:, 1])
        est = PS_DTFE_periodic(q, x, v, m, box)
        xs, ys, zs = range(-0.11, 1.07, length = 13), range(0.003, 0.997, length = 9), range(-0.5, 0.6, length = 7)
        grid = (xs, ys, zs)
        pts = [[a, b, c] for a in xs, b in ys, c in zs]
        @test maximum(numberOfStreams_grid(grid, est)) >= 3
        for (fgrid, fpoint) in ((velocity_grid, velocity), (divergence_grid, divergence), (shear_grid, shear), (vorticity_grid, vorticity))
            G = fgrid(grid, est)
            @test size(G) == size(pts) && all(streams(G[I]) == streams(fpoint(pts[I], est)) for I in eachindex(pts))
        end
        @test velocity_grid(grid, est)[1] isa Matrix{Float64}
        for (fgrid, fpoint) in ((velocitySum_grid, velocitySum), (divergenceSum_grid, divergenceSum), (shearSum_grid, shearSum), (vorticitySum_grid, vorticitySum))
            G = fgrid(grid, est)
            @test all(same(flat(G[I]), flat(fpoint(pts[I], est))) for I in eachindex(pts))
        end
        # no stream outside the box of a non-periodic estimator: NaN means, empty per-stream entries
        outside = (-0.5, ys, zs)
        nonperiodic = PS_DTFE_nonperiodic(q, x, v, m, box)
        @test all(isnan, divergenceSum_grid(outside, nonperiodic)) && all(s -> all(isnan, s), velocitySum_grid(outside, nonperiodic))
        @test all(isempty, divergence_grid(outside, nonperiodic)) && all(V -> size(V) == (0, 3), velocity_grid(outside, nonperiodic))
        # slices
        @test size(velocity_grid((xs, ys, 0.37), est)) == (length(xs), length(ys))
        @test isequal(vorticitySum_grid((0.37, ys, zs), est), vorticitySum_grid((0.37, ys, zs), est; squeeze = false)[1, :, :])
        @test_throws ArgumentError velocity_grid(grid, PS_DTFE_periodic(q, x, m, box))   # no velocities
    end

    @testset "velocity and deformation: sub-boxes equal the sub-box point queries" begin
        x = hcat(q[:, 1] .+ 0.25L .* sin.(2π .* q[:, 1] ./ L), q[:, 2] .+ 0.05L .* sin.(2π .* q[:, 3] ./ L), q[:, 3])
        v = hcat(x[:, 1] .- q[:, 1] .+ 0.2 .* sin.(2π .* q[:, 2]), 0.3 .* q[:, 3], -0.2 .* q[:, 1])
        xs, ys, zs = range(-0.11, 1.07, length = 13), range(0.003, 0.997, length = 9), range(-0.5, 0.6, length = 7)
        grid = (xs, ys, zs)
        pts = [[a, b, c] for a in xs, b in ys, c in zs]
        ests = [P.get_subbox_estimator(q, x, v, m, box, (i, j, k); N_sub = 2) for i in 0:1, j in 0:1, k in 0:1]
        sb = P.PS_DTFE_subbox(q, x, v, m, box; N_sub = 2, dir = mktempdir())
        # per stream: the streams of all sub-boxes, from the grid and from the points, saved or on the fly
        for (fgrid, fsb, fpoint) in ((velocity_grid_sb, velocity_sb, velocity), (divergence_grid_sb, divergence_sb, divergence),
                                     (shear_grid_sb, shear_sb, shear), (vorticity_grid_sb, vorticity_sb, vorticity))
            G, S = fgrid(grid, sb), fsb(pts, sb)
            all_streams(p) = streams(reduce(vcat, (streams(fpoint(p, e)) for e in ests)))
            @test all(streams(G[I]) == all_streams(pts[I]) for I in eachindex(pts))
            @test all(streams(S[I]) == all_streams(pts[I]) for I in eachindex(pts))
        end
        @test maximum(size.(velocity_grid_sb(grid, sb), 1)) >= 3
        # density-weighted means: Σρf / Σρ over the streams of all sub-boxes
        for (fgrid, fsb, parts) in ((velocitySum_grid_sb, velocitySum_sb, P.velocitySum_parts), (divergenceSum_grid_sb, divergenceSum_sb, P.divergenceSum_parts),
                                    (shearSum_grid_sb, shearSum_sb, P.shear_parts), (vorticitySum_grid_sb, vorticitySum_sb, P.vorticity_parts))
            G, S = fgrid(grid, sb), fsb(pts, sb)
            mean(p) = (ρn = [parts(p, e) for e in ests]; sum(last.(ρn)) / sum(first.(ρn)))
            @test all(same(flat(G[I]), flat(mean(pts[I]))) for I in eachindex(pts))
            @test all(same(flat(S[I]), flat(G[I])) for I in eachindex(pts))
        end
        # on the fly, with any `parallel`, equal to the saved sub-boxes
        @test isequal(velocitySum_grid_sb(grid, q, x, v, m, box; N_sub = 2, parallel = 2), velocitySum_grid_sb(grid, sb))
        @test isequal(divergence_sb(pts, q, x, v, m, box; N_sub = 2), divergence_sb(pts, sb))
        @test size(shearSum_grid_sb((xs, 0.5, zs), sb)) == (length(xs), length(zs))
    end

    @testset "defaults and call signatures" begin
        x = q .+ 0.01L
        est = PS_DTFE_periodic(q, x, m, box)
        @test est.tessellation == :delaunay && est.images == :all          # periodic Delaunay tessellation by default
        @test PS_DTFE(q, x, m, box).tessellation == :delaunay
        @test P.PS_DTFE_nonperiodic(q, x, m, box).images == :none
        @test density(pts[2], PS_DTFE_periodic(q, x, zero(x), m, box; vertex_density = :lagrangian)) ≈ ρ̄
        @test density(pts[2], PS_DTFE_periodic(q, x, m, box; G = 5, vertex_density = :lagrangian)) ≈ ρ̄
    end
end
