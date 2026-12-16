```@meta
CurrentModule = PhaseSpaceDTFE
```

# Tutorial

This tutorial estimates the density, the number of streams and the velocity fields of a *GADGET-4* simulation with 64³ particles. The package offers two implementations:

* the **plain implementation** keeps one estimator of the whole box in memory. It suits simulations up to about 256³ particles and offers the most.
* the **sub-box implementation** cuts the box into sub-boxes and holds one sub-box estimator at a time. It suits larger simulations, 512³ particles and beyond, whose estimator exceeds the memory of the machine.

Both evaluate the same ten fields, at scattered points or on a regular grid, and give the same values.

## Which function to use

| | scattered points | regular grid |
|---|---|---|
| plain, up to about 256³ particles | `density(p, ps_dtfe)` | `density_grid(grid, ps_dtfe)` |
| sub-boxes, built on the fly | `density_sb(points, coords_q, coords_x, m, sim_box)` | `density_grid_sb(grid, coords_q, coords_x, m, sim_box)` |
| sub-boxes, saved to disk | `density_sb(points, ps_dtfe_sb)` | `density_grid_sb(grid, ps_dtfe_sb)` |

Every other field follows the same pattern: `velocity`, `velocity_grid`, `velocity_sb` and `velocity_grid_sb`, and so on. A grid gives a field most efficiently. The grid functions rasterise the tetrahedra instead of locating every grid point, and return the point queries at the grid points, bit for bit. The point queries suit scattered points, such as the centres of haloes.

## Loading the data

The estimators take the initial (*Lagrangian*) positions `coords_q`, the final (*Eulerian*) positions `coords_x` and the velocities `vels` as `Float64` matrices of size `(N, 3)`, with one row per particle and the rows in the same order. The particle mass `m` is a single number, or a vector of length `N` when the particle masses differ.

```@example tutorial1
using HDF5, Statistics, PhaseSpaceDTFE
import Plots   # imported, as Plots also exports a function `density`

Ni = 64
L  = 100.
sim_box = SimBox(L, Ni)

function load_data(file)
    fid = h5open(file, "r")
    pos = convert.(Float64, read(fid["PartType1"]["Coordinates"]))
    vel = convert.(Float64, read(fid["PartType1"]["Velocities"]))
    ids = read(fid["PartType1"]["ParticleIDs"])
    time = read_attribute(fid["Header"], "Time")
    close(fid)

    ordering = sortperm(ids)
    return (copy(pos[:,ordering]'), copy(vel[:,ordering]'), time)
end

function load_mass(file)
    f = h5open(file, "r")
    read_attribute(f["Header"], "MassTable")[2]  # particle type 1
end

m = load_mass("../../test/data/snapshot_000.hdf5")
(coords_q, _, _) = load_data("../../test/data/snapshot_000.hdf5")
(coords_x, vels, _) = load_data("../../test/data/snapshot_002.hdf5")
nothing
```

## Plain implementation

### The estimator

`PS_DTFE` tessellates the initial positions in the periodic box, computes the density at every particle from the volumes of the evolved tetrahedra around it, and builds a cell index for the point location:

```@example tutorial1
ps_dtfe = PS_DTFE(coords_q, coords_x, vels, m, sim_box)
nothing
```

Without the velocities, `PS_DTFE(coords_q, coords_x, m, sim_box)` gives the density and the number of streams only. The construction takes a few seconds for 64³ particles and needs about 1.1 kB of memory per particle: 0.3 GB for 64³ particles, 2.3 GB for 128³ and 18 GB for 256³. With `compact = true` the estimator needs a third of that (see [Options](@ref)). Beyond this size, turn to the [Sub-box implementation](@ref).

### Point queries

The point queries evaluate one point at a time, taken modulo the box:

```@example tutorial1
p = [L/2, L/2, L/2]
density(p, ps_dtfe), numberOfStreams(p, ps_dtfe)
```

In a multistream region, `velocity()` returns the velocity of every stream, one row per stream. `velocitySum()` gives the mean of these velocities, weighted with the density of the streams, and reduces to `velocity()` in a single-stream region:

```@example tutorial1
velocity(p, ps_dtfe)
```

```@example tutorial1
velocitySum(p, ps_dtfe)
```

With `single_stream = true` as the third argument, `velocity()` returns `[NaN NaN NaN]` unless exactly one stream passes. The function `PhaseSpaceDTFE.inSimplices()` (not exported) returns the indices of the tetrahedra that contain a point, and `ps_dtfe.simplices[i, :]` holds the rows of the particles at their corners.

### Fields on a grid

A grid `grid = (xs, ys, zs)` holds one entry per axis: a range, an evenly spaced vector or a number. Every axis has its own spacing, extent and number of points. A number fixes the coordinate, which gives a slice in any orientation, and drops its axis from the result unless we pass `squeeze = false` (a range with one point, such as `L/2:L/2`, keeps its axis too). The result is an array indexed `[ix, iy, iz]`.

The slice `x = L/2` of the density and the number of streams:

```@example tutorial1
Range = 0:0.2:100.
density_field  = density_grid((L/2, Range, Range), ps_dtfe)            # a (501, 501) matrix
nstreams_field = numberOfStreams_grid((L/2, Range, Range), ps_dtfe)
Plots.plot(
    Plots.heatmap(Range, Range, log10.(density_field), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="log10 density"),
    Plots.heatmap(Range, Range, nstreams_field, aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), clim=(1, 7), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="number of streams");
    layout = (1, 2), size = (1100, 450))
```

The traditional Delaunay tessellation field estimator follows when we pass the final positions in place of the initial ones. It tessellates the particles where they end up, and misses the streams:

```@example tutorial1
dtfe = PS_DTFE(coords_x, coords_x, vels, m, sim_box)
Plots.heatmap(Range, Range, log10.(density_grid((L/2, Range, Range), dtfe)), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="log10 density, DTFE")
```

A grid may extend beyond the box, and a slab with a different spacing along each axis gives, for example, the mean density through a layer 20 Mpc thick:

```@example tutorial1
xs, ys, zs = -10:0.2:100., -10:0.4:100., 40:1.:60.
slab = density_grid((xs, ys, zs), ps_dtfe)                                # an array of size (551, 276, 21)
slab_mean = dropdims(sum(slab; dims = 3); dims = 3) ./ length(zs)
Plots.heatmap(ys, xs, log10.(slab_mean), aspect_ratio=:equal, xlims=(-10, L), ylims=(-10, L), c=:lighttemperaturemap, xlabel="y [Mpc]", ylabel="x [Mpc]", title="mean density for 40 < z < 60 Mpc")
```

Threads split the z-planes of a grid. Start Julia with `julia -t auto` to use them. Grid values are point samples of the estimator. Near caustics the density concentrates in thin multistream regions, so the grid integral of the density converges to the total mass only as the grid refines, while the integral of the estimator equals the total mass exactly.

### Velocities and their gradients

`velocity_grid` gives the `(n, 3)` matrix of the stream velocities at every grid point, and `velocitySum_grid` the density-weighted mean, a 3-vector. At the grid point of the slice with the most streams:

```@example tutorial1
Range = 0:0.5:100.
slice = (L/2, Range, Range)
V = velocity_grid(slice, ps_dtfe)
nmax, I = findmax(size.(V, 1))
nmax, V[I], velocitySum_grid(slice, ps_dtfe)[I]
```

The velocity gradient of every stream stays constant within its tetrahedron. Its divergence, shear and vorticity come per stream (`divergence_grid`, `shear_grid`, `vorticity_grid`) or as density-weighted means (`divergenceSum_grid`, `shearSum_grid`, `vorticitySum_grid`). The means in the slice, with the norms ``|\omega|`` and ``|\sigma| = (\sigma_{ij}\sigma_{ij})^{1/2}``:

```@example tutorial1
divergence_field = divergenceSum_grid(slice, ps_dtfe)
vorticity_norm   = sqrt.(sum.(abs2, vorticitySum_grid(slice, ps_dtfe)))
shear_norm       = sqrt.(sum.(abs2, shearSum_grid(slice, ps_dtfe)))
Plots.plot(
    Plots.heatmap(Range, Range, divergence_field, aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="mean ∇·v"),
    Plots.heatmap(Range, Range, log10.(vorticity_norm), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="log10 |mean ω|"),
    Plots.heatmap(Range, Range, log10.(shear_norm), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="log10 |mean σ|");
    layout = (1, 3), size = (1500, 450))
```

Shell crossing generates vorticity, so a continuous flow carries none in single-stream regions. The estimator interpolates the particle velocities linearly, and its single-stream vorticity reflects the discreteness of the particles. The median vorticity in the single- and multistream regions of the slice:

```@example tutorial1
single = numberOfStreams_grid(slice, ps_dtfe) .== 1
median(filter(isfinite, vorticity_norm[single])), median(filter(isfinite, vorticity_norm[.!single]))
```

### The ten fields

| field | value at a point | entry of a grid |
|---|---|---|
| `density` | density, summed over the streams | `Float64` |
| `numberOfStreams` | number of streams | `Int` |
| `velocity` | velocity of every stream | `(n, 3)` matrix |
| `divergence` | ``\nabla \cdot v`` of every stream | vector of `Float64` |
| `shear` | traceless shear tensor of every stream | vector of 3×3 matrices |
| `vorticity` | vorticity ``\omega = \nabla \times v`` of every stream | vector of 3-vectors |
| `velocitySum` | density-weighted mean velocity | 3-vector |
| `divergenceSum` | density-weighted mean ``\nabla \cdot v`` | `Float64` |
| `shearSum` | density-weighted mean shear tensor | 3×3 matrix |
| `vorticitySum` | density-weighted mean vorticity | 3-vector |

The per-stream fields list the streams in the order of the tetrahedra, which differs between a point query and a grid, while the set of streams agrees. The weighted means turn `NaN` where no stream passes.

### Options

`PS_DTFE` accepts the following keyword arguments:

* `tessellation`: the tessellation of the initial positions.
  * `:delaunay` (default): the periodic Delaunay tessellation, for lattice, glass or other initial conditions. The positions are tessellated together with their periodic images within a frame of width `pad * L` (by default four mean particle spacings). A small `jitter` (default `1e-5` mean particle spacings) splits degenerate configurations, such as an exact lattice, consistently across the periodic images. TetGen tessellates `slabs` slabs of the box concurrently (by default one per thread).
  * `:kuhn`: the Kuhn (Freudenthal) split of the particle lattice, for lattice initial conditions with `Ni`³ particles. Every cube of the lattice splits into the six tetrahedra that share its main diagonal, so every particle has the same star of 24 tetrahedra, and the estimator reproduces affine maps exactly. The lattice site of every particle follows from its initial position, so the rows may come in any order.
* `vertex_density`: the density at the particles.
  * `:mass` (default): ``\rho_i = 4 m_i / V(W_i)``, from the Eulerian volume of the star ``W_i`` of the particle. Valid for any particle masses.
  * `:lagrangian`: ``\rho_i = \bar\rho\, V_L(W_i) / V(W_i)``, with the Lagrangian volume ``V_L`` of the star. It assumes a uniform initial density and then holds exactly, also when the stars differ in size (glass initial conditions, the Delaunay tessellation) or the masses vary with the resolution (zoom simulations). Recommended with `:delaunay`.
  For the Kuhn split with equal masses both choices coincide, and both conserve the total mass.
* `G`: the number of cells per side of the search index (default `Ni`). A larger `G` speeds up the point queries at the cost of memory.
* `compact = true`: the estimator recomputes the first corner and the inverse edge matrix of every tetrahedron at every query instead of storing them. It gives identical results at a third of the memory, with slower point queries.
* `periodicity`: `:periodic` (default) or `:nonperiodic`, see below.

```@example tutorial1
kuhn = PS_DTFE(coords_q, coords_x, vels, m, sim_box; tessellation = :kuhn)
Range = 0:0.2:100.
Plots.heatmap(Range, Range, log10.(density_grid((L/2, Range, Range), kuhn)), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="log10 density, Kuhn split")
```

### Without periodic boundaries

With `periodicity = :nonperiodic` (or `PS_DTFE_nonperiodic`), the estimator tessellates the initial positions without periodic images, and takes query points as given, not modulo the box. The final positions are taken at the periodic image nearest to the initial positions, so a particle that truly moves more than L/2 along an axis lands at the wrong image. The estimator drops the thin tetrahedra on the convex hull of the initial positions (with two corners more than three lattice spacings apart along an axis), unless we pass `drop_simplices = false`. The tetrahedra cover the convex hull of the particles, so the density vanishes between the hull and the faces of the box. With `vertex_density = :mass` the densities near the hull come out high, and `vertex_density = :lagrangian` avoids this bias. Away from the faces the estimator equals the periodic one:

```@example tutorial1
nonperiodic = PS_DTFE(coords_q, coords_x, vels, m, sim_box; periodicity = :nonperiodic)
density(p, nonperiodic), density(p, ps_dtfe)
```

## Sub-box implementation

A simulation with 512³ or 1024³ particles has a tessellation too large to keep in memory. The sub-box functions, which end in `_sb`, cut the box into `N_sub`³ sub-boxes and treat one sub-box at a time. Every sub-box takes its particles with a frame of `pad` lattice spacings (default 5) and their periodic images, and keeps the tetrahedra whose centroid lies in its core. The sub-box estimators together reproduce the estimator of the whole box. With `parallel = k` the functions handle k sub-boxes concurrently, at k times the memory of one, and the results do not depend on k.

The sub-box functions obtain the sub-box estimators in one of two ways:

* **on the fly**, from the particles `(coords_q, coords_x, vels, m, sim_box)`. Every sub-box estimator is built, evaluated and released in turn. This needs no disk space, but repeats the construction at every call. Use it to evaluate a field once.
* **from disk**, from the estimators that `PhaseSpaceDTFE.PS_DTFE_subbox` built once and saved to a directory. Every call reads the estimators back, which takes much less time than building them. Use it to evaluate several fields, grids or point sets of the same simulation.

Both ways evaluate scattered points (`density_sb` and so on) or a grid (`density_grid_sb` and so on), with the grids of the plain implementation. `density` and `numberOfStreams` need no velocities, so for these the particles also come as `(coords_q, coords_x, m, sim_box)`.

### On the fly

The keyword `N_sub` sets the number of sub-boxes per side. The density on a three-dimensional grid, built with one and with two sub-boxes at a time:

```@example tutorial1
N_sub, parallel = 2, 2
Range = -10:1.:100.
grid = (Range, Range, Range)
density_one   = density_grid_sb(grid, coords_q, coords_x, m, sim_box; N_sub, parallel = 1)
density_field = density_grid_sb(grid, coords_q, coords_x, m, sim_box; N_sub, parallel)
density_field == density_one
```

The velocity fields take the velocities as well, as in `velocitySum_grid_sb(grid, coords_q, coords_x, vels, m, sim_box; N_sub, parallel)`. The keyword `periodicity = :nonperiodic` builds the sub-boxes without periodic boundaries:

```@example tutorial1
density_sb([p], coords_q, coords_x, m, sim_box; N_sub, periodicity = :nonperiodic)[1]
```

### From disk

`PhaseSpaceDTFE.PS_DTFE_subbox` builds the sub-box estimators and saves them to the directory `dir`. The returned object stands in for the particles in every sub-box function:

```@example tutorial1
ps_dtfe_sb = PhaseSpaceDTFE.PS_DTFE_subbox(coords_q, coords_x, vels, m, sim_box; N_sub, parallel, dir = mktempdir())
nothing
```

The grids:

```@example tutorial1
Range = 0:0.2:100.
density_field = density_grid_sb((L/2, Range, Range), ps_dtfe_sb; parallel)
number_field  = numberOfStreams_grid_sb((L/2, Range, Range), ps_dtfe_sb; parallel)
Plots.plot(
    Plots.heatmap(Range, Range, log10.(density_field), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="log10 density"),
    Plots.heatmap(Range, Range, number_field, aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), clim=(1, 7), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="number of streams");
    layout = (1, 2), size = (1100, 450))
```

The points take any array of points. They equal the grid at the same points, and at the centre of the box they reproduce the plain estimator:

```@example tutorial1
Range_check = 0:2.:100.
points = [[L/2, y, z] for y in Range_check, z in Range_check]
density_sb(points, ps_dtfe_sb; parallel) ≈ density_grid_sb((L/2, Range_check, Range_check), ps_dtfe_sb; parallel)
```

```@example tutorial1
density_sb([p], ps_dtfe_sb)[1], density(p, ps_dtfe)
```

The velocity fields work the same way. `velocity_grid_sb` collects the streams of all sub-boxes, and the spread of the x-velocity between the streams vanishes in single-stream regions:

```@example tutorial1
Range = 0:0.5:100.
slice = (L/2, Range, Range)
V = velocity_grid_sb(slice, ps_dtfe_sb; parallel)
vx_mean = getindex.(velocitySum_grid_sb(slice, ps_dtfe_sb; parallel), 1)
vx_spread = [isempty(M) ? NaN : maximum(M[:, 1]) - minimum(M[:, 1]) for M in V]
Plots.plot(
    Plots.heatmap(Range, Range, vx_mean, aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="mean vx [km/s]"),
    Plots.heatmap(Range, Range, vx_spread, aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="spread of vx between streams [km/s]");
    layout = (1, 2), size = (1100, 450))
```

The velocity gradients follow from `divergence_grid_sb`, `shearSum_grid_sb`, `vorticitySum_grid_sb` and so on, as in the plain implementation.

### Large grids

A fine three-dimensional grid of a large simulation itself takes much memory. `PhaseSpaceDTFE.rasterise_sb` returns the density and the number of streams together, and `Float32` densities and `UInt16` stream counts take 6 instead of 16 bytes per grid point:

```@example tutorial1
Range = -10:1.:100.
density_field, number_field = PhaseSpaceDTFE.rasterise_sb((Range, Range, Range), ps_dtfe_sb; parallel, density_type = Float32, streams_type = UInt16)
Plots.heatmap(Range, Range, log10.(density_field[length(Range) ÷ 2, :, :]), aspect_ratio=:equal, xlims=(-10, L), ylims=(-10, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]")
```

A three-dimensional view of the density needs volume rendering, which GLMakie provides (CairoMakie cannot draw volumes). A maximum-intensity projection shows the densest point along every line of sight, so its colour range comes from these maxima. A range from the voxels themselves would saturate the image:

```julia
import GLMakie
GLMakie.activate!()

Range3D = range(0, L, length = 257)[1:end-1]                         # the periodic cell [0, L)³
ρ̄ = m * Ni^3 / L^3
δlog = log10.(density_grid_sb((Range3D, Range3D, Range3D), ps_dtfe_sb; parallel, density_type = Float32) ./ ρ̄)
vmin, vmax = quantile(vec(maximum(δlog; dims = 3)), (0.02, 0.998))
extent = (first(Range3D), last(Range3D))

fig = GLMakie.Figure(size = (1000, 750))
ax = GLMakie.Axis3(fig[1, 1]; title = "N-body density field (sub-boxes)", aspect = :equal,
                   limits = (0, L, 0, L, 0, L), xlabel = "x [Mpc]", ylabel = "y [Mpc]", zlabel = "z [Mpc]")
vol = GLMakie.volume!(ax, extent, extent, extent, δlog; colormap = :lighttemperaturemap, algorithm = :mip,
                      colorrange = (vmin, vmax), interpolate = true)
GLMakie.Colorbar(fig[1, 2], vol; label = "log₁₀ ρ/ρ̄ (maximum along the line of sight)")
display(GLMakie.Screen(), fig)                                        # an interactive window
```

![Three-dimensional density field](assets/figures/density_3d.png)
