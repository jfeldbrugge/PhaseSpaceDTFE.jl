```@meta
CurrentModule = PhaseSpaceDTFE
```

# Tutorial

In this tutorial, we demonstrate the usage of the *PhaseSpaceDTFE.jl* package to estimate the density and velocity fields from a *GADGET-4* simulation with 64³ particles.

We start by importing the relevant libraries and loading the data:

```@example tutorial1
using HDF5, Statistics, PhaseSpaceDTFE
import Plots   # imported, as Plots also exports a function `density`

## set up simulation box
Ni = 64
L  = 100.
sim_box = SimBox(L, Ni)   ## need this for estimator creation

## load data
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

The particle coordinates and velocities are `Float64` matrices of size `(N, 3)`, with one row per particle and the rows of `coords_q`, `coords_x` and `vels` in the same order. The particle mass `m` is a single number, or a vector of length `N` for simulations whose particle masses differ.

## Prequel: Delaunay Tessellation Field Estimator

Before going through the PS-DTFE method, we demonstrate the traditional DTFE method by calling the PS-DTFE code on the final (*Eulerian*) particle positions only.

```@example tutorial1
## construct estimator
dtfe = PS_DTFE(coords_x, coords_x, vels, m, sim_box)

## evaluate density field
Range = 0:0.2:100.
density_field = [density([L/2., y, z], dtfe) for y in Range, z in Range]
Plots.heatmap(Range, Range, log10.(density_field), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]")
```

## Phase-Space Delaunay Tessellation Field Estimator

The estimator is constructed once from the initial (*Lagrangian*) and final (*Eulerian*) positions, `coords_q` and `coords_x`, and the velocities `vels`:

```@example tutorial1
## construct estimator
ps_dtfe = PS_DTFE(coords_q, coords_x, vels, m, sim_box)

## if want to ignore velocities
# ps_dtfe = PS_DTFE(coords_q, coords_x, m, sim_box)
nothing
```

`PS_DTFE` tessellates the initial positions in the periodic box, computes the density at every particle from the volumes of the evolved tetrahedra around it, and builds a cell index for the point location. This takes a few seconds for a 64³ simulation and needs about 1.1 kB of memory per particle (0.3 GB for 64³ particles, about 2.3 GB for 128³).

We now evaluate the density field with the `density()`-function:

```@example tutorial1
# evaluate density field
density_field = [density([L/2., y, z], ps_dtfe) for y in Range, z in Range]
Plots.heatmap(Range, Range, log10.(density_field), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]")
```

The corresponding number of streams is evaluated with the `numberOfStreams()`-function:

```@example tutorial1
nstreams_field = [numberOfStreams([L/2., y, z], ps_dtfe) for y in Range, z in Range]
Plots.heatmap(Range, Range, nstreams_field, aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), clim=(1, 7), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]")
```

Points are taken modulo the box. Similarly, the velocity field is evaluated with the `velocity()`-function:

```@example tutorial1
velocity([L/2., L/2., L/2.], ps_dtfe)
```

In multistream regions, the `velocity()`-function returns the velocities of the individual streams, one row per stream (or `[NaN NaN NaN]` if `single_stream=true` is passed as the third argument). To obtain the stream-density weighted mean of the velocities, call the `velocitySum()`-function, which reduces to the `velocity()`-function in single-stream regions.

```@example tutorial1
velocitySum([L/2., L/2., L/2.], ps_dtfe)
```

The function `PhaseSpaceDTFE.inSimplices()` (not exported) returns the indices of the stored tetrahedra containing a point; `ps_dtfe.simplices[i, :]` are the rows of the particles at their corners.

## Four variants of every field

A point query answers for one point at a time, and the estimator must fit in memory. Two needs push beyond it: a field on a dense grid, and a simulation whose tessellation exceeds the memory of the machine. To meet them, every field comes in four variants, which differ in where the field is evaluated and in how many estimators are held in memory:

| | one estimator in memory | sub-boxes, one estimator at a time |
|---|---|---|
| a point, or an array of points | `density(p, ps_dtfe)` | `density_sb(points, ps_dtfe_sb)` |
| a regular grid | `density_grid(grid, ps_dtfe)` | `density_grid_sb(grid, ps_dtfe_sb)` |

* The **point query** `density(p, ps_dtfe)` finds the tetrahedra that contain the point `p` in the cell index and sums their contributions. It suits scattered points, such as the centres of haloes.
* The **grid** `density_grid(grid, ps_dtfe)` rasterises the tetrahedra instead of locating every grid point, and returns an array indexed `[ix, iy, iz]` that equals the point queries at the grid points.
* The **sub-box points** `density_sb(points, ...)` evaluate an array of points in every sub-box estimator in turn, and return an array of the shape of `points`.
* The **sub-box grid** `density_grid_sb(grid, ...)` rasterises every sub-box estimator in turn into the same grid.

The same pattern holds for all ten fields:

| field | value at a point | entry of a grid |
|---|---|---|
| `density` | density, summed over the streams | `Float64` |
| `numberOfStreams` | number of streams | `Int` |
| `velocity` | velocity of every stream, an `(n, 3)` matrix | `(n, 3)` matrix |
| `divergence` | ``\nabla \cdot v`` of every stream | vector of `Float64` |
| `shear` | traceless shear tensor of every stream | vector of 3×3 matrices |
| `vorticity` | vorticity ``\omega = \nabla \times v`` of every stream | vector of 3-vectors |
| `velocitySum` | density-weighted mean velocity over the streams | 3-vector |
| `divergenceSum` | density-weighted mean ``\nabla \cdot v`` | `Float64` |
| `shearSum` | density-weighted mean shear tensor | 3×3 matrix |
| `vorticitySum` | density-weighted mean vorticity | 3-vector |

The per-stream fields list the streams in the order of the tetrahedra, which differs between a point query and a grid; the set of streams agrees. The weighted means are `NaN` where no stream passes.

A grid `grid = (xs, ys, zs)` holds one entry per axis: a range, an evenly spaced vector, or a number. A number fixes the coordinate, which gives a slice, and drops its axis from the result unless we pass `squeeze = false`. With three numbers the grid reduces to a single point, so all four variants meet:

```@example tutorial1
p = [L/2, L/2, L/2]
divergence(p, ps_dtfe), divergence_grid((L/2, L/2, L/2), ps_dtfe)[]
```

```@example tutorial1
vorticitySum(p, ps_dtfe), vorticitySum_grid((L/2, L/2, L/2), ps_dtfe)[]
```

The sub-box variants take, after the points or the grid, either the estimators that `PhaseSpaceDTFE.PS_DTFE_subbox` saved to disk, `(ps_dtfe_sb,)`, or the particles themselves, `(coords_q, coords_x, vels, m, sim_box)`, from which they build the sub-box estimators on the fly. `density` and `numberOfStreams` need no velocities, so for these two the particle form also reads `(coords_q, coords_x, m, sim_box)`. The section on sub-boxes below shows both.

## Fields on a grid

Grids give fields most efficiently: `density_grid()` and `numberOfStreams_grid()` rasterise the tetrahedra, instead of locating every grid point, and return arrays indexed `[ix, iy, iz]`. The values equal the point queries at the grid points, bit for bit, and the grid may extend beyond the box:

```@example tutorial1
Range = -10:0.5:100.
density_field = density_grid((Range, Range, Range), ps_dtfe)
Plots.heatmap(Range, Range, log10.(density_field[length(Range) ÷ 2, :, :]), aspect_ratio=:equal, xlims=(-10, L), ylims=(-10, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]")
```

```@example tutorial1
nstreams_field = numberOfStreams_grid((Range, Range, Range), ps_dtfe)
Plots.heatmap(Range, Range, nstreams_field[length(Range) ÷ 2, :, :], aspect_ratio=:equal, xlims=(-10, L), ylims=(-10, L), clim=(1, 7), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]")
```

Every axis of a grid has its own spacing, extent and number of points; within an axis the spacing is uniform. A number in place of a range gives a slice, in any orientation, which costs about as much as the tetrahedra that cross it:

```@example tutorial1
Range = 0:0.2:100.
slice_x = density_grid((L/2, Range, Range), ps_dtfe)                    # a (501, 501) matrix
slice_y = density_grid((Range, L/2, Range), ps_dtfe)
slice_z = density_grid((Range, Range, L/2), ps_dtfe)
Plots.plot(
    Plots.heatmap(Range, Range, log10.(slice_x), aspect_ratio=:equal, c=:lighttemperaturemap, xlims=(0, L), ylims=(0, L), title="x = L/2", xlabel="[Mpc]", ylabel="[Mpc]"),
    Plots.heatmap(Range, Range, log10.(slice_y), aspect_ratio=:equal, c=:lighttemperaturemap, xlims=(0, L), ylims=(0, L), title="y = L/2", xlabel="[Mpc]", ylabel="[Mpc]"),
    Plots.heatmap(Range, Range, log10.(slice_z), aspect_ratio=:equal, c=:lighttemperaturemap, xlims=(0, L), ylims=(0, L), title="z = L/2", xlabel="[Mpc]", ylabel="[Mpc]");
    layout = (1, 3), size = (1500, 450))
```

A range with one point, such as `L/2:L/2`, keeps its axis, as does `squeeze = false`. A slab with a different spacing along each axis gives, for example, the mean density through a 20 Mpc thick layer:

```@example tutorial1
xs, ys, zs = 0:0.2:100., 0:0.4:100., 40:1.:60.
slab = density_grid((xs, ys, zs), ps_dtfe)                                # array of size (501, 251, 21)
slab_mean = dropdims(sum(slab; dims = 3); dims = 3) ./ length(zs)
Plots.heatmap(ys, xs, log10.(slab_mean), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="y [Mpc]", ylabel="x [Mpc]", title="mean density for 40 < z < 60 Mpc")
```

The threads split the z-planes of a grid; start Julia with `julia -t auto` to use them. Grid values are point samples of the estimator. Near caustics, where the density concentrates in thin multistream regions, the grid integral of the density converges to the total mass only as the grid refines; the integral of the estimator itself equals the total mass exactly.

The velocity fields follow the same pattern. `velocity_grid` gives the `(n, 3)` matrix of the stream velocities at every grid point, and `velocitySum_grid` the density-weighted mean, a 3-vector:

```@example tutorial1
V = velocity_grid((L/2, Range, Range), ps_dtfe)
nmax, I = findmax(size.(V, 1))
nmax, V[I], velocitySum_grid((L/2, Range, Range), ps_dtfe)[I]
```

## Large simulations: sub-boxes

A simulation with 512³ or 1024³ particles has a tessellation too large to keep in memory. The sub-box routines cut the box into `N_sub`³ sub-boxes, build the estimator of one sub-box at a time, evaluate it and release it. Every sub-box takes its particles with a frame of `pad` lattice spacings (default 5) and their periodic images, and keeps the tetrahedra whose centroid lies in its core. With `parallel = k` the routines build k sub-box estimators concurrently, at k times the memory of one; the results do not depend on k.

`PhaseSpaceDTFE.PS_DTFE_subbox` builds the estimators once and saves them to a directory, from which the sub-box routines read them back:

```@example tutorial1
N_sub, parallel = 2, 2
ps_dtfe_sb = PhaseSpaceDTFE.PS_DTFE_subbox(coords_q, coords_x, vels, m, sim_box; N_sub, parallel, dir = mktempdir())
nothing
```

The sub-box grids take the same grids as the grids of a single estimator. A slice:

```@example tutorial1
Range = 0:0.2:100.
density_field = density_grid_sb((L/2, Range, Range), ps_dtfe_sb; parallel)
Plots.heatmap(Range, Range, log10.(density_field), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]")
```

```@example tutorial1
number_field = numberOfStreams_grid_sb((L/2, Range, Range), ps_dtfe_sb; parallel)
Plots.heatmap(Range, Range, number_field, aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), clim=(1, 7), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]")
```

The sub-box points evaluate any array of points, here a coarse slice. They equal the sub-box grid at the same points:

```@example tutorial1
Range_check = 0:2.:100.
points = [[L/2, y, z] for y in Range_check, z in Range_check]
density_sb(points, ps_dtfe_sb; parallel) ≈ density_grid_sb((L/2, Range_check, Range_check), ps_dtfe_sb; parallel)
```

At the centre of the box the sub-boxes reproduce the estimator of the whole box:

```@example tutorial1
density_sb([p], ps_dtfe_sb)[1], density(p, ps_dtfe)
```

`PhaseSpaceDTFE.rasterise_sb` returns the density and the number of streams together. `Float32` densities and `UInt16` stream counts take 6 instead of 16 bytes per grid point:

```@example tutorial1
Range = -10:1.:100.
density_field, number_field = PhaseSpaceDTFE.rasterise_sb((Range, Range, Range), ps_dtfe_sb; parallel, density_type = Float32, streams_type = UInt16)
Plots.heatmap(Range, Range, log10.(density_field[length(Range) ÷ 2, :, :]), aspect_ratio=:equal, xlims=(-10, L), ylims=(-10, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]")
```

A three-dimensional view of the density needs volume rendering, which GLMakie provides (CairoMakie cannot draw volumes). A maximum-intensity projection shows the densest point along every line of sight, so its colour range comes from the maxima along a line of sight; a range from the voxels themselves would saturate the image:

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

## Velocities of the streams

`velocity_grid_sb` gives the velocity of every stream at every grid point, from the streams of all sub-boxes, as an `(n, 3)` matrix with one row per stream:

```@example tutorial1
Range = 0:0.5:100.
slice = (L/2, Range, Range)
V = velocity_grid_sb(slice, ps_dtfe_sb; parallel)
nmax, I = findmax(size.(V, 1))
nmax, V[I]
```

`velocitySum_grid_sb` gives the density-weighted mean velocity, the grid counterpart of `velocitySum`. The spread of the x-velocity between the streams follows from the matrices, and vanishes in single-stream regions:

```@example tutorial1
vx_mean = getindex.(velocitySum_grid_sb(slice, ps_dtfe_sb; parallel), 1)
vx_spread = [isempty(M) ? NaN : maximum(M[:, 1]) - minimum(M[:, 1]) for M in V]
Plots.plot(
    Plots.heatmap(Range, Range, vx_mean, aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="mean vx [km/s]"),
    Plots.heatmap(Range, Range, vx_spread, aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="spread of vx between streams [km/s]");
    layout = (1, 2), size = (1100, 450))
```

## Velocity deformation

The velocity gradient of every stream is constant within its tetrahedron. Its divergence, shear and vorticity come per stream (`divergence_grid_sb`, `shear_grid_sb`, `vorticity_grid_sb`) or as density-weighted means over the streams (`divergenceSum_grid_sb`, `shearSum_grid_sb`, `vorticitySum_grid_sb`). At the grid point with the most streams:

```@example tutorial1
divergence_grid_sb(slice, ps_dtfe_sb; parallel)[I]
```

The means in the slice, with the norms ``|\omega|`` and ``|\sigma| = (\sigma_{ij}\sigma_{ij})^{1/2}``:

```@example tutorial1
divergence_field = divergenceSum_grid_sb(slice, ps_dtfe_sb; parallel)
vorticity_norm   = sqrt.(sum.(abs2, vorticitySum_grid_sb(slice, ps_dtfe_sb; parallel)))
shear_norm       = sqrt.(sum.(abs2, shearSum_grid_sb(slice, ps_dtfe_sb; parallel)))
Plots.plot(
    Plots.heatmap(Range, Range, divergence_field, aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="mean ∇·v"),
    Plots.heatmap(Range, Range, log10.(vorticity_norm), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="log10 |mean ω|"),
    Plots.heatmap(Range, Range, log10.(shear_norm), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]", title="log10 |mean σ|");
    layout = (1, 3), size = (1500, 450))
```

Vorticity arises through shell crossing, so for a continuous flow it vanishes in single-stream regions. The estimator interpolates the particle velocities linearly, so its single-stream vorticity reflects the discreteness of the particles. The typical (median) vorticity in single- and multistream regions of the slice:

```@example tutorial1
single = numberOfStreams_grid_sb(slice, ps_dtfe_sb; parallel) .== 1
median(filter(isfinite, vorticity_norm[single])), median(filter(isfinite, vorticity_norm[.!single]))
```

## Sub-boxes on the fly

Without saving the estimators, the sub-box routines build the sub-boxes from the particles, `parallel` at a time, evaluate them and release them in turn. The grid does not depend on `parallel`, only the time and the memory do:

```@example tutorial1
Range = -10:1.:100.
grid = (Range, Range, Range)
density_one = density_grid_sb(grid, coords_q, coords_x, m, sim_box; N_sub, parallel = 1)
density_field = density_grid_sb(grid, coords_q, coords_x, m, sim_box; N_sub, parallel)
density_field == density_one
```

The velocity fields take the velocities as well, `velocitySum_grid_sb(grid, coords_q, coords_x, vels, m, sim_box; N_sub, parallel)`, and so do the sub-box points. The sub-box routines on the fly replace the function `ps_dtfe_grid` of earlier development versions, which rasterised the Kuhn split directly from the particles.

## Options

`PS_DTFE` and `PS_DTFE_periodic` accept the following keyword arguments:

* `tessellation`: the tessellation of the initial positions.
  * `:delaunay` (default): the periodic Delaunay tessellation, for lattice, glass or other initial conditions. The positions are tessellated together with their periodic images within a frame of width `pad * L` (by default four mean particle spacings). A small `jitter` (default `1e-5` mean particle spacings) splits degenerate configurations, such as an exact lattice, consistently across the periodic images. TetGen tessellates `slabs` slabs of the box concurrently (by default one per thread); together they give the tetrahedra of a single tessellation.
  * `:kuhn`: the Kuhn (Freudenthal) split of the particle lattice, for lattice initial conditions with `Ni`³ particles. Every cube of the lattice is split into the six tetrahedra that share its main diagonal, so every particle has the same star of 24 tetrahedra, and the estimator is exact for affine maps. The lattice site of every particle follows from its initial position, so the rows may come in any order.
* `vertex_density`: the density at the particles.
  * `:mass` (default): ``\rho_i = 4 m_i / V(W_i)``, from the Eulerian volume of the star ``W_i`` of the particle. Valid for any particle masses.
  * `:lagrangian`: ``\rho_i = \bar\rho\, V_L(W_i) / V(W_i)``, with the Lagrangian volume ``V_L`` of the star. It assumes a uniform initial density and is then exact, also when the stars differ in size (glass initial conditions, the Delaunay tessellation) or the masses vary with the resolution (zoom simulations). Recommended with `:delaunay`.
  For the Kuhn split with equal masses both choices coincide, and both conserve the total mass.
* `G`: the number of cells per side of the search index (default `Ni`). A larger `G` gives faster point queries at the cost of memory.
* `compact = true`: the estimator recomputes the first corner and the inverse edge matrix of every tetrahedron at every query instead of storing them, with identical results, at a third of the memory and slower point queries.

```@example tutorial1
kuhn = PS_DTFE(coords_q, coords_x, vels, m, sim_box; tessellation = :kuhn)
density_field = density_grid((L/2, 0:0.2:100., 0:0.2:100.), kuhn)
Plots.heatmap(0:0.2:100., 0:0.2:100., log10.(density_field), aspect_ratio=:equal, xlims=(0, L), ylims=(0, L), c=:lighttemperaturemap, xlabel="[Mpc]", ylabel="[Mpc]")
```

## Without periodic boundaries

With `periodicity = :nonperiodic` (or `PS_DTFE_nonperiodic`), the estimator uses the Delaunay tessellation of the initial positions without periodic images, and takes query points as given, not modulo the box. The final positions are taken at the periodic image nearest to the initial positions, so a particle that truly moves more than L/2 along an axis lands at the wrong image. The thin tetrahedra on the convex hull of the initial positions (with two corners more than three lattice spacings apart along an axis) are removed; pass `drop_simplices = false` to keep them. The tetrahedra cover the convex hull of the particles, so points between the hull and the faces of the box have density zero, and with `vertex_density = :mass` the densities near the hull come out high; `vertex_density = :lagrangian` avoids this bias. Away from the faces the estimator equals the periodic one:

```@example tutorial1
nonperiodic = PS_DTFE(coords_q, coords_x, vels, m, sim_box; periodicity = :nonperiodic)
density([L/2., L/2., L/2.], nonperiodic), density([L/2., L/2., L/2.], ps_dtfe)
```

The sub-box routines take the same keyword when they build the sub-boxes from the particles, `periodicity = :periodic` (default) or `:nonperiodic`:

```@example tutorial1
density_sb([p], coords_q, coords_x, m, sim_box; N_sub, periodicity = :nonperiodic)[1]
```
