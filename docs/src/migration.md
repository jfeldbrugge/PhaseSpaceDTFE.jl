```@meta
CurrentModule = PhaseSpaceDTFE
```

# Migrating from version 1

Version 2 keeps the point-query interface of version 1 (`SimBox`, `PS_DTFE_periodic`, `density`, `numberOfStreams`, `velocity`, `velocitySum`). `inSimplices` remains, but is no longer exported: call it as `PhaseSpaceDTFE.inSimplices`. The estimator itself is new, and some functions have changed or been removed.

## Changed calls

The estimator no longer has a search tree, so the constructors take no `depth`: drop it from the calls of version 1.

```julia
ps_dtfe = PS_DTFE_periodic(coords_q, coords_x, vels, m, depth, sim_box)   # version 1
ps_dtfe = PS_DTFE_periodic(coords_q, coords_x, vels, m, sim_box)          # version 2
```

## Removed functions

| Version 1 | Version 2 |
|---|---|
| `DTFE_periodic(coords_x, vels, m, depth, sim_box)` | `PS_DTFE(coords_x, coords_x, vels, m, sim_box)` |
| `DTFE_periodic(coords_x, m, depth, sim_box)` | `PS_DTFE(coords_x, coords_x, m, sim_box)` |
| `ps_dtfe_subbox(coords_q, coords_x, [vels,] m, depth, sim_box)` | `PhaseSpaceDTFE.PS_DTFE_subbox(coords_q, coords_x, [vels,] m, sim_box; N_sub, dir)`, which saves the sub-box estimators to `dir`; or `PS_DTFE(coords_q, coords_x, [vels,] m, sim_box)` for simulations whose estimator fits in memory |
| `density_subbox(coords_arr, ps_dtfe_sb)` | `density_sb(coords_arr, ps_dtfe_sb)`; `density_grid_sb((xs, ys, zs), ps_dtfe_sb)` on a regular grid |
| `numberOfStreams_subbox(coords_arr, ps_dtfe_sb)` | `numberOfStreams_sb(coords_arr, ps_dtfe_sb)`; `numberOfStreams_grid_sb((xs, ys, zs), ps_dtfe_sb)` |
| `velocity_subbox`, `velocitySum_subbox` | `velocity_sb`, `velocitySum_sb` for arrays of points; `velocity_grid_sb`, `velocitySum_grid_sb` on a regular grid |

The sub-box routines of version 2 evaluate arrays of points (`_sb`) or regular grids (`_grid_sb`), and take `periodicity = :periodic` (default) or `:nonperiodic`. They build the sub-box estimators from the particles, or read the estimators that `PhaseSpaceDTFE.PS_DTFE_subbox` saves. A grid `(xs, ys, zs)` takes a range, an evenly spaced vector or a number per axis, where a number gives a slice; see [Four variants of every field](@ref) in the tutorial.

Earlier development versions of version 2 offered `ps_dtfe_grid`, which rasterised the Kuhn split directly from the particles, `velocity_grid(...; deformation = true)` with `stream_average`, and grids written as `density_grid(xs, ys, zs, ps_dtfe)`. These have been removed. Use the sub-box grids on the fly, such as `density_grid_sb((xs, ys, zs), coords_q, coords_x, m, sim_box)`, the per-field grids `divergence_grid`, `divergenceSum_grid` and so on, and the grid tuple `density_grid((xs, ys, zs), ps_dtfe)`.

## Changed results

* **Velocities.** Within a tetrahedron, the velocity is interpolated linearly with the barycentric coordinates of the point. Version 1 applied the transposed velocity gradient, which agrees only for irrotational, single-stream flow. Single-stream velocities of the 64³ test simulation differ by a median of 7% of the rms velocity.
* **Densities.** With the default `tessellation = :delaunay, vertex_density = :mass`, the estimator uses the same tessellation and vertex densities as version 1. With `jitter = 0`, the densities at 20,000 random points of the 64³ test simulation agree to 10⁻¹² at 99.4% of the points, and the numbers of streams agree everywhere. The points that differ lie within half a particle spacing of a face of the box, where version 1 tessellated translated copies of the particles instead of computing a periodic tessellation. With the default `jitter = 1e-5` the agreement is 98.3%; the jitter decides how nearly degenerate (almost cubic) cells of an initial lattice are split.
* **Saved estimators.** The fields of `PS_DTFE` have changed. Estimators of version 1 saved to file cannot be loaded; construct them again.
