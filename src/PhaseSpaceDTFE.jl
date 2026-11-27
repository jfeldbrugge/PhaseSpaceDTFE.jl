"""
    PhaseSpaceDTFE

The density, velocity and number-of-streams fields of a three-dimensional N-body simulation, estimated with the Phase-Space Delaunay Tessellation Field Estimator (Feldbrugge 2024, MNRAS 536, 807, https://academic.oup.com/mnras/article/536/1/807/7915986) on a tessellation of the initial (Lagrangian) particle positions: the periodic Delaunay tessellation, or the Kuhn split of the particle lattice.
"""
module PhaseSpaceDTFE

    using LinearAlgebra, Random, StaticArrays, TetGen, ProgressMeter, Serialization

    include("lattice.jl")
    include("delaunay.jl")
    include("index.jl")
    include("estimator.jl")
    include("raster.jl")
    include("estimator_subbox.jl")

    export SimBox, PS_DTFE, PS_DTFE_periodic, PS_DTFE_nonperiodic

    export density, numberOfStreams, velocity, velocitySum, divergence, divergenceSum, shear, shearSum, vorticity, vorticitySum
    export density_grid, numberOfStreams_grid, velocity_grid, velocitySum_grid, divergence_grid, divergenceSum_grid,
            shear_grid, shearSum_grid, vorticity_grid, vorticitySum_grid
    
    export density_sb, numberOfStreams_sb, velocity_sb, velocitySum_sb, divergence_sb, divergenceSum_sb, shear_sb, shearSum_sb, vorticity_sb, vorticitySum_sb
    export density_grid_sb, numberOfStreams_grid_sb, velocity_grid_sb, velocitySum_grid_sb, divergence_grid_sb, divergenceSum_grid_sb,
            shear_grid_sb, shearSum_grid_sb, vorticity_grid_sb, vorticitySum_grid_sb

end

#=
# non-subbox

[density(p, ps_dtfe) for p in ....]

density_grid((xs, ys, zs), ps_dtfe)





# subbox

density_sb(coords, ps_dtfe)   # from disk

   # density_sb(coords, coords_q, coords_x, v_x)   # on-the-fly


density_grid_sb((xs, ys, zs), ps_dtfe)

    # density_grid_sb((xs, ys, zs),  coords_q, coords_x, v_x)
=#