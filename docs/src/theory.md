```@meta
CurrentModule = PhaseSpaceDTFE
```

# Theory
The *Delaunay Tessellation Field Estimator* (DTFE) and its extension to phase space (*PS-DTFE*) are mathematical tools for the reconstruction of the density and velocity field of a discrete point set. We review here the derivations underlying these reconstruction methods.

## The Delaunay Tessellation Field Estimator
Delaunay Tessellation Field Estimator (DTFE) was developed by Willem Schaap and Rien van de Weijgaert ([Schaap and Weijgaert 2004](https://www.astro.rug.nl/~weygaert/tim1publication/weyval2004.pdf), [Willem Schaap 2007](https://web.archive.org/web/20071210093614/http://dissertations.ub.rug.nl/faculties/science/2007/w.e.schaap/?FullItemRecord=ON)). The DTFE method dynamically adapts to the variation of the density and geometry of the point set. The method is used in cosmological datasets (see for example [the astronomy picture of the day, 7 November 2007](https://apod.nasa.gov/apod/ap071107.html)) as it can simultaneously capture the geometry of the voids, walls, filaments and clusters and preserve the total mass of the pointset. The total mass is not preserved in the closely related 
[natural neighbor interpolation](https://en.wikipedia.org/wiki/Natural_neighbor_interpolation) based on the Voronoi tessellation. For an efficient implementation of the DTFE method in C++, see the [code by Marius Cautun](https://github.com/MariusCautun/DTFE).

Consider the pointset $\mathcal{P}$ consisting of $N$ labelled points $p_i \in \mathbb{R}^d$, the velocity set $\mathcal{V}$ consisting of the $N$ velocities $v_i \in \mathbb{R}^d$, and the mass set $\mathcal{M}$ consisting of the masses $m_i \in \mathbb{R}$ corresponding to the points in $\mathcal{P}$, with $i=1,\dots,N$. Using the points and masses, we reconstruct the density field $\rho:\mathbb{R}^d \to \mathbb{R}$. Using both the points and the velocities, we construct the velocity field $v:\mathbb{R}^d\to \mathbb{R}$.

### Density reconstruction
Given the pointset $\mathcal{P}$, consider the Delaunay tessellation $\mathcal{D}$ consisting of $N_T$ labelled simplices $D_i$, with $i=1,\dots, N_T$. In two dimensions, a simplex is a triangle spanning three points in $\mathcal{P}$. In three dimensions, a simplex is a tetrahedron spanning four points in $\mathcal{P}$.

![A two-dimensional Delaunay tessellation with the circumscribed circles. The Delaunay tessellation has the property that no vertex is in the circumscribed circle of a triangle.](assets/figures/Delaunay.png)
 

Let's assume we can associate a (to be determined) density estimate $\rho_i$ to each point in $\mathcal{P}$. Given a simplex $D \in \mathcal{D}$ spanned by the vertices $p_{l_0},\dots, p_{l_d} \in \mathcal{P}$, with the corresponding densities $\rho_{l_0}, \dots, \rho_{l_d}$, we construct a linear interpolation of the density field in the simplex as

```math
\rho(x) = \rho_{l_0} + [\nabla \rho] (x-p_{l_0})\,,
```

with $x \in D$ and the gradient vector $\nabla \rho\in \mathbb{R}^d$ associated to the simplex determined by the $d$ linear consistency relations $\rho(p_{l_i}) = \rho_{l_i}$ for $i=1,\dots,d$. In matrix notation,

```math
\nabla \rho = 
\begin{pmatrix}
p_{l_1}-p_{l_0}\\
\vdots\\
p_{l_d}-p_{l_0}\\
\end{pmatrix}^{-1}
\begin{pmatrix}
\rho_1-\rho_0\\
\vdots\\
\rho_d-\rho_0\\
\end{pmatrix}\,.
```

This system of equations is solvable when none of the points $p_{l_0}, \dots, p_{l_d}$ are collinear. The integral over the linear interpolation yields

```math
\int_D \rho(x)\mathrm{d}x = \frac{V(D)}{d+1} \sum_{i \in D} \rho_i \,,
```

with $V(D)$ the volume of the simplex $D$ and $i$ the labels of the vertices of $D$ in $\mathcal{P}$. Note that the volume of a simplex $D$ spanned by $p_{l_0}, \dots, p_{l_d}$ can be expressed as the determinant

```math
V(D) = \frac{1}{d!}
\begin{vmatrix}
p_{l_1}-p_{l_0}\\
\vdots\\
p_{l_d}-p_{l_0}\\
\end{vmatrix}\,.
```

The integral over density -- assuming the density vanishes outside the convex hull of the Delaunay tessellation -- takes the form

```math
\begin{align*}
\int \rho(x) \mathrm{d}x 
&= \sum_{i=1}^{N_T} \int_{D_i} \rho(x)\mathrm{d}x\\
&= \frac{1}{d+1} \sum_{i=1}^{N_T} V(D_i) \sum_{j \in D_i} \rho_j\,,
\end{align*}
```

where the first sum runs over the simplices of the tessellation and the second sum runs over the vertices of a given simplex. Note that $\rho_i$ enters the sum for each simplex for which it is a vertex. These simplices form the star $W_i$ of the point $p_i$

![The star of a vertex in a Delaunay tessellation](assets/figures/Star.png)


Using this observation, we reorder the double sum, by collecting the terms involving $\rho_i$ leading to the terms $\rho_i(V(D_{l_0}) + \dots + V(D_{l_n})) = \rho_i V(W_i)$, with the $D_{l_i}$'s forming the star of $p_i$. The integral over the density is now a single sum over the points in $\mathcal{P}$, *i.e.,*

```math
\int \rho(x) \mathrm{d}x =\frac{1}{d+1} \sum_{i=1}^N \rho_i V(W_i)\,.
```

The key observation in DTFE is that when we chose the natural estimate of the density,

```math
\rho_i = \frac{(d+1) m_i}{V(W_i)},
```

by which the density at $p_i$ only depends on the mass at the point and the local geometry, the integral over the density reduces to the total mass of the point set

```math
\int \rho(x)\mathrm{d}x = \sum_{i=1}^N m_i
```

as one might expect of a density reconstruction method.

Now, given a point $x \in \mathbb{R}^d$, we can reconstruct the density field at this point by finding the simplex in which the point lies and evaluating the linear interpolation of the density in the simplex.

### Velocity reconstruction
The velocity field of the dataset is analogously reconstructed with a linear interpolation in the Delaunay cells. Given a simplex $D$ spanned by the vertices $p_{l_0}, \dots, p_{l_d}$ and the associated velocities $v_{l_0},\dots,v_{l_d}$, we write the velocity field in the simplex $D$ as

```math
v_k(x) = v_{l_0,k} + \sum_{a=1}^d \frac{\partial v_k}{\partial x_a} (x - p_{l_0})_a
```

with the velocity gradient $\partial v_k / \partial x_a$ associated to the simplex determined by the linear consistency relations $v(p_{l_i}) = v_{l_i}$ for $i=1,\dots,d$. In matrix notation, with the rows of the first matrix the edges of the simplex and the columns of the result labelled by the velocity components $k$,

```math
\left(\frac{\partial v_k}{\partial x_a}\right)_{ak} =
\begin{pmatrix}
p_{l_1}-p_{l_0}\\
\vdots\\
p_{l_d}-p_{l_0}\\
\end{pmatrix}^{-1}
\begin{pmatrix}
v_1-v_0\\
\vdots\\
v_d-v_0\\
\end{pmatrix}\,.
```

Equivalently, the density and the velocity are interpolated with the barycentric coordinates $\lambda = E^{-1}(x - p_{l_0})$ of the point $x$, with $E$ the matrix with the edges $p_{l_i} - p_{l_0}$ as columns:

```math
v(x) = v_{l_0} + \sum_{i=1}^d \lambda_i (v_{l_i} - v_{l_0})\,.
```

The point lies in the simplex when $\lambda_i \geq 0$ and $\sum_i \lambda_i \leq 1$.

Now, given a point $x \in \mathbb{R}^d$, we can reconstruct the velocity field at this point by finding the simplex in which the point lies and evaluating the corresponding linear interpolation in the simplex.

Note that the gradient $\nabla v$ is a piecewise constant function. Given the gradient $\nabla v$ for each simplex, it is natural to evaluate velocity deformation modes. In three dimensions, we evaluate the divergence $\theta$, the shear $\sigma_{ij}$ and the vorticity $\omega = \epsilon^{ijk} \omega_{ij}$ defined by

```math
\begin{align*}
\theta &= \nabla \cdot v = \frac{\partial v_x}{\partial x} + \frac{\partial v_y}{\partial y} + \frac{\partial v_z}{\partial z},\\
\sigma_{ij} &= \frac{1}{2} \left[\frac{\partial v_i}{\partial x_j} + \frac{\partial v_j}{\partial x_i}\right] - \frac{1}{3} (\nabla \cdot v) \delta_{ij},\\
\omega_{ij} &=\frac{1}{2} \left[\frac{\partial v_i}{\partial x_j} - \frac{\partial v_j}{\partial x_i}\right]
\end{align*}
```

with the Kronecker delta $\delta_{ij}$ and the Levi-Civita symbol $\epsilon^{ijk}$.

For a point $x \in \mathbb{R}^d$, the reconstruction amounts to looking up the corresponding simplex and velocity deformation modes.

## The Phase-Space Delaunay Tessellation Field Estimator

The Phase-Space Delaunay Tessellation Field Estimator (PS-DTFE) extends the DTFE method to phase-space. For more details, we refer to the publication [Phase-Space Delaunay tessellation Field Estimator](https://academic.oup.com/mnras/article/536/1/807/7915986). 

The evolution of our universe can be described in Lagrangian fluid dynamics in terms of the Lagrangian map $x_t(q) = q + s_t(q)$ mapping a point in the space of initial conditions (*Lagrangian space*) to a point in the current universe (*Eulerian space*). The displacement field $s_t(q)$ captures the displacement of a particle starting at $q$ in time $t$. Large-scale structure formation can be visualized with the folding of a three-dimensional dark matter sheet in six-dimensional phase-space. The projection of the dark matter sheet into Eulerian space leads to the formation of multistream regions bounded by caustics in which the density spikes.

![Phase-Space](assets/figures/Phase-Space.png)

Given the Lagrangian map $x_t$, the density in a point $x'$ in Eulerian space is given by 

```math
\rho(x') = \sum_{q \in x_t^{-1}(x')} \frac{\rho_u}{|\det( \nabla x_t(q))|} = \sum_{q \in x_t^{-1}(x')} \frac{\rho_u}{|\det( I + \nabla s_t(q))|} \,,
```

where the sum ranges over all points in Lagrangian space that stream into $x'$ at the given time $t$. The caustics form at the boundaries of the multistream regions where the determinant of the deformation tensor vanishes, i.e. $\det(\nabla x_t)=0$.

The DTFE method successfully estimates the density in the single-stream regions. However, in multistream regions, the Delaunay tessellation may identify particles as neighbours in Eulerian space that where far separated in Lagrangian space (see the central panel of the figure above). To circumvent this problem, we evaluate the Delaunay tessellation of the particle coordinates in the early configuration (that is, in Lagrangian space), where the universe was still in a single-stream state. We then evolve this tessellation with the displacement field and use the evolved tessellation to estimate the density and velocity fields in Eulerian space (see the right panel of the figure above). To this end, we identify the simplices (tetrahedra in three dimensions) in which a point $x'$ resides. Having identified the incoming simplices, the reconstruction of the density and velocities is analogous to the DTFE method, with the estimates in the individual streams summed according to the discussion above.

## Implementation

### Lagrangian tessellation
The package offers two tessellations of the initial particle positions:

* **The periodic Delaunay tessellation** (`tessellation = :delaunay`). The initial positions are tessellated with [TetGen](https://github.com/JuliaGeometry/TetGen.jl) together with their periodic images within a frame around the box, and one copy of every periodic tetrahedron is kept. The kept tetrahedra are checked to tile the box exactly. For degenerate configurations, such as an exact lattice where the Delaunay tessellation is not unique, the connectivity is computed from positions displaced by a small fixed pseudo-random jitter, the same for every periodic image of a particle, so that all images are split consistently. The Delaunay tessellation is local: the box is cut into slabs (`slabs`, by default one per thread), which TetGen tessellates concurrently, each with the particles within a frame of it, and every slab keeps the tetrahedra whose centroid it contains. Together the slabs give the tetrahedra of a single tessellation. The tetrahedra are returned in a canonical order, so the estimator does not depend on the order in which TetGen lists them.
* **The Kuhn split of the particle lattice** (`tessellation = :kuhn`). For lattice initial conditions, every cube of the lattice is split into the six Kuhn (Freudenthal) tetrahedra that share the cube's main diagonal. Every particle is a vertex of the same star of 24 tetrahedra, and the estimator is exact for affine Lagrangian maps.

### Vertex densities
The density at a particle is estimated from the Eulerian volume $V(W_i)$ of its star $W_i$ (the tetrahedra of which it is a vertex). In three dimensions, the classical DTFE estimate (`vertex_density = :mass`) is

```math
\rho_i = \frac{4 m_i}{V(W_i)}\,.
```

Alternatively, the Lagrangian estimate (`vertex_density = :lagrangian`; Feldbrugge 2024, eq. 26)

```math
\rho_i = \bar\rho\, \frac{V_L(W_i)}{V(W_i)}\,,
```

with the Lagrangian volume $V_L(W_i)$ of the star and the mean density $\bar\rho = M/L^3$, assumes a uniform initial density. It is then exact, also when the stars differ in size (glass initial conditions, the Delaunay tessellation) or the masses vary with the resolution of the initial conditions (zoom simulations). Both estimates conserve the total mass $M$, and they coincide for the Kuhn split of a lattice with equal particle masses.

### Periodic boundaries
Every tetrahedron is unwrapped across the box on its own: its edges are taken at the periodic image nearest to its first corner. Particles may thus travel around the box any number of times; only the edges of the tetrahedra must stay shorter than $L/2$. Every tetrahedron is stored once, and a query point is taken modulo the box and compared with each candidate tetrahedron at the periodic image nearest to its first corner.

Without periodic boundaries (`periodicity = :nonperiodic`), the Delaunay tessellation of the initial positions has no periodic images, and query points are taken as given. The tetrahedra then cover the convex hull of the particles, which lies inside the box.

### Point location
The tetrahedra are listed in a uniform cell index of $G^3$ cells over the box, each in exactly the cells it intersects (a separating-axis test at construction), and stored in the Morton (Z-)order of their Eulerian centroids, so that neighbouring tetrahedra lie close in memory. For every tetrahedron, the first corner and the inverse of the edge matrix are precomputed, so that the barycentric coordinates of a point follow from a single matrix-vector product; with `compact = true` they are recomputed at every query instead, with identical results. A point query tests the tetrahedra of the cell containing the point and sums the interpolated values over the tetrahedra containing it (the streams).

### Grids
Fields on regular grids are computed by rasterising the tetrahedra. Each plane of the grid cuts a tetrahedron in a triangle or a quadrilateral, which is traversed row by row; only the grid points inside the cross-section are evaluated, with the barycentric coordinates computed exactly as in a point query, so that grids equal point queries bit for bit. The cross-sections serve only to select candidate grid points, with a small margin, so that a grid point on a face of the box, or on a corner or edge of a tetrahedron, is never lost to rounding. The barycentric coordinates decide. Only the tetrahedra that reach the grid are visited, so a slice in any orientation costs about as much as the tetrahedra that cross it. The planes are split over threads.

### Sub-boxes
For simulations whose tessellation does not fit in memory, the box is cut into $N_\mathrm{sub}^3$ sub-boxes. Every sub-box tessellates its particles, with a frame of `pad` lattice spacings and their periodic images, and keeps the tetrahedra whose Lagrangian centroid lies in its core; the cores partition the box. The jitter of a particle depends on its index in the whole simulation, so that neighbouring sub-boxes split degenerate cells in the same way. The sub-box routines build or load one sub-box estimator at a time (or `parallel` at a time), evaluate it at the points or rasterise it into the grid, and release it. Densities and numbers of streams add over the sub-boxes, the streams of the per-stream fields are collected from all sub-boxes, and the density-weighted means divide the sums of $\rho f$ and $\rho$ over all sub-boxes at the end.

### Velocity deformation
The velocity gradient $J_{ij} = \partial v_i / \partial x_j$ is constant within a tetrahedron. For every stream, `divergence`, `shear` and `vorticity` give the divergence $\theta = \operatorname{tr} J$, the shear tensor $\sigma_{ij} = \frac{1}{2}(J_{ij} + J_{ji}) - \frac{1}{3}\theta\,\delta_{ij}$ and the vorticity $\omega = \nabla \times v$ of the tetrahedron that carries the stream. `divergenceSum`, `shearSum` and `vorticitySum` give their means over the streams, weighted by the density of every stream, and the `_grid`, `_sb` and `_grid_sb` versions evaluate the same quantities on grids and sub-boxes.
