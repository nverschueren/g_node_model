# Karma model on the G-node (finite elements)

Minimal code to reproduce the simulations of the Karma model on the G-node pattern (source – neck – tail), solved with linear finite elements and no-flux (Neumann) boundary conditions. This is part of the simulations in the paper (under revision):

*Geometric Confinement Enables Detection of Drug Responses through Spatial Changes in Autonomous Cardiac Excitation Supported by Reaction–Diffusion Modeling*

 by

 *Ryuya Kida, Mrinalini Gupta, Nicolás Verschueren van Rees, Kateryna Nechyporenko, Akari Masuda, Yuta Tanimura, Alonso Ingar Romero, Hiroki Onoe, Joe Alexander, Bernhard Wolfrum, Krasimira Tsaneva-Atanasova, Tetsuhiko F. Teshima*

![A beat on the G-node](gnode_wave.gif)

One beat of `minimal_run.m`: the wave starts in the source (left), crosses the neck and sweeps the tail.

## Requirements

- **MATLAB:** tested with R2025a.
- **PDE Toolbox:** only to build the mesh (`gnode_mesh.m`). Everything else is plain MATLAB.

## Files

| file | what it does |
|---|---|
| `gnode_polygon.m` | outline of the G-node (source, neck, tail) in micrometres |
| `gnode_mesh.m` | triangle mesh of the outline, in model units (calls `gnode_polygon`) |
| `fem_matrices.m` | finite-element mass and stiffness matrices, and the area of each node |
| `karma_fem.m` | time stepper (implicit diffusion, explicit reaction), optional recording along the pattern |
| `hcn4_geometry.m` | HCN4 level predicted from the geometry (see below) |
| `gnode_kymo.m`, `plot_kymo.m` | kymograph: mean $`E`$ in bins along the pattern, and its plot |
| `minimal_run.m` | example: mesh → matrices → $`I_{ext}`$ → integration → snapshot and kymograph |
| `make_gif.m` | makes the animation above |

## Quick start

```matlab
minimal_run
```



## Model

```math
\partial_t E = D\nabla^2 E - E + 2\,(E^* - n^M)(E^2 - \delta E^3) + I_{ext}(\mathbf{x}),
\qquad
\partial_t n = \epsilon\left(\frac{g(E)}{n_B} - n\right),
\qquad g(E) = \max(E-1,\,0),
```

with no-flux boundary conditions, which are natural in the finite-element formulation (nothing is imposed at the walls).

### Parameters

| $`D`$ | $`E^*`$ | $`M`$ | $`\delta`$ | $`\epsilon`$ | $`n_B`$ | $`dt`$ | mesh size |
|---|---|---|---|---|---|---|---|
| 1.2 | 1.35 | 3 | 0.25 | 0.002 | 0.4 | 0.01 | 0.4 |

Notice that $\epsilon$ is smaller than the original value used in the rectangular simulations. A smaller value of epsilon allows for long pauses between beats, resembling the experiments.


## Geometry and mesh

Fabricated pattern (micrometres): source 150 × 150, neck 50 wide and $`L_n`$ long (200 in the paper; 0 gives a rectangle), tail 1000 × 150. Model units: 1 unit = 16.75 µm.

```matlab
mesh = gnode_mesh(200, 0.4);         % neck length (um), mesh size (model units)
[Mass, K, w] = fem_matrices(mesh);
```

## Pacemaker current from HCN4

The external current follows the HCN4 level. In `minimal_run.m` the HCN4 level is predicted from the geometry alone:

```math
\hat h(\mathbf{x}) = h_0 + b\, c(\mathbf{x};\rho) + t\, e^{-d(\mathbf{x})/f},
```

with $`c(\mathbf{x};\rho)`$ the confinement (fraction of a disc of radius $`\rho = 180`$ µm around $`\mathbf{x}`$ that lies outside the pattern) and $`d(\mathbf{x})`$ the distance to the nearest wall. $`h_0 = -0.12`$, $`b = 2.90`$, $`t = -0.77`$ were fitted to the mean of 69 measured HCN4 maps; $`f = 30`$ µm is fixed. Then

```math
I_{ext}(\mathbf{x}) = I_{min} + a\,\frac{\hat h(\mathbf{x})}{\max \hat h}, \qquad I_{min} = 0.05,\quad a = 0.08 .
```



## Kymograph

```matlab
roi = gnode_kymo(mesh, w);                              % 40 bins along the pattern
[E, n, R] = karma_fem(E, n, I, Mass, K, par, T, roi);   % records mean E per bin
plot_kymo(R, roi, mesh)
```

## Drugs

<!-- TODO: to be completed (HCN block as a factor beta on the pacing term) -->

## License

MIT, see [`LICENSE`](../LICENSE).

## Contact

Nicolás Verschueren van Rees: nv277@exeter.ac.uk
