# Karma model on the G-node (finite elements)

Minimal code to reproduce the simulations of the Karma model on the G-node pattern (source – node – tail), solved with linear finite elements and no-flux (Neumann) boundary conditions. This is part of the simulations in the paper (under revision):

*Geometric Confinement Enables Detection of Drug Responses through Spatial Changes in Autonomous Cardiac Excitation Supported by Reaction–Diffusion Modeling*

 by

 *Ryuya Kida, Mrinalini Gupta, Nicolás Verschueren van Rees, Kateryna Nechyporenko, Akari Masuda, Yuta Tanimura, Alonso Ingar Romero, Hiroki Onoe, Joe Alexander, Bernhard Wolfrum, Krasimira Tsaneva-Atanasova, Tetsuhiko F. Teshima*

![A beat on the G-node](gnode_wave.gif)

One beat of `minimal_run.m`: the wave starts in the source (left), crosses the node and sweeps the tail.

## Requirements

- **MATLAB:** tested with R2025a.
- **PDE Toolbox:** only to build the mesh (`gnode_mesh.m`). Everything else is plain MATLAB.

## Files

| file | what it does |
|---|---|
| `gnode_polygon.m` | outline of the G-node (source, node, tail) in micrometres |
| `gnode_mesh.m` | triangle mesh of the outline, in model units (calls `gnode_polygon`) |
| `fem_matrices.m` | finite-element mass and stiffness matrices, and the area of each mesh point |
| `karma_fem.m` | time stepper (implicit diffusion, explicit reaction), optional recording along the pattern |
| `hcn4_geometry.m` | HCN4 level predicted from the geometry (see below) |
| `gnode_kymo.m`, `plot_kymo.m` | kymograph: mean $`E`$ in bins along the pattern, and its plot |
| `minimal_run.m` | example: mesh → matrices → $`I_{ext}`$ → integration → snapshot and kymograph |
| `drug_run.m` | the HCN block of Equation (2): control and two doses on the same pattern |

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

Fabricated pattern (micrometres): source 150 × 150, node 50 wide and $`L_n`$ long (200 in the paper; 0 gives a rectangle), tail 1000 × 150. Model units: 1 unit = 16.75 µm.

```matlab
mesh = gnode_mesh(200, 0.4);         % node length (um), mesh size (model units)
[Mass, K, w] = fem_matrices(mesh);
```

## Pacemaker current from HCN4

The external current follows the HCN4 level. In `minimal_run.m` the HCN4 level is predicted from the geometry alone:

```math
\hat h(\mathbf{x}) = h_0 + b\, c(\mathbf{x};\rho) + t\, e^{-d(\mathbf{x})/f},
```

with $`c(\mathbf{x};\rho)`$ the confinement (fraction of a disc of radius $`\rho = 180`$ µm around $`\mathbf{x}`$ that lies outside the pattern) and $`d(\mathbf{x})`$ the distance to the nearest wall. $`h_0 = -0.12`$, $`b = 2.90`$, $`t = -0.77`$ were fitted to the mean of 69 measured HCN4 maps; $`f = 30`$ µm is fixed. Then

```math
q(\mathbf{x}) = \frac{\hat h(\mathbf{x})}{\max \hat h} \in [0,1],
\qquad
I_{ext}(\mathbf{x}) = I_{min} + a\,q(\mathbf{x}),
\qquad I_{min} = 0.05,\quad a = 0.08 .
```



## Kymograph

```matlab
roi = gnode_kymo(mesh, w);                              % 40 bins along the pattern
[E, n, R] = karma_fem(E, n, I, Mass, K, par, T, roi);   % records mean E per bin
plot_kymo(R, roi, mesh)
```

## Drugs

Ivabradine blocks the HCN (funny) current, so it acts only on the share of the pacemaking that HCN4 carries. We split the drive into an HCN-dependent part, proportional to $`q`$, and an HCN-independent part $`\phi`$:

```math
I_{ext}(\mathbf{x}) = I_{min} + a\Big[\beta\,q(\mathbf{x}) + \phi(\mathbf{x})\,\big(1 - \beta\,q(\mathbf{x})\big)\Big].
```

$`\beta \in [0,1]`$ is the fraction of HCN current left after the block: $`\beta = 1`$ is the control, and a smaller $`\beta`$ a larger dose. With $`\phi \equiv 0`$ and $`\beta = 1`$ this is the current of `minimal_run.m`.

$`\phi(\mathbf{x})`$ is the local share of pacemaking that does not come from HCN4. Cells with such pacemaking are not spread evenly over the tissue, so we take a background $`\phi_0`$ plus one localised region centred at $`\mathbf{x}_b`$:

```math
\phi(\mathbf{x}) = \min\!\left(\phi_0 + A\,e^{-|\mathbf{x}-\mathbf{x}_b|^2/2\sigma^2},\; 1\right).
```

| $`I_{min}`$ | $`a`$ | $`\phi_0`$ | $`A`$ | $`\sigma`$ | $`\beta`$ control | $`\beta`$ 10 µM | $`\beta`$ 20 µM |
|---|---|---|---|---|---|---|---|
| 0.05 | 0.08 | 0.40 | 0.35 | 4 | 1 | 0.62 | 0.58 |

$`\beta = 0.62`$ was set to reproduce the beat rate measured at 10 µM; $`\beta = 0.58`$ was chosen for 20 µM.

![The two heterogeneities](gnode_fields.png)

The two heterogeneities of Equation (2), drawn on the same scale (and on a different colour map from the excitation, to keep them apart). $`q(\mathbf{x})`$ is largest in the source, in the node and at the far end of the tail, which is where the tissue is most confined. $`\phi(\mathbf{x})`$ is the flat background $`\phi_0 = 0.40`$ plus the single region used here, centred on the white circle.

Lowering $`\beta`$ scales down the HCN-dependent term everywhere. Where $`\phi`$ is large the term $`\phi\,(1 - \beta q)`$ compensates part of that loss, so a region rich in HCN-independent pacemaking gives up less drive than the source, which is the most HCN-dependent place in the pattern. Below a dose that depends on where the region sits, it fires before the source and the beat no longer starts at the source.

```matlab
drug_run        % control and both doses on the same pattern and the same region
```

`drug_run.m` integrates the three cases and plots the kymographs; the two pictures in this section were made from the same runs.

![Ivabradine on the G-node](gnode_drug.gif)

The same pattern and the same HCN-independent region (white circle) at the three doses, over 1200 time units. In the control the beat starts in the source and sweeps to the right. At both doses it starts at the region instead, so the wave runs backwards towards the source, and the interval between beats is longer. Here $`\phi`$ comes from one region placed by hand in the tail; in the paper the regions are drawn at random positions over 69 measured HCN4 maps.

## License

MIT, see [`LICENSE`](../LICENSE).

## Contact

Nicolás Verschueren van Rees: nv277@exeter.ac.uk
