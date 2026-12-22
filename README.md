# g_node_model

MATLAB code for the simulations of the Karma model reported in

*Geometric Confinement Enables Detection of Drug Responses through Spatial Changes in Autonomous Cardiac Excitation Supported by Reaction–Diffusion Modeling*

R. Kida, M. Gupta, N. Verschueren van Rees, K. Nechyporenko, A. Masuda, Y. Tanimura, A. Ingar Romero, H. Onoe, J. Alexander, B. Wolfrum, K. Tsaneva-Atanasova, T. F. Teshima.

The excitation of the tissue is described by the Karma model with a heterogeneous
pacemaking current $`I_{ext}(\mathbf{x})`$. The two folders solve it on the two
geometries used in the paper.

| folder | geometry | solver |
|---|---|---|
| [`karma_rect`](karma_rect) | rectangles of six aspect ratios at constant area | pseudo-spectral (cosine transform), no-flux walls |
| [`karma_gnode`](karma_gnode) | the G-node pattern: source, node and tail | linear finite elements on a triangle mesh |

In `karma_rect` the pacemaking regions are chained along the walls, which produces
the planar, target and spiral waves of the experiments. In `karma_gnode` the
pacemaking current follows the HCN4 level predicted from the outline alone, and a
further script adds the HCN block of ivabradine, which slows the beat and moves the
place where it starts.

Each folder has its own README with the equations, the parameters, a quick start and
a figure.

## Requirements

MATLAB (tested with R2025a). `karma_gnode` needs the PDE Toolbox to build the mesh;
`karma_rect` can use the Parallel Computing Toolbox for the ensemble, but runs
without it. Everything else is plain MATLAB.

## Quick start

```matlab
cd karma_rect;  run_example      % one realisation on a rectangle, with a movie
cd karma_gnode; minimal_run      % one G-node: mesh, integration, kymograph
cd karma_gnode; drug_run         % the same G-node under the HCN block
```

## License

MIT, see [`LICENSE`](LICENSE).

## Contact

Nicolás Verschueren van Rees: nv277@exeter.ac.uk
