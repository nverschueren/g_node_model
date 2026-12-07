# Karma model on rectangular domains

Minimal code to reproduce the simulations of the Karma model on rectangular domains, with Neumann (no-flux) boundary conditions and a heterogeneous external current. This is part of the simulations in the paper (under revision):

*Geometric Confinement Enables Detection of Drug Responses through Spatial Changes in Autonomous Cardiac Excitation Supported by Reaction–Diffusion Modeling*

 by

 *Ryuya Kida, Mrinalini Gupta, Nicolás Verschueren van Rees, Kateryna Nechyporenko, Akari Masuda, Yuta Tanimura, Alonso Ingar Romero, Hiroki Onoe, Joe Alexander, Bernhard Wolfrum, Krasimira Tsaneva-Atanasova, Tetsuhiko F. Teshima*

![Example](figs/example.png)

Two realisations made with this code (`heterogeneity.m`, `phase_init.m`, `karma_rect.m`, seeds 2 and 1). Left/top: the external current $`I_{ext}`$, with pacemaker blobs chained along the walls and weak secondary blobs. Right/bottom: the excitation $`E`$ after the transient. In the square domain the waves interact in a complex way; in the long domain ($`AR=6.67`$) the pacemakers at one end send a train of planar waves.

## Requirements

- **MATLAB:** tested with R2025a. No toolboxes are needed for a single run.
- Parallel Computing Toolbox (optional): `parfor` for the ensemble. Without it, the loop runs serially.

## Files

| file | what it does |
|---|---|
| `karma_rect.m` | time stepper: semi-implicit Euler, cosine (DCT) transform in space, no-flux walls |
| `heterogeneity.m` | builds the external current $`I_{ext}(x,y)`$ |
| `phase_init.m` | initial condition with a phase difference between pacemakers (optional) |
| `run_example.m` | example: one realisation with a movie, or an ensemble |

## Quick start

```matlab
run_example          % ensemble = false: one realisation and a movie
```

## Model

```math
\partial_t E = D\nabla^2 E - E + 2\,(E^* - n^M)(E^2 - \delta E^3) + I_{ext}(x,y),
\qquad
\partial_t n = \epsilon\left(\frac{g(E)}{n_B} - n\right),
\qquad g(E) = \max(E-1,\,0),
```

with no-flux boundary conditions.

### Parameters (Fig. 2)

| $`D`$ | $`E^*`$ | $`M`$ | $`\delta`$ | $`\epsilon`$ | $`n_B`$ | $`dx`$ | $`dt`$ |
|---|---|---|---|---|---|---|---|
| 1.2 | 1.35 | 3 | 0.25 | 0.02 | 0.4 | 0.2 | 0.005 |

### Domains (constant area)

| AR | 1.00 | 1.25 | 1.67 | 2.50 | 5.00 | 6.67 |
|---|---|---|---|---|---|---|
| $`N_x`$ | 150 | 168 | 194 | 237 | 335 | 387 |
| $`N_y`$ | 150 | 134 | 116 | 95 | 67 | 58 |

## Heterogeneity $`I_{ext}`$

Experimentally, we observe more activity at the borders and corners of the rectangular domains. We capture the heterogeneity in the external current $`I_{ext}(x,y)`$. To produce heterogeneous profiles resembling the experiment, the following procedure is applied:

- We consider $`N(=20)`$ main Gaussian blobs, $`I_{max}\exp\left(-|\mathbf{x}-\mathbf{x}_k|^2/(2\sigma^2)\right)`$, with prescribed amplitude $`I_{max}(=0.4)`$ and width $`\sigma(=7)`$ grid points ($`1.4`$ length units).
- Each blob is assigned to the border with a given probability $`p_b(=0.95)`$, and to the interior otherwise.
- **Border blobs** form a single connected chain: the first one is placed at a random position on a random wall; each subsequent one is placed $`1.5\sigma`$ further along the wall, in a direction chosen at random once, turning the corner when the chain reaches the end of the wall.
- **Interior blobs** form a straight line: the first one is placed at a random position at least $`2\sigma`$ away from the walls, the second $`1.5\sigma`$ away in a random direction, and the following ones continue along that line (staying $`2\sigma`$ away from the walls).
- Finally, $`50`$ weak secondary blobs (amplitude $`I_{max}/5`$, width $`3`$ grid points) are added at uniformly random positions, representing the low-level background activity. The background is otherwise $`I_{ext}=0`$.

The same rule, with the same parameters, is used for all aspect ratios; only the random seed changes between realisations.

```matlab
I = heterogeneity(Nx, Ny, 20, 7, 0.4);                 % Fig. 2 values
I = heterogeneity(Nx, Ny, 20, 7, 0.4, 'seed', 1);      % reproducible
```

| argument | Fig. 2 | meaning |
|---|---|---|
| `N_blobs` | 20 | number of main blobs |
| `sigma` | 7 | blob width (grid points) |
| `I_max` | 0.4 | blob amplitude |
| `'p_border'` | 0.95 | probability that a blob joins the border chain |
| `'n_sec'`, `'sigma_sec'`, `'amp_sec'` | 50, 3, `I_max/5` | weak secondary blobs |

## Initial condition

`heterogeneity.m` creates the pacemakers: regions where $`I_{ext}`$ is large enough for the tissue to fire on its own. `phase_init.m` builds an initial condition in which the pacemakers start out of phase: clusters touching a wall start excited, interior clusters start refractory. This favours, but is not required for, spiral waves: spirals also appear when starting from rest ($`E=n=0`$).

```matlab
[u0, v0] = phase_init(I, 0.4);   % or u0 = zeros(Nx, Ny); v0 = u0;
```

## License

MIT, see [`LICENSE`](../LICENSE).

## Contact

Nicolás Verschueren van Rees: nv277@exeter.ac.uk