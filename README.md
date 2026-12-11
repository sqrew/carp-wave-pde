# carp-wave-pde

Standalone 3D Wave, Acoustics, Klein-Gordon, Nonlinear Duffing, Coupled Excitable-Media ($\Phi, \Psi$), **`AwakeBrick64` + `1-u32` (`pack2x16float`) Sparse Wavefront CA**, and **3D Geometric Multigrid V-Cycle** PDE library for Carp, built on [`carp-blas`](../carp-blas):

- **`WavePde` (`wave_pde.carp` + `wave_pde_bits.h`)**:
  - **19-Point $O(k^4)$-Isotropic & Cut-Cell Flux-Form 3D Laplacian** around curved SDF obstacles and cavity walls (`0.0` leakage!).
  - **Symplectic Euler & Velocity-Verlet Time Integrators** preserving discrete 19-point Hamiltonian wave energy (`WavePde.hamiltonian-energy-phi`).
  - **Klein-Gordon, Cubic Duffing & Coupled $\Phi \to \Psi$ Excitable Media** (`WavePdeParams`).
- **`WaveSparseCA` (`wave_sparse_ca.carp` + `wave_pde_bits.h`)**:
  - **`1-u32` (`4 bytes/voxel`) IEEE `FP16` `(p, v)` Codec** (`pack2x16float`) inside `PyramidBlas64` (`0 bytes/voxel` in quiescent space, `FOLD_BIT` inline solid obstacle bricks using `0` `RingPool` slots).
  - **Two-Pass In-Place Symplectic Leapfrog** (`kick-v` $\to$ `drift-p`, zero ping-pong buffer!) with automatic 18-neighbor **`AwakeBrick64` frontier halo dilation** ahead of expanding shockwaves and hysteresis sleep/GC recycling quiescent bricks back to `RingPool`.
- **`WaveMultigrid` (`wave_multigrid.carp` + `wave_pde_bits.h`)**:
  - **Preallocated Zero-Malloc 3D Geometric Multigrid V-Cycle** (`dim -> dim/2 -> ... -> 4`) solving $(-\nabla^2 + \sigma) u = \text{rhs}$ across periodic, Neumann (auto zero-mean gauge), and Dirichlet domains with internal solid Neumann obstacles (`> 10⁵×` residual drop in `8` V-cycles).
  - **MAC Face-Staggered Helmholtz-Hodge Velocity Projection** (`WaveMultigrid.project-mac-velocity!`) projecting 3D flows to $\nabla\cdot\mathbf{u} \approx 0$ around solid obstacles.
- **`WavePdeWGSL` (`wave_pde_wgsl.carp`)**:
  - `laplacian19-apron-helpers-wgsl`, `wave-step-wgsl`, & `pack-wave-envelope-atlas-wgsl`
  - `sparse-wave-ca-wgsl` — `AwakeBrick64` + `1-u32` `pack2x16float` in-place GPU wave CA compute shader
  - `multigrid-vcycle-wgsl` — GPU Red-Black Gauss-Seidel + restriction + `3:1` trilinear prolongation V-Cycle shader

## Usage

```clojure
(load "../carp-wave-pde/carp-wave-pde.carp")
```
