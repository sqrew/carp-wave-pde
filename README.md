# carp-wave-pde

Standalone 3D Wave, Acoustics, Klein-Gordon, Nonlinear Duffing, and Coupled Excitable-Media ($\Phi, \Psi$) PDE library for Carp, loading [`carp-blas`](../carp-blas) for sparse-brick layout and cooperative `(B+2)³` shared-memory halo aprons:

- **`WavePde` (`wave_pde.carp` + `wave_pde_bits.h`)**:
  - **19-Point $O(k^4)$-Isotropic 3D Laplacian** (`(2 * face_sum + edge_sum - 24 * center) / 6`) in open media, seamlessly transitioning to a **self-adjoint 19-point cut-cell flux-form Laplacian** with symmetric diagonal edge conductances $\min(\beta_a, \beta_b)$ around curved SDF obstacles and cavity walls (`0.0` leakage!).
  - **Symplectic Euler & Velocity-Verlet Time Integrators** (`WAVE_INTEGRATOR_SYMPLECTIC_EULER`, `WAVE_INTEGRATOR_VELOCITY_VERLET`) preserving the exact discrete 19-point Hamiltonian wave energy (`WavePde.hamiltonian-energy-phi`) without secular drift.
  - **Klein-Gordon, Cubic Duffing & Coupled $\Phi \to \Psi$ Excitable Media** (`WavePdeParams.undamped-acoustics`, `klein-gordon-duffing`, `excitable-coupled`): fast-carrier wave envelope $E_{\text{env}} = \Phi^2 + 0.35\,\dot{\Phi}^2$ and high-curvature spark drive exciting slow propagating bistable $\Psi$ waves.
- **`WavePdeWGSL` (`wave_pde_wgsl.carp`)**:
  - `WavePdeWGSL.laplacian19-apron-helpers-wgsl` — Composable `(B+2)³` LDS apron 19-point isotropic & cut-cell flux-form Laplacian helpers.
  - `WavePdeWGSL.wave-step-wgsl` — Dawn/Tint-strict indirect sparse-brick (`B=4 -> 6³` apron, `B=8 -> 10³` apron) coupled $(\Phi, \dot{\Phi}, \Psi, \dot{\Psi})$ compute shader (`0` early returns above `workgroupBarrier()`).
  - `WavePdeWGSL.pack-wave-envelope-atlas-wgsl` — Indirect `2×`-downsampled guttered (`B=8 -> 6³`, `B=4 -> 4³`) wave-envelope `rgba16float` 3D brick atlas packer compute shader.

## Usage

```clojure
(load "../carp-wave-pde/carp-wave-pde.carp")
```
