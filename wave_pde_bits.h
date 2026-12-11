#ifndef CARP_WAVE_PDE_BITS_H
#define CARP_WAVE_PDE_BITS_H

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

static inline int cwpde_coord_n(int c, int n, int wall_mode) {
    if (wall_mode != 0) {
        return (c < 0) ? 0 : ((c >= n) ? (n - 1) : c);
    }
    int r = c % n;
    return (r < 0) ? (r + n) : r;
}

static inline int cwpde_idx3(int x, int y, int z, int n) {
    return (z * n + y) * n + x;
}

static inline double cwpde_clampd(double v, double lo, double hi) {
    return (v < lo) ? lo : ((v > hi) ? hi : v);
}

/* Bake Cut-Cell SDF Porosity (alpha) & 6 Symmetric Staggered Face Apertures (beta_{a,+/-}) */
static inline void cwpde_bake_cutcells_c(
    int n,
    double cell_h,
    int wall_mode,
    const double* sdf,
    double* alpha_out,
    double* apertures_out
) {
    const double h_safe = (cell_h > 0.5) ? cell_h : 0.5;
    const int tot = n * n * n;
    for (int i = 0; i < tot; i++) {
        alpha_out[i] = cwpde_clampd(0.5 + sdf[i] / h_safe, 0.0, 1.0);
    }
    const int dx[6] = { 1, -1,  0,  0,  0,  0};
    const int dy[6] = { 0,  0,  1, -1,  0,  0};
    const int dz[6] = { 0,  0,  0,  0,  1, -1};
    for (int z = 0; z < n; z++) {
        for (int y = 0; y < n; y++) {
            for (int x = 0; x < n; x++) {
                const int idx = cwpde_idx3(x, y, z, n);
                const double a_me = alpha_out[idx];
                const double s_me = sdf[idx];
                for (int f = 0; f < 6; f++) {
                    const int nx = x + dx[f], ny = y + dy[f], nz = z + dz[f];
                    double beta = 0.0;
                    if (!(wall_mode != 0 && (nx < 0 || nx >= n || ny < 0 || ny >= n || nz < 0 || nz >= n))) {
                        const int nidx = cwpde_idx3(
                            cwpde_coord_n(nx, n, wall_mode),
                            cwpde_coord_n(ny, n, wall_mode),
                            cwpde_coord_n(nz, n, wall_mode), n);
                        if (a_me > 0.01 && alpha_out[nidx] > 0.01) {
                            const double s_face = 0.5 * (s_me + sdf[nidx]);
                            beta = cwpde_clampd(0.5 + s_face / h_safe, 0.0, 1.0);
                        }
                    }
                    apertures_out[idx * 6 + f] = beta;
                }
            }
        }
    }
}

/* Evaluate 19-Point O(k^4)-Isotropic & Self-Adjoint Cut-Cell Flux-Form 3D Laplacian
 * on coupled (Phi, Psi) fields at voxel (x, y, z).
 * Uses symmetric edge conductances min(min(beta_i_a, beta_i_b), min(beta_k_-a, beta_k_-b))
 * so that <u, L v> == <L u, v> and 0.0 wave energy leaks across any solid SDF barrier! */
static inline void cwpde_eval_lap19_cell(
    int x, int y, int z,
    int n,
    double cell_h,
    int wall_mode,
    const double* sdf,
    const double* alpha,
    const double* apertures,
    const double* phi,
    const double* psi,
    double* out_lap_phi,
    double* out_lap_psi
) {
    const int idx = cwpde_idx3(x, y, z, n);
    const double a = alpha[idx];
    if (a <= 0.01) {
        *out_lap_phi = 0.0;
        *out_lap_psi = 0.0;
        return;
    }
    const double h_safe = (cell_h > 0.5) ? cell_h : 0.5;
    const double inv_h2 = 1.0 / (h_safe * h_safe);

    const double p0 = phi[idx], q0 = psi[idx];
    const int ix_p = cwpde_coord_n(x + 1, n, wall_mode), ix_m = cwpde_coord_n(x - 1, n, wall_mode);
    const int iy_p = cwpde_coord_n(y + 1, n, wall_mode), iy_m = cwpde_coord_n(y - 1, n, wall_mode);
    const int iz_p = cwpde_coord_n(z + 1, n, wall_mode), iz_m = cwpde_coord_n(z - 1, n, wall_mode);

    const int f_idx[6] = {
        cwpde_idx3(ix_p, y, z, n), cwpde_idx3(ix_m, y, z, n),
        cwpde_idx3(x, iy_p, z, n), cwpde_idx3(x, iy_m, z, n),
        cwpde_idx3(x, y, iz_p, n), cwpde_idx3(x, y, iz_m, n)
    };
    const double b[6] = {
        apertures[idx * 6 + 0], apertures[idx * 6 + 1],
        apertures[idx * 6 + 2], apertures[idx * 6 + 3],
        apertures[idx * 6 + 4], apertures[idx * 6 + 5]
    };

    /* 12 diagonal edges: pairs of face indices (fa, fb) and opposite faces (opp_a, opp_b) */
    const int e_dx[12]   = { 1, 1,-1,-1,  1, 1,-1,-1,  0, 0, 0, 0};
    const int e_dy[12]   = { 1,-1, 1,-1,  0, 0, 0, 0,  1, 1,-1,-1};
    const int e_dz[12]   = { 0, 0, 0, 0,  1,-1, 1,-1,  1,-1, 1,-1};
    const int e_fa[12]   = { 0, 0, 1, 1,  0, 0, 1, 1,  2, 2, 3, 3};
    const int e_fb[12]   = { 2, 3, 2, 3,  4, 5, 4, 5,  4, 5, 4, 5};
    const int e_oa[12]   = { 1, 1, 0, 0,  1, 1, 0, 0,  3, 3, 2, 2};
    const int e_ob[12]   = { 3, 2, 3, 2,  5, 4, 5, 4,  5, 4, 5, 4};

    bool full_open = (sdf[idx] > 3.5 * h_safe)
                  && (b[0] > 0.999 && b[1] > 0.999 && b[2] > 0.999
                   && b[3] > 0.999 && b[4] > 0.999 && b[5] > 0.999);
    if (wall_mode != 0 && (x < 2 || x >= n - 2 || y < 2 || y >= n - 2 || z < 2 || z >= n - 2)) {
        full_open = false;
    }

    if (full_open) {
        double fp = 0.0, fq = 0.0;
        for (int f = 0; f < 6; f++) {
            fp += phi[f_idx[f]];
            fq += psi[f_idx[f]];
        }
        double ep = 0.0, eq = 0.0;
        for (int e = 0; e < 12; e++) {
            const int eidx = cwpde_idx3(
                cwpde_coord_n(x + e_dx[e], n, wall_mode),
                cwpde_coord_n(y + e_dy[e], n, wall_mode),
                cwpde_coord_n(z + e_dz[e], n, wall_mode), n);
            ep += phi[eidx];
            eq += psi[eidx];
        }
        *out_lap_phi = ((2.0 * fp + ep - 24.0 * p0) * (1.0 / 6.0)) * inv_h2;
        *out_lap_psi = ((2.0 * fq + eq - 24.0 * q0) * (1.0 / 6.0)) * inv_h2;
        return;
    }

    double f_flux_p = 0.0, f_flux_q = 0.0;
    for (int f = 0; f < 6; f++) {
        f_flux_p += b[f] * (phi[f_idx[f]] - p0);
        f_flux_q += b[f] * (psi[f_idx[f]] - q0);
    }

    double e_flux_p = 0.0, e_flux_q = 0.0;
    for (int e = 0; e < 12; e++) {
        const int nx = x + e_dx[e], ny = y + e_dy[e], nz = z + e_dz[e];
        if (wall_mode != 0 && (nx < 0 || nx >= n || ny < 0 || ny >= n || nz < 0 || nz >= n)) {
            continue;
        }
        const int eidx = cwpde_idx3(
            cwpde_coord_n(nx, n, wall_mode),
            cwpde_coord_n(ny, n, wall_mode),
            cwpde_coord_n(nz, n, wall_mode), n);
        if (alpha[eidx] <= 0.01) continue;
        const double g_me = fmin(b[e_fa[e]], b[e_fb[e]]);
        const double g_nb = fmin(apertures[eidx * 6 + e_oa[e]], apertures[eidx * 6 + e_ob[e]]);
        const double g_sym = fmin(g_me, g_nb);
        if (g_sym > 0.0) {
            e_flux_p += g_sym * (phi[eidx] - p0);
            e_flux_q += g_sym * (psi[eidx] - q0);
        }
    }

    const double a_eff = (a > 0.18) ? a : 0.18;
    const double scale = inv_h2 / (6.0 * a_eff);
    *out_lap_phi = (2.0 * f_flux_p + e_flux_p) * scale;
    *out_lap_psi = (2.0 * f_flux_q + e_flux_q) * scale;
}

static inline void cwpde_compute_acc_c(
    int n,
    double cell_h,
    int wall_mode,
    const double* cfg, /* [c2_phi, m2_phi, duff_phi, damp_phi, c2_psi, bistab_psi, duff_psi, damp_psi, couple_g, env_thresh, spark_g, spark_thresh] */
    const double* sdf,
    const double* alpha,
    const double* apertures,
    const double* phi,
    const double* phi_v,
    const double* psi,
    const double* psi_v,
    const double* src_phi,
    double* acc_phi_out,
    double* acc_psi_out
) {
    const double c2_phi   = cfg[0];
    const double m2_phi   = cfg[1];
    const double duff_phi = cfg[2];
    const double damp_phi = cfg[3];
    const double c2_psi   = cfg[4];
    const double bi_psi   = cfg[5];
    const double duff_psi = cfg[6];
    const double damp_psi = cfg[7];
    const double couple_g = cfg[8];
    const double env_th   = cfg[9];
    const double spark_g  = cfg[10];
    const double spark_th = cfg[11];

    for (int z = 0; z < n; z++) {
        for (int y = 0; y < n; y++) {
            for (int x = 0; x < n; x++) {
                const int idx = cwpde_idx3(x, y, z, n);
                if (alpha[idx] <= 0.01) {
                    acc_phi_out[idx] = 0.0;
                    acc_psi_out[idx] = 0.0;
                    continue;
                }
                double lap_p = 0.0, lap_q = 0.0;
                cwpde_eval_lap19_cell(
                    x, y, z, n, cell_h, wall_mode,
                    sdf, alpha, apertures, phi, psi, &lap_p, &lap_q);

                const double p  = phi[idx], pv = phi_v[idx];
                const double q  = psi[idx], qv = psi_v[idx];

                acc_phi_out[idx] = c2_phi * lap_p - m2_phi * p - duff_phi * (p * p * p)
                                 - damp_phi * pv + src_phi[idx];

                const double env_phi = p * p + 0.35 * pv * pv;
                const double spark_e = fmax(env_phi, 0.42 * fabs(lap_p));
                const double drive   = couple_g * fmax(0.0, env_phi - env_th)
                                     + spark_g  * fmax(0.0, spark_e - spark_th);

                acc_psi_out[idx] = c2_psi * lap_q + drive + bi_psi * q
                                 - duff_psi * (q * q * q) - damp_psi * qv;
            }
        }
    }
}

/* Step Coupled 3D Wave / Klein-Gordon / Excitable-Media PDE:
 *   integrator == 0 : Symplectic Euler (`v += dt * a(phi)`, `phi += dt * v`)
 *   integrator == 1 : Velocity-Verlet  (`v_half = v + 0.5*dt*a(phi)`, `phi_new = phi + dt*v_half`, `v_new = v_half + 0.5*dt*a(phi_new)`) */
static inline void cwpde_step_c(
    int n,
    double cell_h,
    int wall_mode,
    int integrator,
    double dt,
    const double* cfg,
    const double* sdf,
    const double* alpha,
    const double* apertures,
    double* phi,
    double* phi_v,
    double* psi,
    double* psi_v,
    const double* src_phi,
    double* acc_phi_scratch,
    double* acc_psi_scratch
) {
    const int tot = n * n * n;
    cwpde_compute_acc_c(
        n, cell_h, wall_mode, cfg, sdf, alpha, apertures,
        phi, phi_v, psi, psi_v, src_phi, acc_phi_scratch, acc_psi_scratch);

    if (integrator == 0) {
        /* Symplectic Euler */
        for (int i = 0; i < tot; i++) {
            if (alpha[i] <= 0.01) {
                phi[i] = 0.0; phi_v[i] = 0.0; psi[i] = 0.0; psi_v[i] = 0.0;
                continue;
            }
            phi_v[i] += dt * acc_phi_scratch[i];
            phi[i]   += dt * phi_v[i];
            psi_v[i] += dt * acc_psi_scratch[i];
            psi[i]   += dt * psi_v[i];
        }
    } else {
        /* Symplectic Velocity-Verlet */
        const double hdt = 0.5 * dt;
        for (int i = 0; i < tot; i++) {
            if (alpha[i] <= 0.01) {
                phi[i] = 0.0; phi_v[i] = 0.0; psi[i] = 0.0; psi_v[i] = 0.0;
                continue;
            }
            phi_v[i] += hdt * acc_phi_scratch[i];
            phi[i]   += dt  * phi_v[i];
            psi_v[i] += hdt * acc_psi_scratch[i];
            psi[i]   += dt  * psi_v[i];
        }
        cwpde_compute_acc_c(
            n, cell_h, wall_mode, cfg, sdf, alpha, apertures,
            phi, phi_v, psi, psi_v, src_phi, acc_phi_scratch, acc_psi_scratch);
        for (int i = 0; i < tot; i++) {
            if (alpha[i] <= 0.01) continue;
            phi_v[i] += hdt * acc_phi_scratch[i];
            psi_v[i] += hdt * acc_psi_scratch[i];
        }
    }
}

/* Exact Discrete 19-Point Cut-Cell Hamiltonian Energy of the Phi Field:
 *   H = sum_{i in open} a_eff_i * (0.5 * phi_v^2 - 0.5 * c2_phi * phi_i * (L_19 phi)_i + 0.5 * m2 * phi^2 + 0.25 * duff * phi^4) */
static inline double cwpde_hamiltonian_energy_phi_c(
    int n,
    double cell_h,
    int wall_mode,
    const double* cfg,
    const double* sdf,
    const double* alpha,
    const double* apertures,
    const double* phi,
    const double* phi_v,
    const double* psi
) {
    const double c2_phi   = cfg[0];
    const double m2_phi   = cfg[1];
    const double duff_phi = cfg[2];
    double total_e = 0.0;
    for (int z = 0; z < n; z++) {
        for (int y = 0; y < n; y++) {
            for (int x = 0; x < n; x++) {
                const int idx = cwpde_idx3(x, y, z, n);
                const double a = alpha[idx];
                if (a <= 0.01) continue;
                const double a_eff = (a > 0.18) ? a : 0.18;
                double lap_p = 0.0, lap_q = 0.0;
                cwpde_eval_lap19_cell(
                    x, y, z, n, cell_h, wall_mode,
                    sdf, alpha, apertures, phi, psi, &lap_p, &lap_q);
                const double p  = phi[idx];
                const double pv = phi_v[idx];
                const double p2 = p * p;
                const double e_loc = 0.5 * pv * pv
                                   - 0.5 * c2_phi * p * lap_p
                                   + 0.5 * m2_phi * p2
                                   + 0.25 * duff_phi * p2 * p2;
                total_e += a_eff * e_loc;
            }
        }
    }
    return total_e;
}

/* ============================================================================
 * 2. `AwakeBrick64` + `1-u32` (`pack2x16float(p, v)`) Sparse Wavefront CA Core
 * ============================================================================
 * Packs `(p, v)` into ONE 32-bit `uint32_t` per voxel (`4 bytes/voxel` = 18x smaller
 * than dense `WavePdeGrid`, `0 bytes` in quiescent space!), matching WGSL's native
 * hardware `pack2x16float` / `unpack2x16float` bit-for-bit!
 *
 * Uses `PyramidBlas64` directory & headers directly:
 *   - `dir[bi] == 0`                          : Quiescent open medium `(p=0, v=0)` (`0` slots!)
 *   - `dir[bi] == (0x80000000u | 0x00FF0001u)`: Full `4x4x4` solid reflector brick (`0` slots!)
 *   - `dir[bi] == pid`                        : Unfolded brick in `RingPool`:
 *       - `headers[pid*8 + 2..3]` (`sol_lo/hi`): Per-voxel solid reflector `u64` bitmask
 *       - `headers[pid*8 + 4..5]` (`awk_lo/hi`): Active (`awake != 0`) brick flag
 *       - `pool_words[pid*64 + bit]`           : `lo16 = f16(p)`, `hi16 = f16(v)` */

#include <stdlib.h>

#define CWPDE_FOLD_BIT       0x80000000u
#define CWPDE_PAYLOAD30      0x3FFFFFFFu
#define CWPDE_SOLID_PAYLOAD  0x00FF0001u

/* Exact IEEE-754 binary32 -> binary16 (`S1 E5 M10`, round-to-nearest-even, clamp overflow to max finite 65504) */
static inline uint16_t cwpde_f32_to_f16(float vf) {
    uint32_t x;
    memcpy(&x, &vf, sizeof(uint32_t));
    uint32_t sign = (x >> 16u) & 0x8000u;
    int32_t  exp  = (int32_t)((x >> 23u) & 0xFFu) - 127 + 15;
    uint32_t mant = x & 0x007FFFFFu;

    if (exp <= 0) {
        if (exp < -10) return (uint16_t)sign;
        mant |= 0x00800000u;
        uint32_t shift = (uint32_t)(14 - exp);
        uint32_t half_bit = 1u << (shift - 1u);
        uint32_t rem_mask = half_bit - 1u;
        uint32_t h_m = mant >> shift;
        if ((mant & half_bit) && ((mant & rem_mask) || (h_m & 1u))) h_m++;
        return (uint16_t)(sign | h_m);
    }
    if (exp >= 31) {
        return (uint16_t)(sign | 0x7BFFu); /* Clamp to max finite f16 (+-65504.0) for wave stability! */
    }
    uint32_t h_m = mant >> 13u;
    uint32_t rem = mant & 0x1FFFu;
    if (rem > 0x1000u || (rem == 0x1000u && (h_m & 1u))) {
        h_m++;
        if (h_m >= 0x0400u) {
            h_m = 0u;
            exp++;
            if (exp >= 31) return (uint16_t)(sign | 0x7BFFu);
        }
    }
    return (uint16_t)(sign | ((uint32_t)exp << 10u) | h_m);
}

static inline float cwpde_f16_to_f32(uint16_t h) {
    uint32_t sign = ((uint32_t)(h & 0x8000u)) << 16u;
    uint32_t exp  = (h >> 10u) & 0x1Fu;
    uint32_t mant = h & 0x03FFu;
    uint32_t out;
    if (exp == 0u) {
        if (mant == 0u) {
            out = sign;
        } else {
            exp = 1u;
            while ((mant & 0x0400u) == 0u) {
                mant <<= 1u;
                exp--;
            }
            mant &= 0x03FFu;
            out = sign | ((exp + (127u - 15u)) << 23u) | (mant << 13u);
        }
    } else if (exp == 31u) {
        out = sign | ((30u + (127u - 15u)) << 23u) | (0x03FFu << 13u);
    } else {
        out = sign | ((exp + (127u - 15u)) << 23u) | (mant << 13u);
    }
    float rf;
    memcpy(&rf, &out, sizeof(float));
    return rf;
}

static inline uint32_t cwpde_pack_pv16(double p, double v) {
    uint32_t lo = (uint32_t)cwpde_f32_to_f16((float)p);
    uint32_t hi = (uint32_t)cwpde_f32_to_f16((float)v);
    return lo | (hi << 16u);
}

static inline void cwpde_unpack_pv16(uint32_t w, double* out_p, double* out_v) {
    *out_p = (double)cwpde_f16_to_f32((uint16_t)(w & 0xFFFFu));
    *out_v = (double)cwpde_f16_to_f32((uint16_t)(w >> 16u));
}

/* Query cell `(vx, vy, vz)` in `WaveSparseCA`:
 *   Returns `1` if solid obstacle/wall (zero-flux reflector!), else `0` and writes `*out_p`. */
static inline int cwpde_sparse_read_p(
    const uint32_t* dir,
    const uint32_t* hdr_words,
    const uint32_t* pool_words,
    int bdim,
    int wall_mode,
    int vx, int vy, int vz,
    double* out_p
) {
    int dim = bdim * 4;
    if (vx < 0 || vx >= dim || vy < 0 || vy >= dim || vz < 0 || vz >= dim) {
        if (wall_mode != 0) return 1; /* Closed cavity wall -> zero-flux Neumann reflector! */
        vx = cwpde_coord_n(vx, dim, 0);
        vy = cwpde_coord_n(vy, dim, 0);
        vz = cwpde_coord_n(vz, dim, 0);
    }
    int bx = vx >> 2, by = vy >> 2, bz = vz >> 2;
    uint32_t slot = dir[(bz * bdim + by) * bdim + bx];
    if (slot == 0u) {
        *out_p = 0.0;
        return 0;
    }
    if ((slot & CWPDE_FOLD_BIT) != 0u) {
        if ((slot & CWPDE_PAYLOAD30) == CWPDE_SOLID_PAYLOAD) return 1;
        *out_p = (double)cwpde_f16_to_f32((uint16_t)(slot & 0xFFFFu));
        return 0;
    }
    uint32_t pid = slot & CWPDE_PAYLOAD30;
    int bit = ((vz & 3) << 4) | ((vy & 3) << 2) | (vx & 3);
    uint32_t sol_w = (bit < 32) ? hdr_words[pid * 8u + 2u] : hdr_words[pid * 8u + 3u];
    if (((sol_w >> (bit & 31)) & 1u) != 0u) return 1;

    uint32_t raw = pool_words[pid * 64u + (uint32_t)bit];
    *out_p = (double)cwpde_f16_to_f32((uint16_t)(raw & 0xFFFFu));
    return 0;
}

/* Self-adjoint 19-point O(k^4) isotropic zero-flux Laplacian on `1-u32` `PyramidBlas64`!
 * Diagonal edge `(dx, dy, dz)` is active iff BOTH intermediate face neighbors AND the diagonal
 * cell itself are open (`!solid`), guaranteeing exact `<p, L q> == <L p, q>` and `0.0` wall leakage! */
static inline double cwpde_sparse_lap19(
    const uint32_t* dir,
    const uint32_t* hdr_words,
    const uint32_t* pool_words,
    int bdim,
    int wall_mode,
    double inv_h2,
    int vx, int vy, int vz,
    double p0
) {
    const int f_dx[6] = { 1, -1,  0,  0,  0,  0};
    const int f_dy[6] = { 0,  0,  1, -1,  0,  0};
    const int f_dz[6] = { 0,  0,  0,  0,  1, -1};
    double f_val[6];
    int    f_open[6];
    double f_flux = 0.0;
    for (int f = 0; f < 6; f++) {
        double pn = 0.0;
        int is_sol = cwpde_sparse_read_p(dir, hdr_words, pool_words, bdim, wall_mode,
                                         vx + f_dx[f], vy + f_dy[f], vz + f_dz[f], &pn);
        f_open[f] = !is_sol;
        f_val[f]  = pn;
        if (!is_sol) f_flux += (pn - p0);
    }

    const int e_dx[12] = { 1, 1,-1,-1,  1, 1,-1,-1,  0, 0, 0, 0};
    const int e_dy[12] = { 1,-1, 1,-1,  0, 0, 0, 0,  1, 1,-1,-1};
    const int e_dz[12] = { 0, 0, 0, 0,  1,-1, 1,-1,  1,-1, 1,-1};
    const int e_fa[12] = { 0, 0, 1, 1,  0, 0, 1, 1,  2, 2, 3, 3};
    const int e_fb[12] = { 2, 3, 2, 3,  4, 5, 4, 5,  4, 5, 4, 5};
    double e_flux = 0.0;
    for (int e = 0; e < 12; e++) {
        if (f_open[e_fa[e]] && f_open[e_fb[e]]) {
            double pe = 0.0;
            int esol = cwpde_sparse_read_p(dir, hdr_words, pool_words, bdim, wall_mode,
                                           vx + e_dx[e], vy + e_dy[e], vz + e_dz[e], &pe);
            if (!esol) e_flux += (pe - p0);
        }
    }
    return ((2.0 * f_flux + e_flux) * (1.0 / 6.0)) * inv_h2;
}

/* Pass A (In-Place Velocity Kick across `n_active` compacted awake bricks):
 * Reads ONLY `lo16` (`p^n`) from neighbors, updates ONLY `hi16` (`v^{n+1}`) in-place!
 * Zero ping-pong buffer & 100% order-independent! */
static inline void cwpde_sparse_kick_v_c(
    const uint32_t* dir,
    const uint32_t* hdr_words,
    uint32_t* pool_words,
    int bdim,
    int wall_mode,
    const int* active_bricks,
    int n_active,
    double cell_h,
    double dt,
    double c2,
    double m2,
    double duffing,
    double damping
) {
    const double h_safe = (cell_h > 1.0e-6) ? cell_h : 1.0;
    const double inv_h2 = 1.0 / (h_safe * h_safe);
    const int bdim2 = bdim * bdim;

    for (int k = 0; k < n_active; k++) {
        int bi = active_bricks[k];
        uint32_t slot = dir[bi];
        if (slot == 0u || (slot & CWPDE_FOLD_BIT) != 0u) continue;
        uint32_t pid = slot & CWPDE_PAYLOAD30;

        int bz  = bi / bdim2;
        int rem = bi - bz * bdim2;
        int by  = rem / bdim;
        int bx  = rem - by * bdim;

        uint64_t sol_mask = ((uint64_t)hdr_words[pid * 8u + 3u] << 32u) | (uint64_t)hdr_words[pid * 8u + 2u];
        uint32_t* bw = &pool_words[pid * 64u];

        for (int lz = 0; lz < 4; lz++) {
            for (int ly = 0; ly < 4; ly++) {
                for (int lx = 0; lx < 4; lx++) {
                    int bit = (lz << 4) | (ly << 2) | lx;
                    if (((sol_mask >> bit) & 1ULL) != 0ULL) {
                        bw[bit] = 0u;
                        continue;
                    }
                    uint32_t raw = bw[bit];
                    uint16_t p_h = (uint16_t)(raw & 0xFFFFu);
                    double p0 = (double)cwpde_f16_to_f32(p_h);
                    double v0 = (double)cwpde_f16_to_f32((uint16_t)(raw >> 16u));

                    double lap = cwpde_sparse_lap19(dir, hdr_words, pool_words, bdim, wall_mode, inv_h2,
                                                    bx * 4 + lx, by * 4 + ly, bz * 4 + lz, p0);
                    double acc = c2 * lap - m2 * p0 - duffing * (p0 * p0 * p0) - damping * v0;
                    double v1  = v0 + dt * acc;
                    uint16_t v_h = cwpde_f32_to_f16((float)v1);
                    bw[bit] = (uint32_t)p_h | ((uint32_t)v_h << 16u);
                }
            }
        }
    }
}

/* Pass B (In-Place Position Drift + 27-Bit Halo Dilation Mask + Peak Amplitude Telemetry):
 * Updates `p^{n+1} = p^n + dt * v^{n+1}` in `lo16`, emits `out_dilate27[k]` bitmask of
 * face+edge neighbor bricks `(dz+1)*9 + (dy+1)*3 + (dx+1)` touched by active border cells
 * (`max(|p|, |v|) > wake_eps`), and writes `out_peaks[k] = max_{cell} max(|p|, |v|)`! */
static inline void cwpde_sparse_drift_p_c(
    const uint32_t* dir,
    const uint32_t* hdr_words,
    uint32_t* pool_words,
    const int* active_bricks,
    int n_active,
    double dt,
    double wake_eps,
    int* out_dilate27,
    double* out_peaks
) {
    for (int k = 0; k < n_active; k++) {
        int bi = active_bricks[k];
        uint32_t slot = dir[bi];
        out_dilate27[k] = 0;
        out_peaks[k]    = 0.0;
        if (slot == 0u || (slot & CWPDE_FOLD_BIT) != 0u) continue;
        uint32_t pid = slot & CWPDE_PAYLOAD30;

        uint64_t sol_mask = ((uint64_t)hdr_words[pid * 8u + 3u] << 32u) | (uint64_t)hdr_words[pid * 8u + 2u];
        uint32_t* bw = &pool_words[pid * 64u];

        int    dmask = 0;
        double peak  = 0.0;
        for (int lz = 0; lz < 4; lz++) {
            for (int ly = 0; ly < 4; ly++) {
                for (int lx = 0; lx < 4; lx++) {
                    int bit = (lz << 4) | (ly << 2) | lx;
                    if (((sol_mask >> bit) & 1ULL) != 0ULL) continue;

                    uint32_t raw = bw[bit];
                    double p0 = (double)cwpde_f16_to_f32((uint16_t)(raw & 0xFFFFu));
                    uint16_t vh = (uint16_t)(raw >> 16u);
                    double v1 = (double)cwpde_f16_to_f32(vh);

                    double p1 = p0 + dt * v1;
                    uint16_t ph = cwpde_f32_to_f16((float)p1);
                    double p1_q = (double)cwpde_f16_to_f32(ph);
                    bw[bit] = (uint32_t)ph | ((uint32_t)vh << 16u);

                    double amp = fmax(fabs(p1_q), fabs(v1));
                    if (amp > peak) peak = amp;

                    if (amp > wake_eps) {
                        int sx0 = (lx == 0) ? -1 : 0, sx1 = (lx == 3) ? 1 : 0;
                        int sy0 = (ly == 0) ? -1 : 0, sy1 = (ly == 3) ? 1 : 0;
                        int sz0 = (lz == 0) ? -1 : 0, sz1 = (lz == 3) ? 1 : 0;
                        for (int dz = sz0; dz <= sz1; dz++) {
                            for (int dy = sy0; dy <= sy1; dy++) {
                                for (int dx = sx0; dx <= sx1; dx++) {
                                    int manh = abs(dx) + abs(dy) + abs(dz);
                                    if (manh >= 1 && manh <= 2) {
                                        dmask |= (1 << ((dz + 1) * 9 + (dy + 1) * 3 + (dx + 1)));
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        out_dilate27[k] = dmask;
        out_peaks[k]    = peak;
    }
}

/* Discrete 19-Point Hamiltonian Wave Energy across active `AwakeBrick64` bricks! */
static inline double cwpde_sparse_energy_c(
    const uint32_t* dir,
    const uint32_t* hdr_words,
    const uint32_t* pool_words,
    int bdim,
    int wall_mode,
    const int* active_bricks,
    int n_active,
    double cell_h,
    double c2,
    double m2,
    double duffing
) {
    const double h_safe = (cell_h > 1.0e-6) ? cell_h : 1.0;
    const double inv_h2 = 1.0 / (h_safe * h_safe);
    const int bdim2 = bdim * bdim;
    double tot_e = 0.0;

    for (int k = 0; k < n_active; k++) {
        int bi = active_bricks[k];
        uint32_t slot = dir[bi];
        if (slot == 0u || (slot & CWPDE_FOLD_BIT) != 0u) continue;
        uint32_t pid = slot & CWPDE_PAYLOAD30;

        int bz  = bi / bdim2;
        int rem = bi - bz * bdim2;
        int by  = rem / bdim;
        int bx  = rem - by * bdim;

        uint64_t sol_mask = ((uint64_t)hdr_words[pid * 8u + 3u] << 32u) | (uint64_t)hdr_words[pid * 8u + 2u];
        const uint32_t* bw = &pool_words[pid * 64u];

        for (int lz = 0; lz < 4; lz++) {
            for (int ly = 0; ly < 4; ly++) {
                for (int lx = 0; lx < 4; lx++) {
                    int bit = (lz << 4) | (ly << 2) | lx;
                    if (((sol_mask >> bit) & 1ULL) != 0ULL) continue;
                    double p0, v0;
                    cwpde_unpack_pv16(bw[bit], &p0, &v0);
                    double lap = cwpde_sparse_lap19(dir, hdr_words, pool_words, bdim, wall_mode, inv_h2,
                                                    bx * 4 + lx, by * 4 + ly, bz * 4 + lz, p0);
                    double p2 = p0 * p0;
                    tot_e += 0.5 * v0 * v0 - 0.5 * c2 * p0 * lap + 0.5 * m2 * p2 + 0.25 * duffing * p2 * p2;
                }
            }
        }
    }
    return tot_e;
}

/* ============================================================================
 * 3. 3D Geometric Multigrid V-Cycle Solver (`(-nabla^2 + sigma) u = rhs`)
 *    & Incompressible Fluid / Acoustic Velocity Pressure Projection
 * ============================================================================
 * Supports:
 *   - `wall_mode == 0`: Periodic wrap
 *   - `wall_mode == 1`: Closed zero-flux Neumann walls (with automatic compatibility & zero-mean gauge when `sigma == 0`!)
 *   - `wall_mode == 2`: Homogeneous Dirichlet `u = 0` outer box walls
 *   - `solid[i] != 0` : Arbitrary internal solid Neumann obstacles (`0.0` flux across obstacle faces!) */

static inline void cwpde_mg_coarsen_solid_c(const uint8_t* fine_sol, int fn, uint8_t* coarse_sol) {
    int cn = fn >> 1;
    for (int cz = 0; cz < cn; cz++) {
        for (int cy = 0; cy < cn; cy++) {
            for (int cx = 0; cx < cn; cx++) {
                int open_cnt = 0;
                for (int dz = 0; dz < 2; dz++)
                    for (int dy = 0; dy < 2; dy++)
                        for (int dx = 0; dx < 2; dx++) {
                            int fi = cwpde_idx3(cx * 2 + dx, cy * 2 + dy, cz * 2 + dz, fn);
                            if (fine_sol[fi] == 0u) open_cnt++;
                        }
                /* Keep coarse cell open if at least half (`>= 4`) of its 8 children are open */
                coarse_sol[cwpde_idx3(cx, cy, cz, cn)] = (open_cnt >= 4) ? 0u : 1u;
            }
        }
    }
}

static inline void cwpde_mg_zero_mean_c(double* v, const uint8_t* sol, int n) {
    int tot = n * n * n;
    double s = 0.0;
    int cnt  = 0;
    for (int i = 0; i < tot; i++) {
        if (sol[i] == 0u) {
            s += v[i];
            cnt++;
        } else {
            v[i] = 0.0;
        }
    }
    if (cnt > 0) {
        double mean = s / (double)cnt;
        for (int i = 0; i < tot; i++) {
            if (sol[i] == 0u) v[i] -= mean;
        }
    }
}

/* Evaluate neighbor `(nx, ny, nz)` contribution for variable-conductance 7-point operator `(-nabla^2 + sigma)`:
 *   - Solid cell or Neumann outer boundary: conductance `0` (`*io_diag` unchanged)
 *   - Dirichlet outer boundary (`wall_mode == 2`): conductance `1` with boundary value `0.0` (`*io_diag += 1`)
 *   - Open neighbor: conductance `1` (`*io_diag += 1`, `*io_sum += u[nidx]`) */
static inline void cwpde_mg_accum_nb(
    const double* u,
    const uint8_t* sol,
    int n,
    int wall_mode,
    int nx, int ny, int nz,
    int* io_diag,
    double* io_sum
) {
    if (nx < 0 || nx >= n || ny < 0 || ny >= n || nz < 0 || nz >= n) {
        if (wall_mode == 0) {
            int wx = cwpde_coord_n(nx, n, 0);
            int wy = cwpde_coord_n(ny, n, 0);
            int wz = cwpde_coord_n(nz, n, 0);
            int ni = cwpde_idx3(wx, wy, wz, n);
            if (sol[ni] == 0u) {
                (*io_diag)++;
                *io_sum += u[ni];
            }
        } else if (wall_mode == 2) {
            (*io_diag)++; /* Dirichlet u = 0 outside box */
        }
        return;
    }
    int ni = cwpde_idx3(nx, ny, nz, n);
    if (sol[ni] == 0u) {
        (*io_diag)++;
        *io_sum += u[ni];
    }
}

/* Red-Black Gauss-Seidel (`RBGS`) Smoother (`iters` sweeps, `omega` relaxation ~ `1.0..1.15`) */
static inline void cwpde_mg_smooth_rbgs_c(
    double* u,
    const double* rhs,
    const uint8_t* sol,
    int n,
    double h,
    double sigma,
    int wall_mode,
    double omega,
    int iters
) {
    const double inv_h2 = 1.0 / (h * h);
    for (int it = 0; it < iters; it++) {
        for (int color = 0; color < 2; color++) {
            for (int z = 0; z < n; z++) {
                for (int y = 0; y < n; y++) {
                    int x_start = (z + y + color) & 1;
                    for (int x = x_start; x < n; x += 2) {
                        int idx = cwpde_idx3(x, y, z, n);
                        if (sol[idx] != 0u) {
                            u[idx] = 0.0;
                            continue;
                        }
                        int k_open = 0;
                        double nb_sum = 0.0;
                        cwpde_mg_accum_nb(u, sol, n, wall_mode, x + 1, y, z, &k_open, &nb_sum);
                        cwpde_mg_accum_nb(u, sol, n, wall_mode, x - 1, y, z, &k_open, &nb_sum);
                        cwpde_mg_accum_nb(u, sol, n, wall_mode, x, y + 1, z, &k_open, &nb_sum);
                        cwpde_mg_accum_nb(u, sol, n, wall_mode, x, y - 1, z, &k_open, &nb_sum);
                        cwpde_mg_accum_nb(u, sol, n, wall_mode, x, y, z + 1, &k_open, &nb_sum);
                        cwpde_mg_accum_nb(u, sol, n, wall_mode, x, y, z - 1, &k_open, &nb_sum);

                        double diag = (double)k_open * inv_h2 + sigma;
                        if (diag > 1.0e-15) {
                            double u_gs = (rhs[idx] + nb_sum * inv_h2) / diag;
                            u[idx] = (1.0 - omega) * u[idx] + omega * u_gs;
                        }
                    }
                }
            }
        }
    }
}

/* Compute residual `res = rhs - (-nabla^2 + sigma) u` and return L2 RMS residual over open cells! */
static inline double cwpde_mg_residual_c(
    const double* u,
    const double* rhs,
    const uint8_t* sol,
    int n,
    double h,
    double sigma,
    int wall_mode,
    double* out_res
) {
    const double inv_h2 = 1.0 / (h * h);
    double sum_r2 = 0.0;
    int open_cnt  = 0;

    for (int z = 0; z < n; z++) {
        for (int y = 0; y < n; y++) {
            for (int x = 0; x < n; x++) {
                int idx = cwpde_idx3(x, y, z, n);
                if (sol[idx] != 0u) {
                    if (out_res) out_res[idx] = 0.0;
                    continue;
                }
                int k_open = 0;
                double nb_sum = 0.0;
                cwpde_mg_accum_nb(u, sol, n, wall_mode, x + 1, y, z, &k_open, &nb_sum);
                cwpde_mg_accum_nb(u, sol, n, wall_mode, x - 1, y, z, &k_open, &nb_sum);
                cwpde_mg_accum_nb(u, sol, n, wall_mode, x, y + 1, z, &k_open, &nb_sum);
                cwpde_mg_accum_nb(u, sol, n, wall_mode, x, y - 1, z, &k_open, &nb_sum);
                cwpde_mg_accum_nb(u, sol, n, wall_mode, x, y, z + 1, &k_open, &nb_sum);
                cwpde_mg_accum_nb(u, sol, n, wall_mode, x, y, z - 1, &k_open, &nb_sum);

                double au = ((double)k_open * u[idx] - nb_sum) * inv_h2 + sigma * u[idx];
                double r  = rhs[idx] - au;
                if (out_res) out_res[idx] = r;
                sum_r2 += r * r;
                open_cnt++;
            }
        }
    }
    return (open_cnt > 0) ? sqrt(sum_r2 / (double)open_cnt) : 0.0;
}

/* Restrict fine residual (`fn^3`) -> coarse RHS (`(fn/2)^3`) via open-cell `2x2x2` average */
static inline void cwpde_mg_restrict_c(
    const double* fine_res,
    const uint8_t* fine_sol,
    int fn,
    const uint8_t* coarse_sol,
    double* coarse_rhs
) {
    int cn = fn >> 1;
    for (int cz = 0; cz < cn; cz++) {
        for (int cy = 0; cy < cn; cy++) {
            for (int cx = 0; cx < cn; cx++) {
                int ci = cwpde_idx3(cx, cy, cz, cn);
                if (coarse_sol[ci] != 0u) {
                    coarse_rhs[ci] = 0.0;
                    continue;
                }
                double s = 0.0;
                int cnt  = 0;
                for (int dz = 0; dz < 2; dz++)
                    for (int dy = 0; dy < 2; dy++)
                        for (int dx = 0; dx < 2; dx++) {
                            int fi = cwpde_idx3(cx * 2 + dx, cy * 2 + dy, cz * 2 + dz, fn);
                            if (fine_sol[fi] == 0u) {
                                s += fine_res[fi];
                                cnt++;
                            }
                        }
                coarse_rhs[ci] = (cnt > 0) ? (s / (double)cnt) : 0.0;
            }
        }
    }
}

/* Prolongate coarse error (`cn^3`) -> fine solution (`(2*cn)^3`) via cell-centered `3:1` trilinear weights! */
static inline void cwpde_mg_prolong_add_c(
    const double* coarse_e,
    const uint8_t* coarse_sol,
    int cn,
    int wall_mode,
    const uint8_t* fine_sol,
    double* fine_u
) {
    int fn = cn << 1;
    for (int fz = 0; fz < fn; fz++) {
        int cz0 = fz >> 1;
        int sz  = (fz & 1) ? 1 : -1;
        for (int fy = 0; fy < fn; fy++) {
            int cy0 = fy >> 1;
            int sy  = (fy & 1) ? 1 : -1;
            for (int fx = 0; fx < fn; fx++) {
                int fi = cwpde_idx3(fx, fy, fz, fn);
                if (fine_sol[fi] != 0u) continue;
                int cx0 = fx >> 1;
                int sx  = (fx & 1) ? 1 : -1;

                double acc = 0.0, wsum = 0.0;
                for (int kz = 0; kz < 2; kz++) {
                    int cz = cz0 + kz * sz;
                    double wz = kz ? 0.25 : 0.75;
                    for (int ky = 0; ky < 2; ky++) {
                        int cy = cy0 + ky * sy;
                        double wyz = wz * (ky ? 0.25 : 0.75);
                        for (int kx = 0; kx < 2; kx++) {
                            int cx = cx0 + kx * sx;
                            double w = wyz * (kx ? 0.25 : 0.75);
                            if (cx < 0 || cx >= cn || cy < 0 || cy >= cn || cz < 0 || cz >= cn) {
                                if (wall_mode == 0) {
                                    int wx = cwpde_coord_n(cx, cn, 0);
                                    int wy = cwpde_coord_n(cy, cn, 0);
                                    int wz_i = cwpde_coord_n(cz, cn, 0);
                                    int ci = cwpde_idx3(wx, wy, wz_i, cn);
                                    if (coarse_sol[ci] == 0u) { acc += w * coarse_e[ci]; wsum += w; }
                                } else if (wall_mode == 2) {
                                    wsum += w; /* Dirichlet 0 outside */
                                }
                            } else {
                                int ci = cwpde_idx3(cx, cy, cz, cn);
                                if (coarse_sol[ci] == 0u) {
                                    acc  += w * coarse_e[ci];
                                    wsum += w;
                                }
                            }
                        }
                    }
                }
                if (wsum > 1.0e-12) {
                    fine_u[fi] += acc / wsum;
                }
            }
        }
    }
}

/* Execute `num_vcycles` recursive Geometric Multigrid V-Cycles over a flat preallocated pyramid!
 *   - `lv_offs[0..num_levels-1]`: start index of each level `l` (`dim_l = top_n >> l`) in `u_pyr`, `rhs_pyr`, `res_pyr`, `sol_pyr`
 *   - `0` dynamic `malloc`s per solve! Returns final open-cell L2 RMS residual! */
static void cwpde_mg_vcycle_rec(
    int lv,
    int num_levels,
    int top_n,
    double top_h,
    double sigma,
    int wall_mode,
    int pre_smooth,
    int post_smooth,
    const int* lv_offs,
    double* u_pyr,
    double* rhs_pyr,
    double* res_pyr,
    const uint8_t* sol_pyr
) {
    int n   = top_n >> lv;
    int off = lv_offs[lv];
    double h = top_h * (double)(1 << lv);
    bool singular_neumann = (sigma <= 1.0e-15) && (wall_mode != 2);

    if (lv == num_levels - 1 || n <= 4) {
        cwpde_mg_smooth_rbgs_c(&u_pyr[off], &rhs_pyr[off], &sol_pyr[off], n, h, sigma, wall_mode, 1.0, 32);
        if (singular_neumann) cwpde_mg_zero_mean_c(&u_pyr[off], &sol_pyr[off], n);
        return;
    }

    cwpde_mg_smooth_rbgs_c(&u_pyr[off], &rhs_pyr[off], &sol_pyr[off], n, h, sigma, wall_mode, 1.08, pre_smooth);
    (void)cwpde_mg_residual_c(&u_pyr[off], &rhs_pyr[off], &sol_pyr[off], n, h, sigma, wall_mode, &res_pyr[off]);

    int coff = lv_offs[lv + 1];
    int cn   = n >> 1;
    cwpde_mg_restrict_c(&res_pyr[off], &sol_pyr[off], n, &sol_pyr[coff], &rhs_pyr[coff]);
    if (singular_neumann) cwpde_mg_zero_mean_c(&rhs_pyr[coff], &sol_pyr[coff], cn);
    memset(&u_pyr[coff], 0, (size_t)(cn * cn * cn) * sizeof(double));

    cwpde_mg_vcycle_rec(lv + 1, num_levels, top_n, top_h, sigma, wall_mode,
                        pre_smooth, post_smooth, lv_offs, u_pyr, rhs_pyr, res_pyr, sol_pyr);

    cwpde_mg_prolong_add_c(&u_pyr[coff], &sol_pyr[coff], cn, wall_mode, &sol_pyr[off], &u_pyr[off]);
    cwpde_mg_smooth_rbgs_c(&u_pyr[off], &rhs_pyr[off], &sol_pyr[off], n, h, sigma, wall_mode, 1.08, post_smooth);
    if (singular_neumann) cwpde_mg_zero_mean_c(&u_pyr[off], &sol_pyr[off], n);
}

static inline double cwpde_mg_solve_c(
    int num_levels,
    int top_n,
    double top_h,
    double sigma,
    int wall_mode,
    int num_vcycles,
    int pre_smooth,
    int post_smooth,
    const int* lv_offs,
    double* u_pyr,
    double* rhs_pyr,
    double* res_pyr,
    const uint8_t* sol_pyr
) {
    bool singular_neumann = (sigma <= 1.0e-15) && (wall_mode != 2);
    if (singular_neumann) {
        cwpde_mg_zero_mean_c(&rhs_pyr[0], &sol_pyr[0], top_n);
    }
    int vc = (num_vcycles > 0) ? num_vcycles : 1;
    for (int k = 0; k < vc; k++) {
        cwpde_mg_vcycle_rec(0, num_levels, top_n, top_h, sigma, wall_mode,
                            pre_smooth, post_smooth, lv_offs, u_pyr, rhs_pyr, res_pyr, sol_pyr);
    }
    return cwpde_mg_residual_c(&u_pyr[0], &rhs_pyr[0], &sol_pyr[0], top_n, top_h, sigma, wall_mode, &res_pyr[0]);
}

/* MAC Face-Staggered Helmholtz-Hodge Incompressible Velocity Projection:
 *   `ux[x,y,z]` = velocity on `+X` face `(x + 1/2, y, z)` between `(x,y,z)` and `(x+1,y,z)` (analogous for `uy`, `uz`).
 *   1. Enforces `0.0` normal velocity across all solid obstacle & closed wall faces
 *   2. Computes exact FVM cell divergence `rhs_i = -(div u*)_i`
 *   3. Solves `(-nabla_h^2) p = -div u*` via Multigrid V-Cycles (`A_h == -div_face(grad_face)` identically!)
 *   4. Subtracts `u_face <- u*_face - (p_plus - p_minus)/h` on all open faces => `div u == 0` to V-cycle precision! */
static inline int cwpde_mg_face_open(const uint8_t* sol, int n, int wall_mode, int x0, int y0, int z0, int x1, int y1, int z1, int* out_i1) {
    if (sol[cwpde_idx3(x0, y0, z0, n)] != 0u) return 0;
    if (x1 < 0 || x1 >= n || y1 < 0 || y1 >= n || z1 < 0 || z1 >= n) {
        if (wall_mode != 0) return 0; /* Closed Neumann wall face */
        x1 = cwpde_coord_n(x1, n, 0);
        y1 = cwpde_coord_n(y1, n, 0);
        z1 = cwpde_coord_n(z1, n, 0);
    }
    int i1 = cwpde_idx3(x1, y1, z1, n);
    if (sol[i1] != 0u) return 0;
    *out_i1 = i1;
    return 1;
}

static inline double cwpde_mg_eval_mac_divergence_c(
    double* ux, double* uy, double* uz,
    const uint8_t* sol,
    int n, double h, int wall_mode,
    double* out_neg_div
) {
    const double inv_h = 1.0 / h;
    int dummy = 0;
    /* Zero normal velocity on all impermeable solid / closed-wall faces first */
    for (int z = 0; z < n; z++) {
        for (int y = 0; y < n; y++) {
            for (int x = 0; x < n; x++) {
                int idx = cwpde_idx3(x, y, z, n);
                if (!cwpde_mg_face_open(sol, n, wall_mode, x, y, z, x + 1, y, z, &dummy)) ux[idx] = 0.0;
                if (!cwpde_mg_face_open(sol, n, wall_mode, x, y, z, x, y + 1, z, &dummy)) uy[idx] = 0.0;
                if (!cwpde_mg_face_open(sol, n, wall_mode, x, y, z, x, y, z + 1, &dummy)) uz[idx] = 0.0;
            }
        }
    }

    double sum_d2 = 0.0;
    int cnt = 0;
    for (int z = 0; z < n; z++) {
        for (int y = 0; y < n; y++) {
            for (int x = 0; x < n; x++) {
                int idx = cwpde_idx3(x, y, z, n);
                if (sol[idx] != 0u) {
                    if (out_neg_div) out_neg_div[idx] = 0.0;
                    continue;
                }
                double fx_p = ux[idx];
                double fx_m = (x > 0) ? ux[cwpde_idx3(x - 1, y, z, n)] : ((wall_mode == 0) ? ux[cwpde_idx3(n - 1, y, z, n)] : 0.0);
                double fy_p = uy[idx];
                double fy_m = (y > 0) ? uy[cwpde_idx3(x, y - 1, z, n)] : ((wall_mode == 0) ? uy[cwpde_idx3(x, n - 1, z, n)] : 0.0);
                double fz_p = uz[idx];
                double fz_m = (z > 0) ? uz[cwpde_idx3(x, y, z - 1, n)] : ((wall_mode == 0) ? uz[cwpde_idx3(x, y, n - 1, n)] : 0.0);

                double div = ((fx_p - fx_m) + (fy_p - fy_m) + (fz_p - fz_m)) * inv_h;
                if (out_neg_div) out_neg_div[idx] = -div;
                sum_d2 += div * div;
                cnt++;
            }
        }
    }
    return (cnt > 0) ? sqrt(sum_d2 / (double)cnt) : 0.0;
}

static inline void cwpde_mg_subtract_mac_grad_p_c(
    double* ux, double* uy, double* uz,
    const double* p,
    const uint8_t* sol,
    int n, double h, int wall_mode
) {
    const double inv_h = 1.0 / h;
    for (int z = 0; z < n; z++) {
        for (int y = 0; y < n; y++) {
            for (int x = 0; x < n; x++) {
                int i0 = cwpde_idx3(x, y, z, n);
                int i1 = 0;
                if (cwpde_mg_face_open(sol, n, wall_mode, x, y, z, x + 1, y, z, &i1)) ux[i0] -= (p[i1] - p[i0]) * inv_h;
                else ux[i0] = 0.0;
                if (cwpde_mg_face_open(sol, n, wall_mode, x, y, z, x, y + 1, z, &i1)) uy[i0] -= (p[i1] - p[i0]) * inv_h;
                else uy[i0] = 0.0;
                if (cwpde_mg_face_open(sol, n, wall_mode, x, y, z, x, y, z + 1, &i1)) uz[i0] -= (p[i1] - p[i0]) * inv_h;
                else uz[i0] = 0.0;
            }
        }
    }
}

#endif /* CARP_WAVE_PDE_BITS_H */
