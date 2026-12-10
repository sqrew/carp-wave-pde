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

#endif /* CARP_WAVE_PDE_BITS_H */
