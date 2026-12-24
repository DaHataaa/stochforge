/*
 * stochforge_native.c - native core for stochforge: exact Markov-chain kernels and a
 * multi-threaded Gillespie SSA engine.  Built as a Windows x86-64 DLL.
 *
 * Compile with zig cc (clang):
 *   python -m ziglang cc -O3 -mavx2 -mfma -mbmi2 -mtune=znver1 -funroll-loops
 *       -fno-math-errno -fno-trapping-math -shared -o stochforge/native/stochforge_native.dll csrc/stochforge_native.c -lm
 *
 * Requirements: x86-64 CPU with AVX2+FMA (e.g. AMD Zen+, Intel Haswell+).
 */
#define _CRT_SECURE_NO_WARNINGS
#define STOCHFORGE_NATIVE_BUILD
#include "stochforge_native.h"

#include <windows.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ========================================================================== */
/*  CPU info                                                                  */
/* ========================================================================== */
ST_API int st_has_avx2(void) {
#ifdef __AVX2__
    return 1;
#else
    return 0;
#endif
}

ST_API int st_default_threads(void) {
    SYSTEM_INFO si;
    GetSystemInfo(&si);
    int n = (int)si.dwNumberOfProcessors;
    if (n < 1) n = 1;
    if (n > 128) n = 128;
    return n;
}

/* ========================================================================== */
/*  Inline-assembly AVX2/FMA kernels                                          */
/*  Only ymm0-ymm5 are used (volatile in the Windows x64 ABI).                */
/* ========================================================================== */
__attribute__((target("avx2,fma")))
ST_API void st_axpy_avx2(int n, double alpha, const double *x, double *y) {
    int i = 0;
    /* Each ymm register holds 4 doubles (256 bit / 64 bit). */
    for (; i + 8 <= n; i += 8) {
        __asm__ volatile(
            "vbroadcastsd %[a], %%ymm2\n\t"
            "vmovupd (%[y]), %%ymm0\n\t"
            "vmovupd 32(%[y]), %%ymm1\n\t"
            "vfmadd231pd (%[x]), %%ymm2, %%ymm0\n\t"
            "vfmadd231pd 32(%[x]), %%ymm2, %%ymm1\n\t"
            "vmovupd %%ymm0, (%[y])\n\t"
            "vmovupd %%ymm1, 32(%[y])\n\t"
            :
            : [x] "r"(x + i), [y] "r"(y + i), [a] "m"(alpha)
            : "ymm0", "ymm1", "ymm2", "memory");
    }
    for (; i < n; ++i) y[i] += alpha * x[i];
}

__attribute__((target("avx2,fma")))
ST_API double st_dot_avx2(int n, const double *x, const double *y) {
    int pairs = n / 16;
    int i = pairs * 16;
    double result = 0.0;
    if (pairs > 0) {
        const double *px = x;
        const double *py = y;
        int cnt = pairs;
        __asm__ volatile(
            "vxorpd %%ymm0, %%ymm0, %%ymm0\n\t"
            "vxorpd %%ymm1, %%ymm1, %%ymm1\n\t"
            "vxorpd %%ymm2, %%ymm2, %%ymm2\n\t"
            "vxorpd %%ymm3, %%ymm3, %%ymm3\n\t"
            "1:\n\t"
            "vmovupd (%[px]), %%ymm4\n\t"
            "vfmadd231pd (%[py]), %%ymm4, %%ymm0\n\t"
            "vmovupd 32(%[px]), %%ymm5\n\t"
            "vfmadd231pd 32(%[py]), %%ymm5, %%ymm1\n\t"
            "vmovupd 64(%[px]), %%ymm4\n\t"
            "vfmadd231pd 64(%[py]), %%ymm4, %%ymm2\n\t"
            "vmovupd 96(%[px]), %%ymm5\n\t"
            "vfmadd231pd 96(%[py]), %%ymm5, %%ymm3\n\t"
            "add $128, %[px]\n\t"
            "add $128, %[py]\n\t"
            "decl %[cnt]\n\t"
            "jnz 1b\n\t"
            "vaddpd %%ymm1, %%ymm0, %%ymm0\n\t"
            "vaddpd %%ymm3, %%ymm2, %%ymm2\n\t"
            "vaddpd %%ymm2, %%ymm0, %%ymm0\n\t"
            "vextractf128 $1, %%ymm0, %%xmm1\n\t"
            "vaddpd %%xmm1, %%xmm0, %%xmm0\n\t"
            "vpermilpd $1, %%xmm0, %%xmm1\n\t"
            "vaddsd %%xmm1, %%xmm0, %%xmm0\n\t"
            "vmovsd %%xmm0, %[res]\n\t"
            : [res] "=m"(result), [px] "+r"(px), [py] "+r"(py), [cnt] "+r"(cnt)
            :
            : "ymm0", "ymm1", "ymm2", "ymm3", "ymm4", "ymm5", "cc", "memory");
    }
    for (; i + 4 <= n; i += 4) {
        __asm__ volatile(
            "vmovupd (%[x]), %%ymm0\n\t"
            "vmulpd (%[y]), %%ymm0, %%ymm0\n\t"
            "vextractf128 $1, %%ymm0, %%xmm1\n\t"
            "vaddpd %%xmm1, %%xmm0, %%xmm0\n\t"
            "vpermilpd $1, %%xmm0, %%xmm1\n\t"
            "vaddsd %%xmm1, %%xmm0, %%xmm0\n\t"
            "vaddsd %[res], %%xmm0, %%xmm0\n\t"
            "vmovsd %%xmm0, %[res]\n\t"
            : [res] "+m"(result)
            : [x] "r"(x + i), [y] "r"(y + i)
            : "ymm0", "ymm1", "memory");
    }
    for (; i < n; ++i) result += x[i] * y[i];
    return result;
}

/* ========================================================================== */
/*  Dense linear solver: Gauss elimination with partial pivoting             */
/*  Solves A x = b in-place (A and b are overwritten). Returns 0 on success.  */
/* ========================================================================== */
static int solve_dense(int n, double *A, double *b, double *x) {
    for (int k = 0; k < n; ++k) {
        int piv = k;
        double best = fabs(A[(size_t)k * n + k]);
        for (int i = k + 1; i < n; ++i) {
            double v = fabs(A[(size_t)i * n + k]);
            if (v > best) {
                best = v;
                piv = i;
            }
        }
        if (best < 1e-300 || !isfinite(best)) return -1;
        if (piv != k) {
            for (int j = k; j < n; ++j) {
                double tmp = A[(size_t)k * n + j];
                A[(size_t)k * n + j] = A[(size_t)piv * n + j];
                A[(size_t)piv * n + j] = tmp;
            }
            double tb = b[k];
            b[k] = b[piv];
            b[piv] = tb;
        }
        double diag = A[(size_t)k * n + k];
        for (int i = k + 1; i < n; ++i) {
            double f = A[(size_t)i * n + k] / diag;
            if (f == 0.0) continue;
            A[(size_t)i * n + k] = 0.0;
            for (int j = k + 1; j < n; ++j)
                A[(size_t)i * n + j] -= f * A[(size_t)k * n + j];
            b[i] -= f * b[k];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int j = i + 1; j < n; ++j) s -= A[(size_t)i * n + j] * x[j];
        x[i] = s / A[(size_t)i * n + i];
    }
    return 0;
}

/* ========================================================================== */
/*  Stationary distribution: pi W = 0, sum pi = 1                             */
/* ========================================================================== */
ST_API int st_stationary(int n, const double *W, double *pi) {
    if (n <= 0) return -1;
    double *A = (double *)malloc((size_t)n * n * sizeof(double));
    double *b = (double *)malloc((size_t)n * sizeof(double));
    double *x = (double *)malloc((size_t)n * sizeof(double));
    if (!A || !b || !x) {
        free(A); free(b); free(x);
        return -2;
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            A[(size_t)i * n + j] = W[(size_t)j * n + i]; /* W^T */
    for (int j = 0; j < n; ++j) A[(size_t)(n - 1) * n + j] = 1.0;
    for (int i = 0; i < n; ++i) b[i] = 0.0;
    b[n - 1] = 1.0;
    int rc = solve_dense(n, A, b, x);
    if (rc == 0) {
        double sum = 0.0;
        for (int i = 0; i < n; ++i) {
            if (x[i] < -1e-7 || !isfinite(x[i])) { rc = -3; break; }
            if (x[i] < 0.0) x[i] = 0.0;
            sum += x[i];
        }
        if (rc == 0) {
            if (sum <= 0.0) rc = -3;
            else {
                for (int i = 0; i < n; ++i) pi[i] = x[i] / sum;
            }
        }
    }
    free(A); free(b); free(x);
    return rc;
}

/* ========================================================================== */
/*  Long-time current cumulants: mean rate and variance rate                  */
/* ========================================================================== */
ST_API int st_long_time_cumulants(int n, const double *W, const double *d,
                                  double *mean_rate, double *var_rate,
                                  double *r1_out) {
    if (n <= 0) return -1;
    double *pi = (double *)malloc((size_t)n * sizeof(double));
    double *B = (double *)malloc((size_t)n * n * sizeof(double));
    double *C = (double *)malloc((size_t)n * n * sizeof(double));
    double *A = (double *)malloc((size_t)n * n * sizeof(double));
    double *rhs = (double *)malloc((size_t)n * sizeof(double));
    double *r1 = (double *)malloc((size_t)n * sizeof(double));
    if (!pi || !B || !C || !A || !rhs || !r1) {
        free(pi); free(B); free(C); free(A); free(rhs); free(r1);
        return -2;
    }
    int rc = st_stationary(n, W, pi);
    if (rc != 0) goto cleanup;

    /* B_ij = W_ij d_ij, C_ij = W_ij d_ij^2 for i != j; zero diagonal. */
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            size_t k = (size_t)i * n + j;
            if (i == j) {
                B[k] = 0.0;
                C[k] = 0.0;
            } else {
                B[k] = W[k] * d[k];
                C[k] = W[k] * d[k] * d[k];
            }
        }
    }
    double lam1 = 0.0;
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) s += B[(size_t)i * n + j];
        lam1 += pi[i] * s;
    }
    /* rhs_i = -(B 1)_i + lam1 ; replace row idx by pi, rhs[idx]=0 */
    int idx = 0;
    double pmax = pi[0];
    for (int i = 1; i < n; ++i) if (pi[i] > pmax) { pmax = pi[i]; idx = i; }

    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) s += B[(size_t)i * n + j];
        rhs[i] = -s + lam1;
        memcpy(A + (size_t)i * n, W + (size_t)i * n, (size_t)n * sizeof(double));
    }
    for (int j = 0; j < n; ++j) A[(size_t)idx * n + j] = pi[j];
    rhs[idx] = 0.0;
    rc = solve_dense(n, A, rhs, r1);
    if (rc != 0) goto cleanup;

    double termC = 0.0, termB = 0.0;
    for (int i = 0; i < n; ++i) {
        double sC = 0.0, sBr = 0.0;
        for (int j = 0; j < n; ++j) {
            sC += C[(size_t)i * n + j];
            sBr += B[(size_t)i * n + j] * r1[j];
        }
        termC += pi[i] * sC;
        termB += pi[i] * sBr;
    }
    double lam2 = termC + 2.0 * termB;
    if (lam2 < 0.0 && lam2 > -1e-8 * fmax(1.0, fabs(lam1))) lam2 = 0.0;
    *mean_rate = lam1;
    *var_rate = lam2;
    if (r1_out) memcpy(r1_out, r1, (size_t)n * sizeof(double));

cleanup:
    free(pi); free(B); free(C); free(A); free(rhs); free(r1);
    return rc;
}

/* ========================================================================== */
/*  Finite-time current moments via uniformisation                            */
/* ========================================================================== */
static void matvec_add_avx(int n, const double *restrict v, const double *restrict A,
                           double *restrict out) {
    /* out += v @ A  (row-major A); the inner loop auto-vectorises to AVX2+FMA. */
    for (int i = 0; i < n; ++i) {
        double vi = v[i];
        if (vi == 0.0) continue;
        const double *restrict row = A + (size_t)i * n;
        for (int j = 0; j < n; ++j) out[j] += vi * row[j];
    }
}

static double sum_vec(int n, const double *v) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += v[i];
    return s;
}

ST_API int st_finite_time_moments(int n, const double *W, const double *d,
                                  const double *p0, double t,
                                  double *mean_out, double *var_out,
                                  double *mgf_out) {
    if (n <= 0 || t < 0.0) return -1;
    *mean_out = 0.0; *var_out = 0.0; *mgf_out = 1.0;
    if (t == 0.0) return 0;
    double lam = 0.0;
    for (int i = 0; i < n; ++i) {
        double a = -W[(size_t)i * n + i];
        if (a > lam) lam = a;
    }
    if (lam <= 0.0) return 0;
    size_t nn = (size_t)n * n;
    double *P0 = (double *)malloc(nn * sizeof(double));
    double *P1 = (double *)malloc(nn * sizeof(double));
    double *P2 = (double *)malloc(nn * sizeof(double));
    double *a = (double *)malloc((size_t)n * sizeof(double));
    double *x = (double *)calloc((size_t)n, sizeof(double));
    double *y = (double *)calloc((size_t)n, sizeof(double));
    double *tmp1 = (double *)malloc((size_t)n * sizeof(double));
    double *tmp2 = (double *)malloc((size_t)n * sizeof(double));
    double *tmp3 = (double *)malloc((size_t)n * sizeof(double));
    if (!P0 || !P1 || !P2 || !a || !x || !y || !tmp1 || !tmp2 || !tmp3) {
        free(P0); free(P1); free(P2); free(a); free(x); free(y);
        free(tmp1); free(tmp2); free(tmp3);
        return -2;
    }
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            size_t k = (size_t)i * n + j;
            P0[k] = (i == j ? 1.0 : 0.0) + W[k] / lam;
            if (i == j) { P1[k] = 0.0; P2[k] = 0.0; }
            else {
                P1[k] = (W[k] * d[k]) / lam;
                P2[k] = (W[k] * d[k] * d[k]) / lam;
            }
        }
        a[i] = p0[i];
    }
    double mu = lam * t;
    long long kmax = (long long)floor(mu + 12.0 * sqrt(mu + 1.0) + 60.0);
    double Z = 0.0, Z1 = 0.0, Z2 = 0.0;
    for (long long k = 0; k <= kmax; ++k) {
        double logw = -mu + (double)k * log(mu) - lgamma((double)k + 1.0);
        double w = exp(logw);
        if (w != 0.0) {
            Z += w * sum_vec(n, a);
            Z1 += w * sum_vec(n, x);
            Z2 += w * sum_vec(n, y);
        }
        if (k == kmax) break;
        /* x_new = x P0 + a P1 */
        memset(tmp1, 0, (size_t)n * sizeof(double));
        memset(tmp2, 0, (size_t)n * sizeof(double));
        matvec_add_avx(n, x, P0, tmp1);
        matvec_add_avx(n, a, P1, tmp2);
        for (int i = 0; i < n; ++i) tmp1[i] += tmp2[i]; /* tmp1 = x_new */
        /* y_new = y P0 + 2 x P1 + a P2 */
        memset(tmp2, 0, (size_t)n * sizeof(double));
        memset(tmp3, 0, (size_t)n * sizeof(double));
        matvec_add_avx(n, y, P0, tmp2);
        matvec_add_avx(n, x, P1, tmp3);
        for (int i = 0; i < n; ++i) tmp2[i] += 2.0 * tmp3[i];
        memset(tmp3, 0, (size_t)n * sizeof(double));
        matvec_add_avx(n, a, P2, tmp3);
        for (int i = 0; i < n; ++i) tmp2[i] += tmp3[i]; /* tmp2 = y_new */
        /* a_new = a P0 */
        memset(tmp3, 0, (size_t)n * sizeof(double));
        matvec_add_avx(n, a, P0, tmp3);
        memcpy(x, tmp1, (size_t)n * sizeof(double));
        memcpy(y, tmp2, (size_t)n * sizeof(double));
        memcpy(a, tmp3, (size_t)n * sizeof(double));
    }
    if (Z <= 0.0 || !isfinite(Z)) { free(P0); free(P1); free(P2); free(a); free(x); free(y); free(tmp1); free(tmp2); free(tmp3); return -3; }
    double mean = Z1 / Z;
    double var = Z2 / Z - mean * mean;
    if (var < 0.0 && var > -1e-8 * fmax(1.0, fabs(Z2 / Z))) var = 0.0;
    *mean_out = mean;
    *var_out = var;
    *mgf_out = Z;
    free(P0); free(P1); free(P2); free(a); free(x); free(y);
    free(tmp1); free(tmp2); free(tmp3);
    return 0;
}

/* ========================================================================== */
/*  RNG: splitmix64 seed derivation + xorshift64* stream (same as numba path) */
/* ========================================================================== */
static inline uint64_t seed_from(uint64_t base_seed, uint64_t traj) {
    uint64_t z = base_seed * 0x9E3779B97F4A7C15ULL + (traj + 1ULL) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z = z ^ (z >> 31);
    if (z == 0ULL) z = 0x9E3779B97F4A7C15ULL;
    return z;
}

static inline uint64_t next_u64(uint64_t *state) {
    uint64_t x = *state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *state = x;
    return x * 2685821657736338717ULL;
}

static inline double uniform01(uint64_t *state) {
    uint64_t v = next_u64(state);
    double u = (double)(v >> 11) * (1.0 / 9007199254740992.0);
    if (u <= 1e-300) u = 0.5;
    return u;
}

static inline int choose_next(int n, const double *W, int s, double a0, double u) {
    const double *row = W + (size_t)s * n;
    double r = u * a0;
    double cum = 0.0;
    int last = -1;
    for (int j = 0; j < n; ++j) {
        if (j == s) continue;
        double w = row[j];
        if (w > 0.0) {
            last = j;
            cum += w;
            if (r <= cum) return j;
        }
    }
    return (last >= 0) ? last : s;
}

/* ========================================================================== */
/*  Gillespie ensemble (Win32 threads)                                        */
/* ========================================================================== */
typedef struct {
    int n;
    const double *W;
    const int64_t *x0s;
    double t_max;
    uint64_t seed;
    const double *d;
    double *occ;
    int64_t *jumps;
    double *current;
    int64_t *final_states;
    int64_t start;
    int64_t end;
} ensemble_args;

static DWORD WINAPI ensemble_worker(LPVOID p) {
    ensemble_args *a = (ensemble_args *)p;
    int n = a->n;
    const double *W = a->W;
    const double *d = a->d;
    for (int64_t tr = a->start; tr < a->end; ++tr) {
        uint64_t rng = seed_from(a->seed, (uint64_t)tr);
        int s = (int)a->x0s[tr];
        double t = 0.0;
        int64_t nj = 0;
        double cur = 0.0;
        double *occ_row = a->occ + (size_t)tr * n;
        for (;;) {
            double a0 = -W[(size_t)s * n + s];
            if (a0 <= 0.0) {
                occ_row[s] += a->t_max - t;
                break;
            }
            double u1 = uniform01(&rng);
            double u2 = uniform01(&rng);
            double dt = -log(u1) / a0;
            double t_new = t + dt;
            if (t_new >= a->t_max) {
                occ_row[s] += a->t_max - t;
                break;
            }
            occ_row[s] += dt;
            int j = choose_next(n, W, s, a0, u2);
            cur += d[(size_t)s * n + j];
            nj += 1;
            t = t_new;
            s = j;
        }
        for (int j = 0; j < n; ++j) occ_row[j] /= a->t_max;
        a->jumps[tr] = nj;
        a->current[tr] = cur;
        a->final_states[tr] = s;
    }
    return 0;
}

ST_API int st_gillespie_ensemble(int n, const double *W, const int64_t *x0s,
                                 double t_max, int64_t n_traj, uint64_t seed,
                                 const double *d, double *occ_out, int64_t *jumps_out,
                                 double *current_out, int64_t *final_states_out,
                                 int n_threads) {
    if (n <= 0 || n_traj <= 0 || t_max <= 0.0) return -1;
    if (n_threads <= 0) n_threads = st_default_threads();
    if (n_threads > 128) n_threads = 128;
    if ((int64_t)n_threads > n_traj) n_threads = (int)n_traj;
    if (n_threads <= 1) {
        ensemble_args a = {n, W, x0s, t_max, seed, d, occ_out, jumps_out,
                           current_out, final_states_out, 0, n_traj};
        ensemble_worker(&a);
        return 0;
    }
    HANDLE *handles = (HANDLE *)malloc((size_t)n_threads * sizeof(HANDLE));
    ensemble_args *args = (ensemble_args *)malloc((size_t)n_threads * sizeof(ensemble_args));
    if (!handles || !args) { free(handles); free(args); return -2; }
    int created = 0;
    for (int t = 0; t < n_threads; ++t) {
        int64_t start = (n_traj * (int64_t)t) / (int64_t)n_threads;
        int64_t end = (n_traj * (int64_t)(t + 1)) / (int64_t)n_threads;
        args[t] = (ensemble_args){n, W, x0s, t_max, seed, d, occ_out, jumps_out,
                                  current_out, final_states_out, start, end};
        handles[t] = CreateThread(NULL, 0, ensemble_worker, &args[t], 0, NULL);
        if (handles[t] == NULL) {
            /* run this slice synchronously if a thread could not be created */
            ensemble_worker(&args[t]);
            handles[t] = NULL;
        } else {
            created++;
        }
    }
    for (int t = 0; t < n_threads; ++t) {
        if (handles[t] != NULL) {
            WaitForSingleObject(handles[t], INFINITE);
            CloseHandle(handles[t]);
        }
    }
    free(handles);
    free(args);
    (void)created;
    return 0;
}

/* ========================================================================== */
/*  First-passage ensemble                                                    */
/* ========================================================================== */
typedef struct {
    int n;
    const double *W;
    const int64_t *x0s;
    const unsigned char *target_mask;
    double t_max;
    uint64_t seed;
    double *tau;
    int *hit;
    int64_t start;
    int64_t end;
} fp_args;

static DWORD WINAPI fp_worker(LPVOID p) {
    fp_args *a = (fp_args *)p;
    int n = a->n;
    const double *W = a->W;
    for (int64_t tr = a->start; tr < a->end; ++tr) {
        uint64_t rng = seed_from(a->seed, (uint64_t)tr);
        int s = (int)a->x0s[tr];
        double t = 0.0;
        if (a->target_mask[s]) {
            a->tau[tr] = 0.0;
            a->hit[tr] = 1;
            continue;
        }
        a->tau[tr] = NAN;
        a->hit[tr] = 0;
        int alive = 1;
        while (alive) {
            double a0 = -W[(size_t)s * n + s];
            if (a0 <= 0.0) { alive = 0; break; }
            double u1 = uniform01(&rng);
            double u2 = uniform01(&rng);
            double dt = -log(u1) / a0;
            double t_new = t + dt;
            if (t_new > a->t_max) { alive = 0; break; }
            int j = choose_next(n, W, s, a0, u2);
            t = t_new;
            s = j;
            if (a->target_mask[s]) {
                a->tau[tr] = t;
                a->hit[tr] = 1;
                alive = 0;
            }
        }
    }
    return 0;
}

ST_API int st_first_passage_ensemble(int n, const double *W, const int64_t *x0s,
                                     const unsigned char *target_mask, double t_max,
                                     int64_t n_traj, uint64_t seed, double *tau_out,
                                     int *hit_out, int n_threads) {
    if (n <= 0 || n_traj <= 0 || t_max < 0.0) return -1;
    if (n_threads <= 0) n_threads = st_default_threads();
    if (n_threads > 128) n_threads = 128;
    if ((int64_t)n_threads > n_traj) n_threads = (int)n_traj;
    if (n_threads <= 1) {
        fp_args a = {n, W, x0s, target_mask, t_max, seed, tau_out, hit_out, 0, n_traj};
        fp_worker(&a);
        return 0;
    }
    HANDLE *handles = (HANDLE *)malloc((size_t)n_threads * sizeof(HANDLE));
    fp_args *args = (fp_args *)malloc((size_t)n_threads * sizeof(fp_args));
    if (!handles || !args) { free(handles); free(args); return -2; }
    for (int t = 0; t < n_threads; ++t) {
        int64_t start = (n_traj * (int64_t)t) / (int64_t)n_threads;
        int64_t end = (n_traj * (int64_t)(t + 1)) / (int64_t)n_threads;
        args[t] = (fp_args){n, W, x0s, target_mask, t_max, seed, tau_out, hit_out, start, end};
        handles[t] = CreateThread(NULL, 0, fp_worker, &args[t], 0, NULL);
        if (handles[t] == NULL) fp_worker(&args[t]);
    }
    for (int t = 0; t < n_threads; ++t) {
        if (handles[t] != NULL) {
            WaitForSingleObject(handles[t], INFINITE);
            CloseHandle(handles[t]);
        }
    }
    free(handles);
    free(args);
    return 0;
}

/* ========================================================================== */
/*  Hidden Markov model: scaled forward algorithm over a batch of sequences   */
/* ========================================================================== */
typedef struct {
    int n;
    int m;
    const double *P;
    const double *E;
    const double *pi;
    const int64_t *seqs;
    int64_t max_len;
    const int64_t *lengths;
    double *loglik;
    int64_t start;
    int64_t end;
} hmm_args;

static DWORD WINAPI hmm_worker(LPVOID p) {
    hmm_args *a = (hmm_args *)p;
    int n = a->n;
    int m = a->m;
    double *alpha = (double *)malloc((size_t)n * sizeof(double));
    double *pred = (double *)malloc((size_t)n * sizeof(double));
    if (!alpha || !pred) {
        for (int64_t tr = a->start; tr < a->end; ++tr) a->loglik[tr] = NAN;
        free(alpha);
        free(pred);
        return 0;
    }
    for (int64_t tr = a->start; tr < a->end; ++tr) {
        int64_t L = a->lengths[tr];
        if (L < 0 || L > a->max_len) {
            a->loglik[tr] = NAN;
            continue;
        }
        double ll = 0.0;
        int ok = 1;
        const int64_t *seq = a->seqs + (size_t)tr * (size_t)a->max_len;
        if (L > 0) {
            int64_t o0 = seq[0];
            if (o0 < 0 || o0 >= m) {
                a->loglik[tr] = NAN;
                ok = 0;
            } else {
                const double *e0 = a->E + (size_t)o0 * n;
                double s0 = 0.0;
                for (int j = 0; j < n; ++j) {
                    alpha[j] = a->pi[j] * e0[j];
                    s0 += alpha[j];
                }
                if (!(s0 > 0.0) || !isfinite(s0)) {
                    a->loglik[tr] = -INFINITY;
                    ok = 0;
                } else {
                    ll = log(s0);
                    double inv0 = 1.0 / s0;
                    for (int j = 0; j < n; ++j) alpha[j] *= inv0;
                }
            }
        }
        for (int64_t t = 1; ok && t < L; ++t) {
            int64_t o = seq[t];
            if (o < 0 || o >= m) {
                a->loglik[tr] = NAN;
                ok = 0;
                break;
            }
            for (int j = 0; j < n; ++j) pred[j] = 0.0;
            for (int i = 0; i < n; ++i) {
                double ai = alpha[i];
                if (ai == 0.0) continue;
                const double *row = a->P + (size_t)i * n;
                for (int j = 0; j < n; ++j) pred[j] += ai * row[j];
            }
            const double *e = a->E + (size_t)o * n;
            double s = 0.0;
            for (int j = 0; j < n; ++j) {
                double v = pred[j] * e[j];
                pred[j] = v;
                s += v;
            }
            if (!(s > 0.0) || !isfinite(s)) {
                a->loglik[tr] = -INFINITY;
                ok = 0;
                break;
            }
            ll += log(s);
            double inv = 1.0 / s;
            for (int j = 0; j < n; ++j) alpha[j] = pred[j] * inv;
        }
        if (ok) a->loglik[tr] = ll;
    }
    free(alpha);
    free(pred);
    return 0;
}

ST_API int st_hmm_forward_batch(int n_hidden, int n_obs, const double *P, const double *E,
                                const double *pi, const int64_t *seqs, int64_t n_seq,
                                int64_t max_len, const int64_t *lengths,
                                double *loglik_out, int n_threads) {
    if (n_hidden <= 0 || n_obs <= 0 || n_seq < 0 || max_len < 0) return -1;
    if (n_seq == 0) return 0;
    if (n_threads <= 0) n_threads = st_default_threads();
    if (n_threads > 128) n_threads = 128;
    if ((int64_t)n_threads > n_seq) n_threads = (int)n_seq;
    if (n_threads <= 1) {
        hmm_args a = {n_hidden, n_obs, P, E, pi, seqs, max_len, lengths, loglik_out, 0, n_seq};
        hmm_worker(&a);
        return 0;
    }
    HANDLE *handles = (HANDLE *)malloc((size_t)n_threads * sizeof(HANDLE));
    hmm_args *args = (hmm_args *)malloc((size_t)n_threads * sizeof(hmm_args));
    if (!handles || !args) { free(handles); free(args); return -2; }
    for (int t = 0; t < n_threads; ++t) {
        int64_t start = (n_seq * (int64_t)t) / (int64_t)n_threads;
        int64_t end = (n_seq * (int64_t)(t + 1)) / (int64_t)n_threads;
        args[t] = (hmm_args){n_hidden, n_obs, P, E, pi, seqs, max_len, lengths,
                             loglik_out, start, end};
        handles[t] = CreateThread(NULL, 0, hmm_worker, &args[t], 0, NULL);
        if (handles[t] == NULL) hmm_worker(&args[t]);
    }
    for (int t = 0; t < n_threads; ++t) {
        if (handles[t] != NULL) {
            WaitForSingleObject(handles[t], INFINITE);
            CloseHandle(handles[t]);
        }
    }
    free(handles);
    free(args);
    return 0;
}

/* ========================================================================== */
/*  Single Gillespie path (for trajectory plots / debugging)                  */
/* ========================================================================== */
ST_API int st_gillespie_path(int n, const double *W, int x0, double t_max, uint64_t seed,
                             int64_t max_jumps, double *times_out, int64_t *states_out,
                             int64_t *out_len) {
    if (n <= 0 || x0 < 0 || x0 >= n || t_max <= 0.0 || max_jumps < 0) return -1;
    uint64_t rng = seed_from(seed, 0);
    int s = x0;
    double t = 0.0;
    int64_t k = 0;
    times_out[0] = 0.0;
    states_out[0] = s;
    while (k < max_jumps) {
        double a0 = -W[(size_t)s * n + s];
        if (a0 <= 0.0) break;
        double u1 = uniform01(&rng);
        double u2 = uniform01(&rng);
        double dt = -log(u1) / a0;
        double t_new = t + dt;
        if (t_new >= t_max) break;
        int j = choose_next(n, W, s, a0, u2);
        t = t_new;
        s = j;
        k += 1;
        times_out[k] = t;
        states_out[k] = s;
    }
    k += 1;
    times_out[k] = t_max;
    states_out[k] = s;
    *out_len = k + 1;
    return 0;
}
