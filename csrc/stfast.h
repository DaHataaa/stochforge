#ifndef STFAST_H
#define STFAST_H

#include <stdint.h>

#if defined(_WIN32)
  #ifdef STFAST_BUILD
    #define ST_API __declspec(dllexport)
  #else
    #define ST_API __declspec(dllimport)
  #endif
#else
  #define ST_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* CPU / build info */
ST_API int st_has_avx2(void);
ST_API int st_default_threads(void);

/* Low-level SIMD kernels (also used internally) */
ST_API void st_axpy_avx2(int n, double alpha, const double *x, double *y);
ST_API double st_dot_avx2(int n, const double *x, const double *y);

/* Dense linear algebra / exact engine */
ST_API int st_stationary(int n, const double *W, double *pi);
ST_API int st_long_time_cumulants(int n, const double *W, const double *d,
                                  double *mean_rate, double *var_rate, double *r1_out);
ST_API int st_finite_time_moments(int n, const double *W, const double *d,
                                  const double *p0, double t,
                                  double *mean_out, double *var_out, double *mgf_out);

/* Gillespie SSA (Win32 threads) */
ST_API int st_gillespie_ensemble(int n, const double *W, const int64_t *x0s,
                                 double t_max, int64_t n_traj, uint64_t seed,
                                 const double *d, double *occ_out, int64_t *jumps_out,
                                 double *current_out, int64_t *final_states_out,
                                 int n_threads);

ST_API int st_first_passage_ensemble(int n, const double *W, const int64_t *x0s,
                                     const unsigned char *target_mask, double t_max,
                                     int64_t n_traj, uint64_t seed, double *tau_out,
                                     int *hit_out, int n_threads);

ST_API int st_gillespie_path(int n, const double *W, int x0, double t_max, uint64_t seed,
                             int64_t max_jumps, double *times_out, int64_t *states_out,
                             int64_t *out_len);

#ifdef __cplusplus
}
#endif

#endif /* STFAST_H */
