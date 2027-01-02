#ifndef HPGSEA_CPP_H
#define HPGSEA_CPP_H

#include <Rcpp/Lightest>
#include "sample_int.h"
#include "min_max.h"

#ifdef _OPENMP
#  include <omp.h>
#  define GET_THREAD_ID() omp_get_thread_num()
#  define OMP_MAX_THREADS omp_get_max_threads()
#else
#  define GET_THREAD_ID() 0
#  define OMP_MAX_THREADS 1
#endif

// [[Rcpp::plugins(openmp)]]

// Affects memory allocation. Performance tends to degrade with larger or smaller values.
#define NPERM_PER_BLOCK 200
// Controls the amount of work done by each thread. The RNG stream is also changed every tower.
#define NPERM_PER_TOWER 10000
#define NBLOCKS_PER_TOWER (NPERM_PER_TOWER / NPERM_PER_BLOCK)

#define USE_SIMD

/* Structs ------------------------------------------------------------------ */

// For a given set size, defines the index of the first ES, the index of the
// first positive ES, and one more than the index of the last ES
typedef struct {
  int start;
  int first_positive;
  int end;
} ESBounds;

// For a given set size, count the number of negative permutation ES and
// separately compute the sums of the negative and positive ES
typedef struct {
  int n_negative;
  float sum_negative;
  float sum_positive;
} PermStats;

typedef struct {
  int up;
  int down;
} PairMap;

/* Function declarations ---------------------------------------------------- */

void calc_ES_perm(
    SEXP n_same_sign,
    SEXP n_as_extreme,
    SEXP sum_ES_perm,
    const SEXP nperm,
    const SEXP ES_dbl,
    const SEXP ES_end,
    const SEXP y_dbl,
    const SEXP Rmax_size,
    const SEXP Rsum_ranks,
    const SEXP unique_m,
    const SEXP unique_w,
    const SEXP Rnthreads
);

void calc_ES_perm_dir(
    SEXP n_same_sign,
    SEXP n_as_extreme,
    SEXP sum_ES_perm,
    const SEXP Rnperm,
    const SEXP ES_dbl,
    const SEXP ES_end,
    const SEXP y_dbl,
    const SEXP Rmax_size,
    const SEXP Rsum_ranks,
    const SEXP unique_m_up,
    const SEXP unique_w_up,
    const SEXP unique_m_down,
    const SEXP unique_w_down,
    SEXP map_unique_to_pairs_up,
    SEXP map_unique_to_pairs_down,
    const SEXP Rnthreads
);

int get_nthreads(
    const SEXP Rnthreads,
    const int n_towers
);

void update_first_positive(
    ESBounds *pES_bounds,
    const int n_sizes,
    const float *pES
);

inline void calc_ES_perm_internal(
    dqrng::random_64bit_generator &rng,
    float *pES_perm_vec,
    const int n_genes,
    const int n_sizes,
    const int nperm_per_block,
    const float *py,
    const int max_size,
    const float sum_ranks,
    const int *punique_m,
    const float *pinv_w
);

inline void calc_ES_perm_dir_internal(
    dqrng::random_64bit_generator &rng,
    float *pES_perm_vec,
    float *pES_perm_down,
    float *pES_perm_up,
    const int n_genes,
    const int n_sizes_down,
    const int n_sizes_up,
    const int n_pairs,
    const int nperm_per_block,
    const float *py,
    const int max_size,
    const float sum_ranks,
    const int *punique_m_down,
    const int *punique_m_up,
    const float *pinv_w_up,
    const float *pinv_w_down,
    const PairMap *ppair_map
);

inline void update_n_as_extreme(
    int *pn_as_extreme,
    PermStats *pperm_stats,
    float *pES_perm_vec,
    const float *pES,
    const ESBounds *pES_bounds,
    const int n_sizes,
    const int nperm_per_block
);

void combine_thread_results(
    const int nthreads,
    const int n_sets,
    const int n_sizes,
    PermStats *pperm_stats,
    const int *pn_as_extreme_threads,
    int *pn_as_extreme
);

inline void update_output_vectors(
    int *pn_same_sign,
    double *psum_ES_perm,
    const int n_sizes,
    const int nperm,
    const ESBounds *pES_bounds,
    const PermStats *pperm_stats
);

#endif // HPGSEA_CPP_H
