#include <Rcpp.h>
// [[Rcpp::depends(dqrng)]]
#include <dqrng_generator.h>
#include <dqrng_sample.h>
#include <dqrng.h>

#ifdef _OPENMP
  #include <omp.h>
  #define GET_THREAD_ID() omp_get_thread_num()
  #define OMP_MAX_THREADS omp_get_max_threads()
#else
  #define GET_THREAD_ID() 0
  #define OMP_MAX_THREADS 1
#endif

// [[Rcpp::plugins(openmp)]]

#define NPERM_PER_BLOCK 200
#define NPERM_PER_TOWER 10000
// Check for user interrupt command every
// TOWERS_PER_HYPERTOWER * NPERM_PER_TOWER permutations
#define TOWERS_PER_HYPERTOWER 5

#define USE_SIMD

#define MIN(x, y) ((x) < (y) ? (x) : (y))
#define MAX(x, y) ((x) > (y) ? (x) : (y))

dqrng::rng64_t global_rng = dqrng::generator();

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

// Get the index of the first positive ES for every unique gene set size
void update_first_positive(ESBounds *pES_bounds,
                           const int n_sizes,
                           const float *pES)
{
  for (int s = 0; s < n_sizes; ++s) {
    int low = pES_bounds[s].start;
    const int min_idx = low;
    int high = pES_bounds[s].end - 1;
    pES_bounds[s].first_positive = pES_bounds[s].end;

    while (low <= high) {
      int mid = (low + high) >> 1;

      if (pES[mid] >= 0.0f) {
        if (mid == min_idx || pES[mid - 1] < 0.0f) {
          pES_bounds[s].first_positive = mid;
          break;
        } else {
          high = mid - 1;
        }
      } else {
        low = mid + 1;
      }
    }
  }
}

// Update n_same_sign and sum_ES_perm vectors
inline void update_output_vectors(int *pn_same_sign,
                                  double *psum_ES_perm,
                                  const int n_sizes,
                                  const int nperm,
                                  const ESBounds *pES_bounds,
                                  const PermStats *pperm_stats)
{
  for (int s = 0; s < n_sizes; ++s) {
    const int start = pES_bounds[s].start;
    const int first_positive = pES_bounds[s].first_positive;
    const int end = pES_bounds[s].end;

    const int n_negative = pperm_stats[s].n_negative;
    const int n_positive = nperm - n_negative;
    const double sum_negative = (double) -pperm_stats[s].sum_negative;
    const double sum_positive = (double) pperm_stats[s].sum_positive;

    for (int i = start; i < first_positive; ++i) {
      pn_same_sign[i] = n_negative;
      psum_ES_perm[i] = sum_negative;
    }

    for (int i = first_positive; i < end; ++i) {
      pn_same_sign[i] = n_positive;
      psum_ES_perm[i] = sum_positive;
    }
  }
}

// Sample 'size' integers without replacement from the range [0, n - 1].
// Although the dqrng C++ API offers the dqsample_int() function, it returns an
// Rcpp::IntegerVector, which is slower to update and index compared to
// std::vector<int>.
inline std::vector<int> sample_no_replace(dqrng::random_64bit_generator &rng,
                                          const int n,
                                          const int size)
{
  return dqrng::sample::sample<std::vector<int>, uint32_t>(
      rng, uint32_t(n), uint32_t(size), false, 0
  );
}

// Calculate nperm_per_block permutation ES for each unique gene set size
inline void calc_ES_perm_internal(dqrng::random_64bit_generator &rng,
                                  float *pES_perm_vec,
                                  const int n_genes,
                                  const int n_sizes,
                                  const int nperm_per_block,
                                  const float *py,
                                  const int max_size,
                                  const float sum_ranks,
                                  const int *punique_m,
                                  const float *pinv_w)
{
  for (int b = 0; b < nperm_per_block; ++b) {
    std::vector<int> random_indices = sample_no_replace(rng, n_genes, max_size);
    const int *prandom_indices = &random_indices[0];

    int perm_idx = b;
    int start = 0;
    float delta_ranks = -sum_ranks;
    float sum_y = 0.0f;
    float sum_ry = 0.0f;

    for (int s = 0; s < n_sizes; ++s, perm_idx += nperm_per_block) {
      const int end = punique_m[s];

      while (start < end) {
        const int random_index = prandom_indices[start++];
        const float y_i = py[random_index];
        const float r_i = (float) (random_index + 1);

        delta_ranks += r_i;
        sum_y += y_i;
        sum_ry += r_i * y_i;
      }

      // If sum_y is 0, then sum_ry will also be 0, and the result is NaN. This
      // is handled by the R code, and it should be rare. I may want to consider
      // setting the permutation ES to 0 instead, but that would introduce bias.
      pES_perm_vec[perm_idx] = (sum_ry / sum_y) + delta_ranks * pinv_w[s];
    }
  }
}

// Update components for P-values and NES. The non-SIMD version is for
// comparison purposes only.
#ifdef USE_SIMD

inline void update_n_as_extreme(int *pn_as_extreme,
                                PermStats *pperm_stats,
                                float *pES_perm_vec,
                                const float *pES,
                                const ESBounds *pES_bounds,
                                const int n_sizes,
                                const int nperm_per_block) {
  for (int s = 0; s < n_sizes; ++s) {
    const int block_start = nperm_per_block * s;

    // Partition permutation ES by sign and update the sums ====
    int first_positive_perm = block_start;
    float sum_negative_perm = 0.0f;
    float sum_positive_perm = 0.0f;

    for (int k = 0; k < nperm_per_block; ++k) {
      const float ES_perm_k = pES_perm_vec[block_start + k];

      if (ES_perm_k < 0.0f) {
        pES_perm_vec[block_start + k] = pES_perm_vec[first_positive_perm];
        pES_perm_vec[first_positive_perm] = ES_perm_k;

        sum_negative_perm += ES_perm_k;
        ++first_positive_perm;
      } else {
        sum_positive_perm += ES_perm_k;
      }
    }

    pperm_stats[s].n_negative += (first_positive_perm - block_start);
    pperm_stats[s].sum_negative += sum_negative_perm;
    pperm_stats[s].sum_positive += sum_positive_perm;

    // Comparisons ====
    int i_neg = pES_bounds[s].start;
    int i_pos = pES_bounds[s].first_positive;
    int remainder_neg = i_pos - i_neg;
    int remainder_pos = pES_bounds[s].end - i_pos;
    const int perm_end = block_start + nperm_per_block;

    // Negative ----
    while (remainder_neg >= 8) {
      for (int b = block_start; b < first_positive_perm; ++b) {
        for (int k = 0; k < 8; ++k) {
          pn_as_extreme[i_neg + k] += pES_perm_vec[b] <= pES[i_neg + k];
        }
      }
      i_neg += 8;
      remainder_neg -= 8;
    }

    if (remainder_neg >= 4) {
      for (int b = block_start; b < first_positive_perm; ++b) {
        for (int k = 0; k < 4; ++k) {
          pn_as_extreme[i_neg + k] += pES_perm_vec[b] <= pES[i_neg + k];
        }
      }
      i_neg += 4;
      remainder_neg -= 4;
    }

    if (remainder_neg >= 2) {
      for (int b = block_start; b < first_positive_perm; ++b) {
        for (int k = 0; k < 2; ++k) {
          pn_as_extreme[i_neg + k] += pES_perm_vec[b] <= pES[i_neg + k];
        }
      }
      i_neg += 2;
      remainder_neg -= 2;
    }

    if (remainder_neg == 1) {
      for (int b = block_start; b < first_positive_perm; ++b) {
        pn_as_extreme[i_neg] += pES_perm_vec[b] <= pES[i_neg];
      }
    }

    // Positive ----
    while (remainder_pos >= 8) {
      for (int b = first_positive_perm; b < perm_end; ++b) {
        for (int k = 0; k < 8; ++k) {
          pn_as_extreme[i_pos + k] += pES_perm_vec[b] >= pES[i_pos + k];
        }
      }
      i_pos += 8;
      remainder_pos -= 8;
    }

    if (remainder_pos >= 4) {
      for (int b = first_positive_perm; b < perm_end; ++b) {
        for (int k = 0; k < 4; ++k) {
          pn_as_extreme[i_pos + k] += pES_perm_vec[b] >= pES[i_pos + k];
        }
      }
      i_pos += 4;
      remainder_pos -= 4;
    }

    if (remainder_pos >= 2) {
      for (int b = first_positive_perm; b < perm_end; ++b) {
        for (int k = 0; k < 2; ++k) {
          pn_as_extreme[i_pos + k] += pES_perm_vec[b] >= pES[i_pos + k];
        }
      }
      i_pos += 2;
      remainder_pos -= 2;
    }

    if (remainder_pos == 1) {
      for (int b = first_positive_perm; b < perm_end; ++b) {
        pn_as_extreme[i_pos] += pES_perm_vec[b] >= pES[i_pos];
      }
    }

  }
}

#else

inline void update_n_as_extreme(int *pn_as_extreme,
                                PermStats *pperm_stats,
                                const float *pES_perm_vec,
                                const float *pES,
                                const ESBounds *pES_bounds,
                                const int n_sizes,
                                const int nperm_per_block)
{
  for (int s = 0; s < n_sizes; ++s) {
    const int block_start = nperm_per_block * s;

    int n_negative = 0;
    float sum_negative_perm = 0.0f;
    float sum_positive_perm = 0.0f;

    for (int k = 0; k < nperm_per_block; ++k) {
      const float ES_perm_k = pES_perm_vec[block_start + k];

      if (ES_perm_k < 0.0f) {
        sum_negative_perm += ES_perm_k;
        ++n_negative;
      } else {
        sum_positive_perm += ES_perm_k;
      }
    }

    pperm_stats[s].n_negative += n_negative;
    pperm_stats[s].sum_negative += sum_negative_perm;
    pperm_stats[s].sum_positive += sum_positive_perm;

    // Comparisons ====
    const int start_s = pES_bounds[s].start;
    const int end_s = pES_bounds[s].end;

    for (int i = start_s; i < end_s; ++i) {
      int total = 0;
      const float ES_i = pES[i];

      if (ES_i < 0.0f) {
        for (int j = 0; j < nperm_per_block; ++j) {
          total += pES_perm_vec[block_start + j] <= ES_i;
        }
      } else {
        for (int j = 0; j < nperm_per_block; ++j) {
          total += pES_perm_vec[block_start + j] >= ES_i;
        }
      }

      pn_as_extreme[i] += total;
    }

  }
}

#endif

int get_nthreads(const SEXP Rnthreads,
                 const int n_towers)
{
  int nthreads = MIN(INTEGER(Rnthreads)[0], OMP_MAX_THREADS);
  nthreads = (nthreads == 0) ? (OMP_MAX_THREADS - 2) : nthreads;
  nthreads = MIN(nthreads, n_towers);
  nthreads = MAX(nthreads, 1);

  return nthreads;
}

void combine_thread_results(const int nthreads,
                            const int n_sets,
                            const int n_sizes,
                            PermStats *pperm_stats,
                            int *pn_as_extreme_threads,
                            int *pn_as_extreme)
{
  for (int j = 1; j < nthreads; ++j) {
    const int offset1 = n_sizes * j;

    for (int i = 0; i < n_sizes; ++i) {
      pperm_stats[i].n_negative += pperm_stats[i + offset1].n_negative;
      pperm_stats[i].sum_negative += pperm_stats[i + offset1].sum_negative;
      pperm_stats[i].sum_positive += pperm_stats[i + offset1].sum_positive;
    }
  }

  for (int j = 0; j < nthreads; ++j) {
    const int offset2 = n_sets * j;

    for (int i = 0; i < n_sets; ++i) {
      pn_as_extreme[i] += pn_as_extreme_threads[i + offset2];
    }
  }
}

//' @title Permutation Tests
//'
//' @description Calculate permutation enrichment scores and update vectors
//'   needed to calculate NES and p-values.
//'
//' @param n_same_sign integer vector of zeros. Used to store the number of
//'   permutation ES with the same sign as each true ES.
//' @param n_as_extreme integer vector of zeros. Used to store the number of
//'   permutation ES that are at least as extreme as each true ES.
//' @param sum_ES_perm numeric vector of zeros. Used to store the absolute sums
//'   of the permutation ES with the same sign as each true ES.
//' @param nperm integer; total number of permutations.
//' @param ES_dbl numeric vector of enrichment scores, sorted in ascending order
//'   by gene set size and then by the values of the ES.
//' @param ES_end integer vector with length equal to \code{n_sizes}. Each
//'   element is 1 more than the index of the last ES for every unique gene set
//'   size.
//' @param y_dbl the absolute values of the gene-level statistics raised to some
//'   non-negative power \code{alpha}.
//' @param r the ranks of the gene-level statistics.
//' @param max_size integer; the size of the largest gene set.
//' @param Rsum_ranks the sum of the ranks of all gene-level statistics (sum of
//'   the vector \code{r}).
//' @param unique_m integer vector of unique gene set sizes, sorted in ascending
//'   order.
//' @param unique_w integer vector; the differences between the total number of
//'   genes and the elements of \code{unique_m} (number of genes not in the
//'   set).
//' @param Rnthreads integer; the number of threads that OpenMP should use.
//'
//' @returns Nothing. The vectors \code{n_same_sign}, \code{n_as_extreme}, and
//'   \code{sum_ES_perm} are modified in place.
//'
//' @author Tyler Sagendorf
//'
//' @noRd

// [[Rcpp::export(.Cpp_calc_ES_perm)]]
void calc_ES_perm(SEXP n_same_sign,
                  SEXP n_as_extreme,
                  SEXP sum_ES_perm,
                  const int nperm,
                  const SEXP ES_dbl,
                  const SEXP ES_end,
                  const SEXP y_dbl,
                  const int max_size,
                  const SEXP Rsum_ranks,
                  const SEXP unique_m,
                  const SEXP unique_w,
                  const SEXP Rnthreads)
{
  const int n_towers = nperm / NPERM_PER_TOWER;
  const int nthreads = get_nthreads(Rnthreads, n_towers);

  int *pn_same_sign = INTEGER(n_same_sign);
  int *pn_as_extreme = INTEGER(n_as_extreme);
  double *psum_ES_perm = REAL(sum_ES_perm);
  const double *pES_dbl = REAL(ES_dbl);
  const int *pES_end = INTEGER(ES_end);
  const double *py_dbl = REAL(y_dbl);
  const float sum_ranks = (float) REAL(Rsum_ranks)[0];
  const int *punique_m = INTEGER(unique_m);
  const int *punique_w = INTEGER(unique_w);

  const int n_genes = Rf_length(y_dbl);
  const int n_sets = Rf_length(ES_dbl);
  const int n_sizes = Rf_length(unique_m);

  std::vector<float> ES(n_sets);
  float *pES = &ES[0];
  for (int i = 0; i < n_sets; ++i) {
    pES[i] = (float) pES_dbl[i];
  }

  std::vector<float> y(n_genes);
  float *py = &y[0];
  for (int i = 0; i < n_genes; ++i) {
    py[i] = (float) py_dbl[i];
  }

  std::vector<PermStats> perm_stats(n_sizes * nthreads);
  PermStats *pperm_stats = &perm_stats[0];

  std::vector<ESBounds> ES_bounds(n_sizes);
  ESBounds *pES_bounds = &ES_bounds[0];
  pES_bounds[0].start = 0;
  pES_bounds[0].end = pES_end[0];
  for (int i = 1; i < n_sizes; ++i) {
    pES_bounds[i].start = pES_end[i - 1];
    pES_bounds[i].end = pES_end[i];
  }
  update_first_positive(pES_bounds, n_sizes, pES);

  std::vector<float> inv_w(n_sizes);
  float *pinv_w = &inv_w[0];
  for (int i = 0; i < n_sizes; ++i) {
    pinv_w[i] = (float) (1.0 / punique_w[i]);
  }

  std::vector<float> ES_perm_vec(n_sizes * NPERM_PER_BLOCK * nthreads);
  float *pES_perm_vec = &ES_perm_vec[0];

  std::vector<int> n_as_extreme_threads(n_sets * nthreads);
  int *pn_as_extreme_threads = &n_as_extreme_threads[0];

  uint64_t _seed = dqrng::get_seed_from_r();
  global_rng->seed(_seed);

  const int n_blocks_per_tower = NPERM_PER_TOWER / NPERM_PER_BLOCK;

  // I create hypertowers (collections of towers) because
  // Rcpp::checkUserInterrupt() must be called outside of the OpenMP for loop.
  const int hypertower_size = nthreads * TOWERS_PER_HYPERTOWER;

  int hypertower_start = 0;
  int towers_remaining = n_towers;

  // Complete hypertowers
  while (towers_remaining >= hypertower_size) {
    Rcpp::checkUserInterrupt();

    #pragma omp parallel for num_threads(nthreads)
    for (int tower_id = 0; tower_id < hypertower_size; ++tower_id) {
      auto rng_tower = global_rng->clone(hypertower_start + tower_id);
      const int thread_id = GET_THREAD_ID();

      // Pointers to thread-safe chunks of data
      float *pES_perm_vec_tower = pES_perm_vec + n_sizes * NPERM_PER_BLOCK * thread_id;
      int *pn_as_extreme_tower = pn_as_extreme_threads + n_sets * thread_id;
      PermStats *pperm_stats_tower = pperm_stats + n_sizes * thread_id;

      for (int i = 0; i < n_blocks_per_tower; ++i) {
        calc_ES_perm_internal(
          *rng_tower,
          pES_perm_vec_tower,
          n_genes,
          n_sizes,
          NPERM_PER_BLOCK,
          py,
          max_size,
          sum_ranks,
          punique_m,
          pinv_w
        );

        update_n_as_extreme(
          pn_as_extreme_tower,
          pperm_stats_tower,
          pES_perm_vec_tower,
          pES,
          pES_bounds,
          n_sizes,
          NPERM_PER_BLOCK
        );
      }
    }

    hypertower_start += hypertower_size;
    towers_remaining -= hypertower_size;
  }

  Rcpp::checkUserInterrupt();

  // Partial hypertower (the complete towers only)
  #pragma omp parallel for num_threads(nthreads)
  for (int tower_id = 0; tower_id < towers_remaining; ++tower_id) {
    auto rng_tower = global_rng->clone(hypertower_start + tower_id);
    const int thread_id = GET_THREAD_ID();

    // Pointers to thread-safe chunks of data
    float *pES_perm_vec_tower = pES_perm_vec + n_sizes * NPERM_PER_BLOCK * thread_id;
    int *pn_as_extreme_tower = pn_as_extreme_threads + n_sets * thread_id;
    PermStats *pperm_stats_tower = pperm_stats + n_sizes * thread_id;

    for (int i = 0; i < n_blocks_per_tower; ++i) {
      calc_ES_perm_internal(
        *rng_tower,
        pES_perm_vec_tower,
        n_genes,
        n_sizes,
        NPERM_PER_BLOCK,
        py,
        max_size,
        sum_ranks,
        punique_m,
        pinv_w
      );

      update_n_as_extreme(
        pn_as_extreme_tower,
        pperm_stats_tower,
        pES_perm_vec_tower,
        pES,
        pES_bounds,
        n_sizes,
        NPERM_PER_BLOCK
      );
    }
  }

  const int nperm_remaining = nperm % NPERM_PER_TOWER;

  // The last tower may be partially filled. The individual blocks in the tower
  // may be complete, or the first block may be a partial one.
  if (nperm_remaining != 0) {
    auto rng_partial_tower = global_rng->clone(n_towers);

    const int nperm_in_partial_block = nperm_remaining % NPERM_PER_BLOCK;

    if (nperm_in_partial_block != 0) {
      calc_ES_perm_internal(
        *rng_partial_tower,
        pES_perm_vec,
        n_genes,
        n_sizes,
        nperm_in_partial_block,
        py,
        max_size,
        sum_ranks,
        punique_m,
        pinv_w
      );

      update_n_as_extreme(
        pn_as_extreme,
        pperm_stats,
        pES_perm_vec,
        pES,
        pES_bounds,
        n_sizes,
        nperm_in_partial_block
      );
    }

    Rcpp::checkUserInterrupt();

    const int n_blocks_remaining = nperm_remaining / NPERM_PER_BLOCK;

    for (int i = 0; i < n_blocks_remaining; ++i) {
      calc_ES_perm_internal(
        *rng_partial_tower,
        pES_perm_vec,
        n_genes,
        n_sizes,
        NPERM_PER_BLOCK,
        py,
        max_size,
        sum_ranks,
        punique_m,
        pinv_w
      );

      update_n_as_extreme(
        pn_as_extreme,
        pperm_stats,
        pES_perm_vec,
        pES,
        pES_bounds,
        n_sizes,
        NPERM_PER_BLOCK
      );
    }
  }

  combine_thread_results(
    nthreads,
    n_sets,
    n_sizes,
    pperm_stats,
    pn_as_extreme_threads,
    pn_as_extreme
  );

  update_output_vectors(
    pn_same_sign,
    psum_ES_perm,
    n_sizes,
    nperm,
    pES_bounds,
    pperm_stats
  );
}

// Calculate permutation ES for directional gene sets
inline void calc_ES_perm_dir_internal(dqrng::random_64bit_generator &rng,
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
                                      const PairMap *ppair_map) {
  int perm_idx = 0;

  for (int b = 0; b < nperm_per_block; ++b) {
    std::vector<int> random_indices = sample_no_replace(rng, n_genes, max_size);
    const int *prandom_indices = &random_indices[0];

    // Up-regulated genes ====
    perm_idx = b;
    int start = 0;
    float delta_ranks = -sum_ranks;
    float sum_y = 0.0f;
    float sum_ry = 0.0f;

    for (int i_up = 0; i_up < n_sizes_up; ++i_up, perm_idx += nperm_per_block) {
      const int end = punique_m_up[i_up];
      const bool empty_set = (start == end);

      while (start < end) {
        const int random_index = prandom_indices[start++];
        const float y_i = py[random_index];
        const float r_i = (float) (random_index + 1);

        delta_ranks += r_i;
        sum_y += y_i;
        sum_ry += r_i * y_i;
      }

      pES_perm_up[perm_idx] = empty_set ? 0.0f :
        (sum_ry / sum_y) + delta_ranks * pinv_w_up[i_up];
    }

    // Down-regulated genes ====
    perm_idx = b;
    start = max_size - 1;
    delta_ranks = -sum_ranks;
    sum_y = 0.0f;
    sum_ry = 0.0f;

    for (int i_down = 0; i_down < n_sizes_down; ++i_down, perm_idx += nperm_per_block) {
      const int end = punique_m_down[i_down];
      const bool empty_set = (start == end);

      // Indices for the down-regulated portions of the gene sets start at the
      // end of random_indices to avoid selecting the same values that were used
      // for the up-regulated permutation ES.
      while (start > end) {
        const int random_index = prandom_indices[start--];
        const float y_i = py[random_index];
        const float r_i = (float) (random_index + 1);

        delta_ranks += r_i;
        sum_y += y_i;
        sum_ry += r_i * y_i;
      }

      pES_perm_down[perm_idx] = empty_set ? 0.0f :
        (sum_ry / sum_y) + delta_ranks * pinv_w_down[i_down];
    }
  }

  perm_idx = 0;

  for (int s = 0; s < n_pairs; ++s) {
    const PairMap pair = ppair_map[s];

    for (int b = 0; b < nperm_per_block; ++b) {
      pES_perm_vec[perm_idx++] =
        pES_perm_up[pair.up * nperm_per_block + b] -
        pES_perm_down[pair.down * nperm_per_block + b];
    }
  }
}

//' @title Permutation Tests for Directional Gene Sets
//'
//' @description Calculate permutation enrichment scores for directional gene
//'   sets and update vectors needed to calculate NES and p-values.
//'
//' @inheritParams calc_ES_perm
//' @param unique_m_up integer vector of the unique number of up-regulated genes
//'   found in the directional gene sets, sorted in ascending order.
//' @param unique_w_up integer vector; the differences between the total number
//'   of genes and the elements of \code{unique_m_up} (unique number of genes
//'   not up-regulated in the set).
//' @param unique_m_down integer vector of the unique number of down-regulated
//'   genes found in the directional gene sets, sorted in ascending order.
//' @param unique_w_down integer vector; the differences between the total
//'   number of genes and the elements of \code{unique_m_down} (unique number of
//'   genes not down-regulated in the set).
//' @param map_unique_to_pairs_up a 1-based integer vector that maps each unique
//'   number of up-regulated genes to the unique pairs of up- and down-regulated
//'   genes.
//' @param map_unique_to_pairs_down a 1-based integer vector that maps each
//'   unique number of down-regulated genes to the unique pairs of up- and
//'   down-regulated genes.
//' @param Rnthreads integer; the number of threads that OpenMP should use.
//'
//' @returns Nothing. The vectors \code{n_same_sign}, \code{n_as_extreme}, and
//'   \code{sum_ES_perm} are modified in place.
//'
//' @author Tyler Sagendorf
//'
//' @noRd

// [[Rcpp::export(.Cpp_calc_ES_perm_dir)]]
void calc_ES_perm_dir(SEXP n_same_sign,
                      SEXP n_as_extreme,
                      SEXP sum_ES_perm,
                      const int nperm,
                      const SEXP ES_dbl,
                      const SEXP ES_end,
                      const SEXP y_dbl,
                      const int max_size,
                      const SEXP Rsum_ranks,
                      const SEXP unique_m_up,
                      const SEXP unique_w_up,
                      const SEXP unique_m_down,
                      const SEXP unique_w_down,
                      SEXP map_unique_to_pairs_up,
                      SEXP map_unique_to_pairs_down,
                      const SEXP Rnthreads)
{
  const int n_towers = nperm / NPERM_PER_TOWER;
  const int nthreads = get_nthreads(Rnthreads, n_towers);

  int *pn_same_sign = INTEGER(n_same_sign);
  int *pn_as_extreme = INTEGER(n_as_extreme);
  double *psum_ES_perm = REAL(sum_ES_perm);
  const double *pES_dbl = REAL(ES_dbl);
  const int *pES_end = INTEGER(ES_end);
  const double *py_dbl = REAL(y_dbl);
  const float sum_ranks = (float) REAL(Rsum_ranks)[0];
  int *punique_m_up = INTEGER(unique_m_up);
  int *punique_w_up = INTEGER(unique_w_up);
  int *punique_m_down = INTEGER(unique_m_down);
  int *punique_w_down = INTEGER(unique_w_down);
  int *pmap_unique_to_pairs_up = INTEGER(map_unique_to_pairs_up);
  int *pmap_unique_to_pairs_down = INTEGER(map_unique_to_pairs_down);

  const int n_genes = Rf_length(y_dbl);
  const int n_sets = Rf_length(ES_dbl);
  const int n_pairs = Rf_length(map_unique_to_pairs_up); // n_pairs <= n_sets
  const int n_sizes_up = Rf_length(unique_m_up);
  const int n_sizes_down = Rf_length(unique_m_down);

  std::vector<float> ES(n_sets);
  float *pES = &ES[0];
  for (int i = 0; i < n_sets; ++i) {
    pES[i] = (float) pES_dbl[i];
  }

  std::vector<float> y(n_genes);
  float *py = &y[0];
  for (int i = 0; i < n_genes; ++i) {
    py[i] = (float) py_dbl[i];
  }

  std::vector<PairMap> pair_map(n_pairs);
  PairMap *ppair_map = &pair_map[0];
  for (int i = 0; i < n_pairs; ++i) {
    ppair_map[i].up = pmap_unique_to_pairs_up[i] - 1;
    ppair_map[i].down = pmap_unique_to_pairs_down[i] - 1;
  }

  std::vector<PermStats> perm_stats(n_pairs * nthreads);
  PermStats *pperm_stats = &perm_stats[0];

  std::vector<ESBounds> ES_bounds(n_pairs);
  ESBounds *pES_bounds = &ES_bounds[0];
  pES_bounds[0].start = 0;
  pES_bounds[0].end = pES_end[0];
  for (int i = 1; i < n_pairs; ++i) {
    pES_bounds[i].start = pES_end[i - 1];
    pES_bounds[i].end = pES_end[i];
  }
  update_first_positive(pES_bounds, n_pairs, pES);

  // Update end positions of down-regulated genes to avoid overlap with
  // up-regulated genes
  for (int i = 0; i < n_sizes_down; ++i) {
    punique_m_down[i] = (max_size - 1) - punique_m_down[i];
  }

  std::vector<float> inv_w_up(n_sizes_up);
  float *pinv_w_up = &inv_w_up[0];
  for (int i = 0; i < n_sizes_up; ++i) {
    pinv_w_up[i] = (float) (1.0 / punique_w_up[i]);
  }

  std::vector<float> inv_w_down(n_sizes_down);
  float *pinv_w_down = &inv_w_down[0];
  for (int i = 0; i < n_sizes_down; ++i) {
    pinv_w_down[i] = (float) (1.0 / punique_w_down[i]);
  }

  std::vector<float> ES_perm_vec(n_pairs * NPERM_PER_BLOCK * nthreads);
  std::vector<float> ES_perm_down(n_sizes_down * NPERM_PER_BLOCK * nthreads);
  std::vector<float> ES_perm_up(n_sizes_up * NPERM_PER_BLOCK * nthreads);
  float *pES_perm_vec = &ES_perm_vec[0];
  float *pES_perm_down = &ES_perm_down[0];
  float *pES_perm_up = &ES_perm_up[0];

  std::vector<int> n_as_extreme_threads(n_sets * nthreads);
  int *pn_as_extreme_threads = &n_as_extreme_threads[0];

  uint64_t _seed = dqrng::get_seed_from_r();
  global_rng->seed(_seed);

  const int n_blocks_per_tower = NPERM_PER_TOWER / NPERM_PER_BLOCK;

  // I create hypertowers (collections of towers) because
  // Rcpp::checkUserInterrupt() must be called outside of the OpenMP for loop.
  const int hypertower_size = nthreads * TOWERS_PER_HYPERTOWER;

  int hypertower_start = 0;
  int towers_remaining = n_towers;

  // Complete hypertowers
  while (towers_remaining >= hypertower_size) {
    Rcpp::checkUserInterrupt();

    #pragma omp parallel for num_threads(nthreads)
    for (int tower_id = 0; tower_id < hypertower_size; ++tower_id) {
      auto rng_tower = global_rng->clone(hypertower_start + tower_id);
      const int thread_id = GET_THREAD_ID();

      float *pES_perm_vec_tower = pES_perm_vec + n_pairs * NPERM_PER_BLOCK * thread_id;
      float *pES_perm_down_tower = pES_perm_down + n_sizes_down * NPERM_PER_BLOCK * thread_id;
      float *pES_perm_up_tower = pES_perm_up + n_sizes_up * NPERM_PER_BLOCK * thread_id;
      int *pn_as_extreme_tower = pn_as_extreme_threads + n_sets * thread_id;
      PermStats *pperm_stats_tower = pperm_stats + n_pairs * thread_id;

      for (int i = 0; i < n_blocks_per_tower; ++i) {
        calc_ES_perm_dir_internal(
          *rng_tower,
          pES_perm_vec_tower,
          pES_perm_down_tower,
          pES_perm_up_tower,
          n_genes,
          n_sizes_down,
          n_sizes_up,
          n_pairs,
          NPERM_PER_BLOCK,
          py,
          max_size,
          sum_ranks,
          punique_m_down,
          punique_m_up,
          pinv_w_up,
          pinv_w_down,
          ppair_map
        );

        update_n_as_extreme(
          pn_as_extreme_tower,
          pperm_stats_tower,
          pES_perm_vec_tower,
          pES,
          pES_bounds,
          n_pairs,
          NPERM_PER_BLOCK
        );
      }
    }

    hypertower_start += hypertower_size;
    towers_remaining -= hypertower_size;
  }

  Rcpp::checkUserInterrupt();

  // Partial hypertower (the complete towers only)
  #pragma omp parallel for num_threads(nthreads)
  for (int tower_id = 0; tower_id < towers_remaining; ++tower_id) {
    auto rng_tower = global_rng->clone(hypertower_start + tower_id);
    const int thread_id = GET_THREAD_ID();

    float *pES_perm_vec_tower = pES_perm_vec + n_pairs * NPERM_PER_BLOCK * thread_id;
    float *pES_perm_down_tower = pES_perm_down + n_sizes_down * NPERM_PER_BLOCK * thread_id;
    float *pES_perm_up_tower = pES_perm_up + n_sizes_up * NPERM_PER_BLOCK * thread_id;
    int *pn_as_extreme_tower = pn_as_extreme_threads + n_sets * thread_id;
    PermStats *pperm_stats_tower = pperm_stats + n_pairs * thread_id;

    for (int i = 0; i < n_blocks_per_tower; ++i) {
      calc_ES_perm_dir_internal(
        *rng_tower,
        pES_perm_vec_tower,
        pES_perm_down_tower,
        pES_perm_up_tower,
        n_genes,
        n_sizes_down,
        n_sizes_up,
        n_pairs,
        NPERM_PER_BLOCK,
        py,
        max_size,
        sum_ranks,
        punique_m_down,
        punique_m_up,
        pinv_w_up,
        pinv_w_down,
        ppair_map
      );

      update_n_as_extreme(
        pn_as_extreme_tower,
        pperm_stats_tower,
        pES_perm_vec_tower,
        pES,
        pES_bounds,
        n_pairs,
        NPERM_PER_BLOCK
      );
    }
  }

  const int nperm_remaining = nperm % NPERM_PER_TOWER;

  // The last tower may be partially filled. The individual blocks in the tower
  // may be complete, or the first block may be a partial one.
  if (nperm_remaining != 0) {
    auto rng_partial_tower = global_rng->clone(n_towers);

    const int nperm_in_partial_block = nperm_remaining % NPERM_PER_BLOCK;

    if (nperm_in_partial_block != 0) {
      calc_ES_perm_dir_internal(
        *rng_partial_tower,
        pES_perm_vec,
        pES_perm_down,
        pES_perm_up,
        n_genes,
        n_sizes_down,
        n_sizes_up,
        n_pairs,
        nperm_in_partial_block,
        py,
        max_size,
        sum_ranks,
        punique_m_down,
        punique_m_up,
        pinv_w_up,
        pinv_w_down,
        ppair_map
      );

      update_n_as_extreme(
        pn_as_extreme,
        pperm_stats,
        pES_perm_vec,
        pES,
        pES_bounds,
        n_pairs,
        nperm_in_partial_block
      );
    }

    Rcpp::checkUserInterrupt();

    const int n_blocks_remaining = nperm_remaining / NPERM_PER_BLOCK;

    for (int i = 0; i < n_blocks_remaining; ++i) {
      calc_ES_perm_dir_internal(
        *rng_partial_tower,
        pES_perm_vec,
        pES_perm_down,
        pES_perm_up,
        n_genes,
        n_sizes_down,
        n_sizes_up,
        n_pairs,
        NPERM_PER_BLOCK,
        py,
        max_size,
        sum_ranks,
        punique_m_down,
        punique_m_up,
        pinv_w_up,
        pinv_w_down,
        ppair_map
      );

      update_n_as_extreme(
        pn_as_extreme,
        pperm_stats,
        pES_perm_vec,
        pES,
        pES_bounds,
        n_pairs,
        NPERM_PER_BLOCK
      );
    }
  }

  combine_thread_results(
    nthreads,
    n_sets,
    n_pairs,
    pperm_stats,
    pn_as_extreme_threads,
    pn_as_extreme
  );

  update_output_vectors(
    pn_same_sign,
    psum_ES_perm,
    n_pairs,
    nperm,
    pES_bounds,
    pperm_stats
  );
}
