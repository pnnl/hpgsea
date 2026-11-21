#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <stdint.h>

#define MIN(x, y) (x) > (y) ? (y) : (x)
#define MAX(x, y) (x) > (y) ? (x) : (y)

#undef SEXPPTR_RO
#define SEXPPTR_RO(x) ((const SEXP *) DATAPTR_RO(x))

#define HASH(key, n_bits) (3141592653U * (unsigned int) (key) >> (32 - (n_bits)))
#define HASH_STRING(key, n_bits) HASH(((uintptr_t) (key) & 0xffffffff), n_bits)
#define NO_MATCH -1


SEXP _C_calc_ES(const SEXP gene_sets,
                const SEXP background,
                const SEXP y,
                const SEXP Rmin_size,
                const SEXP Rmax_size,
                const SEXP error_all_empty,
                const SEXP error_nomatch) {
  const char *err = "`gene_sets` must be a named list of character vectors.";

  if (TYPEOF(gene_sets) != VECSXP) {
    Rf_errorcall(R_NilValue, "%s", err);
  }

  SEXP names = Rf_getAttrib(gene_sets, R_NamesSymbol);

  if (names == R_NilValue) {
    Rf_errorcall(R_NilValue, "%s", err);
  }

  const int n_gene_sets = Rf_length(gene_sets);
  int max_size = 0;

  for (int j = 0; j < n_gene_sets; ++j) {
    SEXP s = VECTOR_ELT(gene_sets, j);

    if (TYPEOF(s) != STRSXP) {
      Rf_errorcall(R_NilValue, "%s", err);
    }

    max_size = MAX(max_size, Rf_length(s));
  }

  const int min_size = INTEGER(Rmin_size)[0];
  max_size = MIN(max_size, INTEGER(Rmax_size)[0]);

  if (max_size < min_size) {
    Rf_errorcall(
      R_NilValue,
      "All vectors in `gene_sets` contain fewer than `min_size` elements."
    );
  }

  const int n_background = Rf_length(background);
  const SEXP *pbackground = SEXPPTR_RO(background);

  // Build the hash table
  const size_t n_background_2 = 2U * (size_t) n_background;
  unsigned int n_bits = 8;
  size_t hash_size = 256;

  while (hash_size < n_background_2) {
    hash_size *= 2U;
    ++n_bits;
  }

  int *restrict hashtable = (int *) R_Calloc(hash_size, int);
  size_t hash_id = 0;

  for (int i = 0; i < hash_size; ++i) {
    hashtable[i] = NO_MATCH;
  }

  // Vector to store indices for matches
  int *matches = (int *) R_Calloc(max_size, int);

  // Fill hash table with 0-based indices of `background`
  for (int i = 0; i < n_background; ++i) {
    hash_id = HASH_STRING(pbackground[i], n_bits);

    // Linear probing. Assume `background` does not contain duplicates
    while (hashtable[hash_id] != NO_MATCH) {
      hash_id = (hash_id + 1) >= hash_size ? 0 : (hash_id + 1);
    }

    hashtable[hash_id] = i;
  }

  SEXP ES = PROTECT(Rf_allocVector(REALSXP, n_gene_sets));
  double *pES = REAL(ES);
  memset(pES, 0, sizeof(double) * n_gene_sets);

  SEXP set_sizes = PROTECT(Rf_allocVector(INTSXP, n_gene_sets));
  int *pset_sizes = INTEGER(set_sizes);
  memset(pset_sizes, 0, sizeof(int) * n_gene_sets);

  double *py = REAL(y);
  const int n_genes = Rf_length(y);
  const double sum_ranks = (double) (n_genes * (n_genes + 1)) / 2;

  // Indicator vector for duplicate matches
  int *restrict duped = (int *) R_Calloc(n_background, int);

  int n_nomatch = 0;
  int n_empty = 0;
  int warn_duped = 0;

  for (int j = 0; j < n_gene_sets; ++j) {
    memset(duped, 0, sizeof(int) * n_background);

    SEXP s = VECTOR_ELT(gene_sets, j);
    const SEXP *ps = SEXPPTR_RO(s);
    const int ns = Rf_length(s);

    int set_size = 0;

    // Hash table lookup
    for (int i = 0; i < ns; ++i) {
      const SEXP gene = ps[i];

      if (gene == NA_STRING) {
        continue;
      }

      hash_id = HASH_STRING(gene, n_bits);
      int match_id = hashtable[hash_id];

      while (match_id != NO_MATCH) {
        if (pbackground[match_id] == gene) {
          if (duped[match_id] == 0) { // not already matched
            matches[set_size++] = match_id;
          } else {
            warn_duped = 1;
          }

          duped[match_id] = 1;

          break;
        }

        hash_id = (hash_id + 1) >= hash_size ? 0 : (hash_id + 1);
        match_id = hashtable[hash_id];
      }
    }

    n_nomatch += set_size == 0;

    if ((set_size < min_size) | (set_size > max_size)) {
      ++n_empty;
      continue;
    }

    pset_sizes[j] = set_size;

    double delta_ranks = -sum_ranks;
    double sum_y = 0.0;
    double sum_ry = 0.0;

    for (int i = 0; i < set_size; ++i) {
      const int idx = matches[i];
      const double y_i = py[idx];
      const double r_i = (double) (idx + 1);

      delta_ranks += r_i;
      sum_y += y_i;
      sum_ry += r_i * y_i;
    }

    pES[j] = (sum_y == 0.0) ? NA_REAL :
      (sum_ry / sum_y) + (delta_ranks / (double) (n_genes - set_size));
  }

  R_Free(hashtable);
  R_Free(duped);
  R_Free(matches);

  // If none of the sets had any matches, nothing further can be done
  if ((n_nomatch == n_gene_sets) & (INTEGER(error_nomatch)[0])) {
    UNPROTECT(2);

    Rf_errorcall(
      R_NilValue,
      "No elements of `gene_sets` matched `names(stats)`."
    );
  }

  if ((n_empty == n_gene_sets) & (INTEGER(error_all_empty)[0] == 1)) {
    UNPROTECT(2);

    Rf_errorcall(
      R_NilValue,
      "All sets in `gene_sets` have fewer than `min_size` or more than `max_size` genes in `names(stats)`."
    );
  }

  if (warn_duped) {
    Rf_warningcall_immediate(
      R_NilValue,
      "One or more vectors in `gene_sets` contained duplicate elements that were removed."
    );
  }

  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));

  SET_VECTOR_ELT(out, 0, set_sizes);
  SET_VECTOR_ELT(out, 1, ES);

  UNPROTECT(3);

  return out;
}


// Integer pairing function by Matthew Szudzik. See utils.R for documentation.
SEXP _C_pair_szudzik(const SEXP x,
                     const SEXP y) {
  const int N = Rf_length(x);

  const int *restrict px = INTEGER(x);
  const int *restrict py = INTEGER(y);

  SEXP out = PROTECT(Rf_allocVector(INTSXP, N));
  int *restrict pout = INTEGER(out);

  for (int i = 0; i < N; ++i) {
    pout[i] = px[i] < py[i] ?
      py[i] * py[i] + px[i] :
      px[i] * (px[i] + 1) + py[i];
  }

  UNPROTECT(1);

  return out;
}
