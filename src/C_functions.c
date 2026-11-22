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


SEXP _C_gene_sets_to_indices(const SEXP gene_sets,
                             const SEXP background,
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
  int max_size_derived = 0;

  for (int j = 0; j < n_gene_sets; ++j) {
    SEXP s = VECTOR_ELT(gene_sets, j);

    if (TYPEOF(s) != STRSXP) {
      Rf_errorcall(R_NilValue, "%s", err);
    }

    max_size_derived = MAX(max_size_derived, Rf_length(s));
  }

  const int min_size = INTEGER(Rmin_size)[0];
  const int max_size = INTEGER(Rmax_size)[0];

  if (max_size_derived < min_size) {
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
  int *matches = (int *) R_Calloc(max_size_derived, int);

  // Fill hash table with 0-based indices of `background`
  for (int i = 0; i < n_background; ++i) {
    hash_id = HASH_STRING(pbackground[i], n_bits);

    // Linear probing. Assume `background` does not contain duplicates
    while (hashtable[hash_id] != NO_MATCH) {
      hash_id = (hash_id + 1) >= hash_size ? 0 : (hash_id + 1);
    }

    hashtable[hash_id] = i;
  }

  // Indicator vector for duplicate matches
  int *restrict duped = (int *) R_Calloc(n_background, int);

  int n_nomatch = 0;
  int n_empty = 0;
  int warn_duped = 0;

  SEXP empty_vec = PROTECT(Rf_allocVector(INTSXP, 0));

  SEXP out = PROTECT(Rf_allocVector(VECSXP, n_gene_sets));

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

      SET_VECTOR_ELT(out, j, empty_vec);
    } else {
      SEXP temp = PROTECT(Rf_allocVector(INTSXP, set_size));
      int *ptemp = INTEGER(temp);

      for (int i = 0; i < set_size; ++i) {
        ptemp[i] = matches[i];
      }

      SET_VECTOR_ELT(out, j, temp);

      UNPROTECT(1);
    }
  }

  R_Free(hashtable);
  R_Free(duped);
  R_Free(matches);

  UNPROTECT(2);

  if ((n_nomatch == n_gene_sets) & (INTEGER(error_nomatch)[0])) {
    Rf_errorcall(
      R_NilValue,
      "No elements of `gene_sets` matched `names(stats)`."
    );
  }

  if ((n_empty == n_gene_sets) & (INTEGER(error_all_empty)[0] == 1)) {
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

  return out;
}


// Must return an SEXP to work with .Call()
SEXP _C_check_up_down_overlap(const SEXP gene_indices_down,
                              const SEXP gene_indices_up,
                              const SEXP Rn_genes) {
  const int n = Rf_length(gene_indices_down);
  const int n_genes = INTEGER(Rn_genes)[0];

  // Indicator vector for overlap between the gene indices
  int *restrict duped = (int *) R_Calloc(n_genes, int);

  int any_duped = 0;

  for (int i = 0; i < n; ++i) {
    memset(duped, 0, sizeof(int) * n_genes);

    const SEXP v1 = VECTOR_ELT(gene_indices_down, i);
    const SEXP v2 = VECTOR_ELT(gene_indices_up, i);

    const int n1 = Rf_length(v1);
    const int n2 = Rf_length(v2);

    if ((n1 == 0) | (n2 == 0)) {
      continue;
    }

    const int *restrict pv1 = INTEGER(v1);
    const int *restrict pv2 = INTEGER(v2);

    for (int j = 0; j < n1; ++j) {
      duped[pv1[j]] = 1;
    }

    for (int k = 0; k < n2; ++k) {
      if (duped[pv2[k]] == 1) {
        any_duped = 1;
        goto end;
      }
    }
  }

  end:;

  R_Free(duped);

  return Rf_ScalarLogical(any_duped);
}


SEXP _C_calc_ES(const SEXP gene_set_indices,
                const SEXP y) {
  const int n_gene_sets = Rf_length(gene_set_indices);

  SEXP ES = PROTECT(Rf_allocVector(REALSXP, n_gene_sets));
  double *pES = REAL(ES);

  const double *py = REAL(y);
  const int n_genes = Rf_length(y);
  const double sum_ranks = (double) (n_genes * (n_genes + 1)) / 2;

  for (int j = 0; j < n_gene_sets; ++j) {
    const SEXP matches = VECTOR_ELT(gene_set_indices, j);
    const int *pmatches = INTEGER(matches);
    const int set_size = Rf_length(matches);

    if (set_size == 0) {
      pES[j] = 0.0;
      continue;
    }

    double delta_ranks = -sum_ranks;
    double sum_y = 0.0;
    double sum_ry = 0.0;

    for (int i = 0; i < set_size; ++i) {
      const int idx = pmatches[i];
      const double y_i = py[idx];
      const double r_i = (double) (idx + 1);

      delta_ranks += r_i;
      sum_y += y_i;
      sum_ry += r_i * y_i;
    }

    pES[j] = (sum_y == 0.0) ? NA_REAL :
      (sum_ry / sum_y) + (delta_ranks / (double) (n_genes - set_size));
  }

  UNPROTECT(1);

  return ES;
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
