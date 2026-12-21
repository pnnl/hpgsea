#ifndef HPGSEA_H
#define HPGSEA_H

#ifndef R_NO_REMAP
#  define R_NO_REMAP
#endif

#include <R.h>
#include <Rinternals.h>
#include <stdint.h> // Linux uintptr_t
#include "min_max.h"

#undef SEXPPTR_RO
#define SEXPPTR_RO(x) ((const SEXP *) DATAPTR_RO(x))

#define HASH(key, n_bits) (3141592653U * (unsigned int) (key) >> (32 - (n_bits)))
#define HASH_STRING(key, n_bits) HASH(((uintptr_t) (key) & 0xffffffff), n_bits)
#define NO_MATCH -1

/* Function declarations ---------------------------------------------------- */

SEXP C_gene_sets_to_indices(
    const SEXP gene_sets,
    const SEXP background,
    const SEXP Rmin_size,
    const SEXP Rmax_size,
    const SEXP error_all_empty,
    const SEXP error_nomatch
);

SEXP C_check_up_down_overlap(
    const SEXP gene_indices_down,
    const SEXP gene_indices_up,
    const SEXP Rn_genes
);

SEXP C_calc_ES(
    const SEXP gene_set_indices,
    const SEXP y
);

SEXP C_pair_szudzik(
    const SEXP x,
    const SEXP y
);

#endif // HPGSEA_H
