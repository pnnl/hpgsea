#' @title Validate Gene-Level Values
#'
#' @description Validate `stats`, remove missing values, and sort genes
#'   lexicographically.
#'
#' @inheritParams hpgsea
#'
#' @author Tyler Sagendorf
#'
#' @importFrom collapse any_duplicated radixorder
#'
#' @noRd
.prepare_stats <- function(stats) {
  if (
    !is.vector(stats, mode = "numeric") ||
      is.null(names(stats)) ||
      anyNA(names(stats)) ||
      any_duplicated(names(stats))
  ) {
    stop("`stats` must be a numeric vector with unique names.", call. = FALSE)
  }

  # Sort stats in increasing order such that the 1-based indices are the ranks
  genes <- names(stats)
  o <- radixorder(stats, genes, decreasing = FALSE, na.last = NA)

  if (length(o) < 3L) {
    stop("`stats` must have at least 3 nonmissing values.", call. = FALSE)
  }

  stats <- fsubset(stats, o)
  names(stats) <- fsubset(genes, o)

  storage.mode(stats) <- "double"

  return(stats)
}


#' @title Validate hpgsea function parameters
#'
#' @inheritParams hpgsea
#'
#' @returns Nothing.
#'
#' @author Tyler Sagendorf
#'
#' @noRd
.validate_params <- function(alpha = 1,
                             nperm = 1e6L,
                             min_size = 2L,
                             max_size = Inf,
                             sort = TRUE,
                             nthreads = 1L,
                             n_genes,
                             directional = FALSE) {
  if (
    !is.vector(alpha, mode = "numeric") ||
      length(alpha) != 1L ||
      is.na(alpha) ||
      is.infinite(alpha) ||
      alpha < 0
  ) {
    stop("`alpha` must be a single non-negative real number.", call. = FALSE)
  }

  if (
    !is.vector(nperm, mode = "numeric") ||
      length(nperm) != 1L ||
      is.na(nperm) ||
      nperm < 0L ||
      nperm > 2e9L || # close to .Machine$integer.max
      nperm %% 1 != 0
  ) {
    stop("`nperm` must be an integer between 0 and 2 billion.", call. = FALSE)
  }

  if (
    !is.vector(min_size, mode = "numeric") ||
      length(min_size) != 1L ||
      is.na(min_size) ||
      min_size < 2L ||
      min_size >= n_genes ||
      min_size %% 1 != 0
  ) {
    stop(
      "`min_size` must be >= 2 and less than ",
      "the number of nonmissing values in `stats`.",
      call. = FALSE
    )
  }

  if (
    !(is.infinite(max_size) || is.vector(max_size, mode = "numeric")) ||
      length(max_size) != 1L ||
      is.na(max_size) ||
      max_size < min_size ||
      (!is.infinite(max_size) && max_size %% 1 != 0)
  ) {
    stop("`max_size` must be Inf or an integer >= min_size.", call. = FALSE)
  }

  if (
    !is.vector(sort, mode = "logical") ||
      length(sort) != 1L ||
      is.na(sort)
  ) {
    stop("`sort` must be TRUE or FALSE.", call. = FALSE)
  }

  if (
    !is.vector(nthreads, mode = "numeric") ||
    length(nthreads) != 1L ||
    is.na(nthreads) ||
    nthreads < 0L ||
    nthreads %% 1 != 0
  ) {
    stop(
      "`nthreads` must be an integer >= 0.",
      call. = FALSE
    )
  }

  if (
    !is.vector(directional, mode = "logical") ||
    length(directional) != 1L ||
    is.na(directional)
  ) {
    stop("`directional` must be TRUE or FALSE", call. = FALSE)
  }
}


.C_gene_sets_to_indices <- function(gene_sets,
                                    background,
                                    min_size = 2L,
                                    max_size = length(background) - 1L,
                                    error_all_empty = TRUE,
                                    error_nomatch = TRUE) {
  .Call(
    "_C_gene_sets_to_indices",
    gene_sets,
    background,
    min_size,
    max_size,
    error_all_empty,
    error_nomatch
  )
}


.C_check_up_down_overlap <- function(gene_indices_down,
                                     gene_indices_up,
                                     n_genes) {
  any_duped <- .Call(
    "_C_check_up_down_overlap",
    gene_indices_down,
    gene_indices_up,
    n_genes
  )

  if (any_duped) {
    stop(
      "At least one gene set has one or more genes that are both up (suffix \";u\") and down (suffix \";d\").",
      call. = FALSE
    )
  }
}


.C_calc_ES <- function(gene_indices,
                       y) {
  .Call(
    "_C_calc_ES",
    gene_indices,
    y
  )
}


#' @title Calculate Enrichment Scores
#'
#' @author Tyler Sagendorf
#'
#' @importFrom collapse fsubset vlengths
#'
#' @noRd
.calc_ES <- function(y,
                     gene_sets,
                     min_size = 2L,
                     max_size = length(y) - 1L,
                     directional = FALSE) {
  background <- names(y)

  if (directional) {
    error_all_empty <- FALSE
    error_nomatch <- FALSE

    gene_indices_down <- .C_gene_sets_to_indices(
      gene_sets = gene_sets,
      background = paste0(background, ";d"),
      min_size = min_size,
      max_size = max_size,
      error_all_empty = error_all_empty,
      error_nomatch = error_nomatch
    )

    gene_indices_up <- .C_gene_sets_to_indices(
      gene_sets = gene_sets,
      background = paste0(background, ";u"),
      min_size = min_size,
      max_size = max_size,
      error_all_empty = error_all_empty,
      error_nomatch = error_nomatch
    )

    # Genes cannot be both up-regulated and down-regulated in the same set
    .C_check_up_down_overlap(
      gene_indices_down = gene_indices_down,
      gene_indices_up = gene_indices_up,
      n_genes = length(background)
    )

    gene_set_names <- names(gene_sets)

    set_sizes_down <- vlengths(gene_indices_down, use.names = FALSE)
    set_sizes_up <- vlengths(gene_indices_up, use.names = FALSE)

    keep <- which((set_sizes_down != 0L) | (set_sizes_up != 0L))

    if (length(keep) == 0L) {
      stop(
        "directional = TRUE, but no elements of `gene_sets` match paste0(names(stats), \";d\") or paste0(names(stats), \";u\")."
      )
    }

    if (length(keep) < length(gene_sets)) {
      gene_set_names <- fsubset(gene_set_names, keep)

      gene_indices_down <- fsubset(gene_indices_down, keep)
      gene_indices_up <- fsubset(gene_indices_up, keep)

      set_sizes_down <- fsubset(set_sizes_down, keep)
      set_sizes_up <- fsubset(set_sizes_up, keep)
    }

    set_sizes <- set_sizes_down + set_sizes_up

    ES_down <- .C_calc_ES(
      gene_indices = gene_indices_down,
      y = y
    )

    ES_up <- .C_calc_ES(
      gene_indices = gene_indices_up,
      y = y
    )

    ES <- ES_up - ES_down
  } else {
    gene_indices <- .C_gene_sets_to_indices(
      gene_sets = gene_sets,
      background = background,
      min_size = min_size,
      max_size = max_size,
      error_all_empty = TRUE,
      error_nomatch = TRUE
    )

    gene_set_names <- names(gene_sets)

    set_sizes <- vlengths(gene_indices, use.names = FALSE)

    keep <- which(set_sizes != 0L)

    if (length(keep) < length(gene_sets)) {
      gene_set_names <- fsubset(gene_set_names, keep)

      gene_indices <- fsubset(gene_indices, keep)

      set_sizes <- fsubset(set_sizes, keep)
    }

    ES <- .C_calc_ES(
      gene_indices = gene_indices,
      y = y
    )

    ES_up <- ES_down <- set_sizes_up <- set_sizes_down <- NULL
  }

  tab <- data.table(
    set = gene_set_names,
    set_size = set_sizes,
    set_size_up = set_sizes_up,
    set_size_down = set_sizes_down,
    ES = ES,
    ES_u = ES_up,
    ES_d = ES_down,
    stringsAsFactors = FALSE
  )

  return(tab)
}


#' @title Szudzik's Pairing Function for Two Integer Vectors
#'
#' @description A pairing function with 100%% packing efficiency that maps a
#'   pair of non-negative integers (order matters) to a single unique integer
#'   (Szudzik, 2006).
#'
#' @param x,y vectors of non-negative integers with the same length.
#'
#' @returns A vector of non-negative integers that uniquely identifies each pair
#'   of values (\code{x}, \code{y}).
#'
#' @author Pairing function devised by Matthew Szudzik. Code written by Tyler
#'   Sagendorf.
#'
#' @references Szudzik, M. (2006). An Elegant Pairing Function. Wolfram Science
#'   Conference. \url{http://szudzik.com/ElegantPairing.pdf}
#'
#' @noRd
.C_pair_szudzik <- function(x, y) {
  .Call("_C_pair_szudzik", x, y)
}


#' @title Get Unique Set Sizes and Other Information for Permutations
#'
#' @inheritParams .calc_ES_perm
#'
#' @returns A named list.
#'
#' @author Tyler Sagendorf
#'
#' @importFrom collapse fmatch funique
#'
#' @noRd
.unique_set_sizes <- function(n_genes,
                              m,
                              m_d = NULL) {
  if (is.null(m_d)) {
    unique_m <- funique(m)
    unique_w <- n_genes - unique_m

    map_unique_to_all_sets <- fmatch(m, unique_m)

    ES_end <- which(!duplicated(map_unique_to_all_sets, fromLast = TRUE))

    out <- list(
      "unique_m" = unique_m,
      "unique_w" = unique_w,
      "ES_end" = ES_end
    )
  } else {
    # Unique combinations of the number of up and down genes. Sorted by the
    # number of up-regulated genes and then by the number of down-regulated
    # genes.
    unique_pairs <- unique(cbind(m, m_d))

    unique_pairs_m_up <- unique_pairs[, 1L]
    unique_pairs_w_up <- n_genes - unique_pairs_m_up

    unique_pairs_m_down <- unique_pairs[, 2L]
    unique_pairs_w_down <- n_genes - unique_pairs_m_down

    # Unique number of up-regulated genes and the unique number of
    # down-regulated genes (separate, sorted vectors)
    unique_m_up <- funique(unique_pairs_m_up)
    unique_w_up <- n_genes - unique_m_up

    unique_m_down <- funique(unique_pairs_m_down, sort = TRUE)
    unique_w_down <- n_genes - unique_m_down

    map_pairs_to_all_sets <- fmatch(
      .C_pair_szudzik(m, m_d),
      .C_pair_szudzik(unique_pairs_m_up, unique_pairs_m_down)
    )

    map_unique_to_pairs_up <- fmatch(unique_pairs_m_up, unique_m_up)
    map_unique_to_pairs_down <- fmatch(unique_pairs_m_down, unique_m_down)

    ES_end <- which(!duplicated(map_pairs_to_all_sets, fromLast = TRUE))

    out <- list(
      "unique_m_up" = unique_m_up,
      "unique_w_up" = unique_w_up,
      "unique_m_down" = unique_m_down,
      "unique_w_down" = unique_w_down,
      "map_unique_to_pairs_up" = map_unique_to_pairs_up,
      "map_unique_to_pairs_down" = map_unique_to_pairs_down,
      "ES_end" = ES_end
    )
  }

  return(out)
}


#' @title Calculate Permutation Enrichment Scores
#'
#' @inheritParams hpgsea
#' @inheritParams .calc_ES
#' @param ES_list list; output of `.calc_ES()`.
#'
#' @returns A `data.table`.
#'
#' @author Tyler Sagendorf
#'
#' @importFrom collapse alloc fsubset whichNA
#' @importFrom data.table data.table := setorderv
#'
#' @noRd
.calc_ES_perm <- function(tab,
                          y,
                          n_genes,
                          sum_ranks,
                          nperm = 1e6L,
                          nthreads = 1L,
                          directional = FALSE) {
  tab[, row_order := seq_len(.N)]

  max_size <- max(tab[["set_size"]])

  # Sorting by set size and then ES allows for major optimizations
  setorderv(
    x = tab,
    cols = intersect(
      c("set_size_up", "set_size_down", "set_size", "ES", "row_order"),
      colnames(tab)
    )
  )

  # Reordered
  ES <- tab[["ES"]]
  if (directional) {
    m <- tab[["set_size_up"]]
    m_d <- tab[["set_size_down"]]
  } else {
    m <- tab[["set_size"]]
    m_d <- NULL
  }

  # The ES will be NA if the y for all genes in the set are 0
  idx_not_NA <- whichNA(ES, invert = TRUE)

  if (length(idx_not_NA) == 0L) {
    nperm <- 0L
  } else if (length(idx_not_NA) < length(ES)) {
    m <- fsubset(m, idx_not_NA)
    ES <- fsubset(ES, idx_not_NA)

    if (directional) {
      m_d <- fsubset(m_d, idx_not_NA)
    }
  }

  # Vectors updated by permutation tests
  n_same_sign <- alloc(0L, length(ES))
  n_as_extreme <- alloc(0L, length(ES))
  sum_ES_perm <- alloc(0, length(ES))

  if (nperm > 0L) {
    size_list <- .unique_set_sizes(
      n_genes = n_genes,
      m = m,
      m_d = m_d
    )

    list2env(x = size_list, envir = environment())

    if (directional) {
      .Cpp_calc_ES_perm_dir(
        n_same_sign,
        n_as_extreme,
        sum_ES_perm,
        nperm,
        ES,
        ES_end,
        y,
        max_size,
        sum_ranks,
        unique_m_up,
        unique_w_up,
        unique_m_down,
        unique_w_down,
        map_unique_to_pairs_up,
        map_unique_to_pairs_down,
        nthreads
      )
    } else {
      .Cpp_calc_ES_perm(
        n_same_sign,
        n_as_extreme,
        sum_ES_perm,
        nperm,
        ES,
        ES_end,
        y,
        max_size,
        sum_ranks,
        unique_m,
        unique_w,
        nthreads
      )
    }
  }

  tab[idx_not_NA, `:=`(
    n_same_sign = n_same_sign,
    n_as_extreme = n_as_extreme,
    sum_ES_perm = sum_ES_perm
  )]

  setorderv(tab, cols = "row_order", order = 1L) # original row order

  return(tab)
}


#' @title Calculate P-values and Normalized Enrichment Scores
#'
#' @param tab a `data.table`. The output of `.calc_ES_perm()`.
#' @inheritParams hpgsea
#'
#' @returns A `data.frame`.
#'
#' @author Tyler Sagendorf
#'
#' @importFrom collapse whichNA whichv
#' @importFrom data.table := setorderv setDF
#' @importFrom stats p.adjust
#'
#' @noRd
.calc_pvals <- function(tab,
                        nperm = 1e6L,
                        sort = TRUE,
                        alternative = "two.sided") {
  tab[, NES := ES / (sum_ES_perm / n_same_sign)]

  switch(
    EXPR = alternative,
    two.sided = {
      tab[
        whichNA(ES, invert = TRUE),
        p_value := (n_as_extreme + 1L) / (n_same_sign + 1L)
      ]
    },
    less = {
      tab[
        whichNA(ES, invert = TRUE),
        p_value := ifelse(
          ES < 0,
          n_as_extreme + 1L,
          nperm - n_as_extreme + 1L
        ) / (nperm + 1L)
      ]
    },
    greater = {
      tab[
        whichNA(ES, invert = TRUE),
        p_value := ifelse(
          ES >= 0,
          n_as_extreme + 1L,
          nperm - n_as_extreme + 1L
        ) / (nperm + 1L)
      ]
    }
  )

  tab[
    whichv(n_same_sign, 0L), # only happens when nperm is very small
    `:=`(
      NES = NA_real_,
      p_value = NA_real_
    )
  ]

  # NOTE this shouldn't happen. Throw an error instead?
  tab[
    is.na(NES) | is.infinite(NES),
    `:=`(
      NES = NA_real_,
      p_value = NA_real_
    )
  ]

  if (nperm == 0L) {
    tab[, `:=`(
      n_same_sign = NA_integer_,
      n_as_extreme = NA_integer_,
      p_value = NA_real_
    )]
  } else if (sort) {
    setorderv(x = tab, cols = "p_value", order = 1L)
  }

  tab[, adj_p_value := p.adjust(p_value, method = "BH")]

  keep_cols <- intersect(
    c(
      "sample", "set", "set_size",
      "ES_u", "ES_d", "ES", "NES",
      "n_same_sign", "n_as_extreme",
      "p_value", "adj_p_value"
    ),
    colnames(tab)
  )

  tab <- tab[, keep_cols, with = FALSE]

  setDF(tab)

  return(tab)
}
