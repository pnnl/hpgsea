
- [hpgsea](#hpgsea)
  - [Overview](#overview)
  - [Installation](#installation)
  - [Usage](#usage)
    - [Simulate Data](#simulate-data)
    - [Runtime and Results](#runtime-and-results)
    - [Session Information](#session-information)
  - [References](#references)

# hpgsea

<!-- badges: start -->

[![R-CMD-check](https://github.com/pnnl/hpgsea/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/pnnl/hpgsea/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

## Overview

The **hpgsea** R package provides a high-performance variant of
gene-permutation gene set enrichment analysis (GSEA).

The difference between **hpgsea** and classic gene-permutation GSEA is
that the enrichment score (ES) is calculated as the sum of the running
sum, rather than the most extreme value of the running sum ([Subramanian
et al. 2005](#ref-subramanian-gene-2005)). The effect is that
**hpgsea** is unlikely to assign small P-values to gene sets if only a
small proportion of their genes possess extreme values.

Across thousands of simulated datasets and 605 mouse and human datasets,
the statistical power and false positive rates of **hpgsea** were shown
to be comparable to those of the popular
[**fgsea**](https://bioconductor.org/packages//release/bioc/html/fgsea.html)
R package ([Korotkevich et al. 2021](#ref-korotkevich-fast-2021)). When
both methods tested the 605 real-world datasets, **hpgsea** was between
2.4 and 27.5 times faster than **fgsea**.

In addition, **hpgsea** supports the analysis of directional
databases—those, like the Post-Translational Modification Signatures
Database (PTMsigDB), where each member of a set has an expected
direction of change from prior experiments ([Krug et al.
2019](#ref-krug-curated-2019)). The direction of change is indicated by
attaching the suffix “;d” (down-regulated) or “;u” (up-regulated) to
each member of a set; the `hpgsea` function will search for these
suffixes if `directional = TRUE`. See the documentation page for more
details.

All code to obtain the data and reproduce the results are provided in
the manuscript/ directory. The data and results will be available for
download from Zenodo in the near future. Manuscript in preparation.

## Installation

For platform-specific requirements to build **hpgsea** and other R
packages that contain C or C++ code from source, see the [R build
toolchain](https://r-pkgs.org/setup.html#setup-tools) section of the “R
Packages” book by Hadley Wickham.

The development version of **hpgsea**, which requires R \>= 4.0.0, can
then be installed with

``` r
# install.packages("remotes")
remotes::install_github("pnnl/hpgsea")
```

or

``` r
# install.packages("pak")
pak::pak("pnnl/hpgsea")
```

## Usage

### Simulate Data

We will simulate a vector of 10,000 signed gene-level statistics and a
list of 20,000 gene sets by randomly sampling between 5 and 500 genes.

``` r
n_genes <- 1e4L # number of genes
genes <- paste0("gene", seq_len(n_genes))

# Simulate named vector of gene-level values
set.seed(9001L)
stats <- rnorm(n = n_genes)
names(stats) <- genes

head(stats)
```

    ##      gene1      gene2      gene3      gene4      gene5      gene6 
    ## -0.7334116 -0.8734717 -1.7498933  1.1509635  0.2594574 -2.0719773

``` r
# Simulate named list of gene sets
n_sets <- 2e4L
min_size <- 5L
max_size <- 500L
set_sizes <- rep(max_size:min_size, length.out = n_sets)

gene_sets <- lapply(seq_len(n_sets), function(i) {
  set.seed(i)
  sample(x = genes, size = set_sizes[i])
})
names(gene_sets) <- paste0("set", seq_along(gene_sets))

str(head(gene_sets))
```

    ## List of 6
    ##  $ set1: chr [1:500] "gene1017" "gene8004" "gene4775" "gene9725" ...
    ##  $ set2: chr [1:499] "gene4806" "gene8465" "gene5469" "gene3276" ...
    ##  $ set3: chr [1:498] "gene3770" "gene8844" "gene5095" "gene6692" ...
    ##  $ set4: chr [1:497] "gene5624" "gene587" "gene2867" "gene1795" ...
    ##  $ set5: chr [1:496] "gene2255" "gene6859" "gene1833" "gene3797" ...
    ##  $ set6: chr [1:495] "gene6965" "gene941" "gene8526" "gene3768" ...

### Runtime and Results

This shows the runtime of `hpgsea` on an AMD Ryzen 5 7600X (Zen 4) CPU
with its clock speed fixed at 4.7 GHz. The default of 1 million
permutations were used to calculate P-values and normalized enrichment
scores (NES).

``` r
library(hpgsea)

# Runtime (in seconds)
set.seed(0L)
system.time({
  res <- hpgsea(
    stats = stats,
    gene_sets = gene_sets,
    alpha = 1,
    nperm = 1e6L,
    min_size = min_size,
    max_size = max_size,
    nthreads = 1L,
    directional = FALSE
  )
})
```

    ##    user  system elapsed 
    ##   3.228   0.003   3.159

``` r
str(res)
```

    ## 'data.frame':    20000 obs. of  8 variables:
    ##  $ set         : chr  "set15224" "set14650" "set9014" "set7155" ...
    ##  $ set_size    : int  157 235 415 290 455 439 62 389 280 151 ...
    ##  $ ES          : num  -1681 -1288 -952 -1116 -872 ...
    ##  $ NES         : num  -5.09 -4.79 -4.72 -4.62 -4.54 ...
    ##  $ n_same_sign : int  487295 484780 478775 482596 477565 521820 492061 520663 517285 512604 ...
    ##  $ n_as_extreme: int  19 68 82 112 132 163 165 200 203 206 ...
    ##  $ p_value     : num  0.000041 0.000142 0.000173 0.000234 0.000278 ...
    ##  $ adj_p_value : num  0.751 0.751 0.751 0.751 0.751 ...

### Session Information

``` r
print(sessionInfo(), locale = FALSE, tzone = FALSE)
```

    ## R version 4.6.2 (2026-10-29)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Linux Mint 22.3
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0  LAPACK version 3.12.0
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] hpgsea_0.1.0.9040
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] digest_0.6.39       dqrng_0.4.1         collapse_2.1.9     
    ##  [4] fastmap_1.2.0       xfun_0.60           BH_1.90.0-1        
    ##  [7] parallel_4.6.2      knitr_1.52          htmltools_0.5.9    
    ## [10] rmarkdown_2.31      cli_3.6.6           data.table_1.18.6.1
    ## [13] compiler_4.6.2      rstudioapi_0.19.0   tools_4.6.2        
    ## [16] evaluate_1.0.5      Rcpp_1.1.2          yaml_2.3.12        
    ## [19] otel_0.2.0          rlang_1.3.0

## References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-korotkevich-fast-2021" class="csl-entry">

Korotkevich, Gennady, Vladimir Sukhov, Nikolay Budin, Boris Shpak, Maxim
N. Artyomov, and Alexey Sergushichev. 2021. *Fast Gene Set Enrichment
Analysis*. bioRxiv. <https://doi.org/10.1101/060012>.

</div>

<div id="ref-krug-curated-2019" class="csl-entry">

Krug, Karsten, Philipp Mertins, Bin Zhang, et al. 2019. “A Curated
Resource for Phosphosite-Specific Signature Analysis.” *Molecular &
Cellular Proteomics* 18 (3): 576–93.
<https://doi.org/10.1074/mcp.TIR118.000943>.

</div>

<div id="ref-subramanian-gene-2005" class="csl-entry">

Subramanian, Aravind, Pablo Tamayo, Vamsi K. Mootha, et al. 2005. “Gene
Set Enrichment Analysis: A Knowledge-Based Approach for Interpreting
Genome-Wide Expression Profiles.” *Proceedings of the National Academy
of Sciences* 102 (43): 15545–50.
<https://doi.org/10.1073/pnas.0506580102>.

</div>

</div>
