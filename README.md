<p align="center">
  <a href="https://drgezhang.com/circscore/">
    <picture>
      <source media="(prefers-reduced-motion: reduce)" srcset="assets/circscore-banner.svg">
      <img src="assets/circscore-banner.gif" width="1280" alt="CircScore — Computational Chronobiology. Decode circadian-associated molecular perturbations.">
    </picture>
  </a>
</p>

<p align="center">
  <a href="https://drgezhang.com/circscore/"><strong>Project website</strong></a>
  · <a href="https://github.com/DrZoggg/CircScore/releases/latest">Download release</a>
  · <a href="#quick-start">Quick start</a>
  · <a href="docs/method.md">Method reference</a>
  · <a href="#citation">Citation</a>
  · <a href="https://drgezhang.com/">Ge Zhang</a>
</p>

## Overview

**CircScore** compares the expression of a study-defined gene set with an abundance-matched background. It returns one relative score per sample or cell in bulk RNA-seq, single-cell RNA-seq and microarray data.

Choose genes that address your question about circadian disruption in the disease or biological state of interest. Tissue, cell population and disease stage can inform the selection. Genes may reflect downstream responses, and prior evidence of rhythmic expression for each member is optional. The biological interpretation depends on the rationale for the set and the observations scored together.

<a href="https://drgezhang.com/circscore/"><img src="assets/circscore-orbit-atlas.webp" width="1280" alt="Four forms of the Circadian Molecular Orbit. An ordered rhythm bends under perturbation, resolves into an expression matrix, and gathers into the CircScore clock and wave."></a>

*Circadian Molecular Orbit* is generative artwork inspired by oscillation and transcriptomic structure. [Explore the interactive orbit](https://drgezhang.com/circscore/) · [Watch the 22-second recording](https://drzoggg.github.io/CircScore/media/circscore-orbit.webm) · [View the high-resolution artwork](https://drgezhang.com/circscore/media/orbit-poster.webp)

## Quick start

Download [CircScore.R](https://drgezhang.com/circscore/v1.1.0/CircScore.R) directly or get the [source ZIP](https://github.com/DrZoggg/CircScore/archive/refs/tags/v1.1.0.zip) and extract it. Open the directory containing CircScore.R in R. Use your own expression matrix and a text file with one selected gene ID per line. The function runs directly from [CircScore.R](CircScore.R). Sparse `dgCMatrix` input requires the `Matrix` package.

```r
source("CircScore.R")

gene_set <- readLines("my_gene_set.txt", encoding = "UTF-8")
expr <- read.csv("normalized_expression.csv", row.names = 1, check.names = FALSE)

result <- calculate_circscore(expr, gene_set, data_type = "bulk")
head(result$scores)
write.csv(result$scores, "CircScore_results.csv", row.names = FALSE)
```

### Input formats

| Platform | `data_type` | Expression input |
| --- | --- | --- |
| Bulk RNA-seq | `"bulk"` | Normalized gene-level expression on a consistent, documented scale |
| Single-cell RNA-seq | `"single_cell"` | Nonnegative, base-2 log-normalized gene-level expression compatible with the [abundance transform](docs/method.md#expression-scale) |
| Microarray | `"microarray"` | Preprocessed, normalized gene-level intensities |

Use the full set of eligible expressed genes so that the scoring function can construct a background. Rows are genes and columns are samples or cells. Use unique, nonempty row and column names, finite real values, and at least two observations. Gene IDs in the supplied set must use the same species and identifier namespace as the matrix, with at least six set members matched to matrix rows.

<details>
<summary>Single-cell and microarray examples</summary>

```r
expr_sc <- readRDS("single_cell_log_normalized_expression.rds")
sc_result <- calculate_circscore(expr_sc, gene_set, data_type = "single_cell")

expr_array <- read.csv("microarray_normalized_expression.csv",
                       row.names = 1, check.names = FALSE)
array_result <- calculate_circscore(expr_array, gene_set, data_type = "microarray")
```

For single-cell data, retain the normalized gene-by-cell matrix as a dense matrix or sparse `dgCMatrix`. Natural-log normalized values require checking the transformation before conversion. Raw counts, scaled residuals and low-dimensional embeddings are unsuitable inputs. The [expression-scale notes](docs/method.md#expression-scale) describe the exact transform.

</details>

## How CircScore works

<p align="center">
  <img src="assets/circscore-workflow.svg" width="880" alt="CircScore workflow showing abundance estimation, matched background sampling, gene-wise centering, and the background-minus-set score">
</p>

1. **Estimate gene abundance.** Use the row mean for bulk RNA-seq and microarrays. For single-cell inputs, apply the [base-2 abundance transform](docs/method.md#expression-scale) before binning.
2. **Match the background.** Divide genes into up to 100 quantile-based abundance bins. In each of 1,000 rounds, draw as many genes from each bin as it contains matched set members, without replacement within a round. The candidate pool includes every gene in that bin, including members of the supplied set.
3. **Center each gene.** Subtract its mean across the supplied observations on the original input scale.
4. **Compute the score.** Subtract the mean centered expression of the gene set from the mean centered background across the draws. The implementation uses draw frequencies to compute this mean while retaining sparse matrix storage.

```math
\mathrm{CircScore}_q = S_{\mathrm{random},q} - S_{\mathrm{set},q}
```

A positive score means the mean centered expression of the gene set is below its matched background in observation $q$. A negative score means it is above. The [method reference](docs/method.md) gives the equations, binning details and edge cases.

## Function interface

```r
calculate_circscore(
  expr,
  gene_set,
  data_type = c("bulk", "single_cell", "microarray"),
  seed = 123L
)
```

Pass a real-valued matrix, numeric data frame, or `Matrix::dgCMatrix` as `expr` and a character vector of gene IDs as `gene_set`. The platform defaults to `"bulk"`. The default seed is `123L`. The implementation fixes the requested bin count at 100, background rounds at 1,000 and minimum number of matched genes at six.

| Returned object | Contents |
| --- | --- |
| `scores` | One row per input observation, in input order, with `observation_id`, `CircScore`, `S_random` and `S_set` |
| `diagnostics` | Input dimensions, matched set members and missing IDs, match fraction, binning settings and seed |
| `bins` | Per-bin counts of genes, matched set members and total background selections |

Earlier scripts can still use the v1.0.0 argument and return-field names.

Review `result$diagnostics$match_fraction` and `result$diagnostics$missing_genes` before interpreting scores.

## Interpretation

The supplied cohort determines both the abundance bins and the centering reference. Score intended comparison groups together on a compatible normalized scale. Centering groups in separate runs can remove the between-group shift of interest.

Interpret the sign and magnitude in the context of the chosen gene set and cohort. Links to disease severity or circadian disruption require independent evidence for that context. CircScore does not estimate circadian phase or amplitude, establish causality, or provide an absolute or clinically validated disruption threshold.

## Citation

When citing the software, use the version or commit you ran.

> *CircScore* (v1.1.0) [Computer software]. GitHub. [Versioned release](https://github.com/DrZoggg/CircScore/releases/tag/v1.1.0)
