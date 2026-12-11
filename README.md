<p align="center">
  <img src="assets/circscore-banner.svg" width="880" alt="CircScore — Context-specific circadian transcriptomic scoring">
</p>

<p align="center">
  <a href="https://github.com/DrZoggg/CircScore/releases/latest"><strong>Download release</strong></a>
  · <a href="#quick-start">Quick start</a>
  · <a href="docs/method.md">Method reference</a>
  · <a href="#citation">Citation</a>
</p>

## Overview

**CircScore** scores an investigator-defined, circadian-associated critical transition biomarker (CTB) signature in normalized transcriptomic data. It returns one score per sample or cell by comparing the signature’s centered expression with an abundance-matched background.

Choose the signature for your disease, tissue, cell population, disease stage, or biological state. The same standalone R function supports bulk RNA-seq, single-cell RNA-seq and microarray expression. Scores are relative to the observations supplied in each run.

## Quick start

Download the [source ZIP](https://github.com/DrZoggg/CircScore/archive/refs/tags/v1.0.0.zip) and open the extracted directory in R. Use your own expression matrix and a text file with one signature gene ID per line. The function runs directly from [CircScore.R](CircScore.R). Sparse `dgCMatrix` input requires the `Matrix` package.

```r
source("CircScore.R")

ctb_genes <- readLines("my_ctb_signature.txt", encoding = "UTF-8")
expr <- read.csv("normalized_expression.csv", row.names = 1, check.names = FALSE)

result <- calculate_circscore(expr, ctb_genes, data_type = "bulk")
head(result$scores)
write.csv(result$scores, "CircScore_results.csv", row.names = FALSE)
```

### Input formats

| Platform | `data_type` | Expression input |
| --- | --- | --- |
| Bulk RNA-seq | `"bulk"` | Normalized gene-level expression on a consistent, documented scale |
| Single-cell RNA-seq | `"single_cell"` | Nonnegative, base-2 log-normalized gene-level expression compatible with the [abundance transform](docs/method.md#expression-scale) |
| Microarray | `"microarray"` | Preprocessed, normalized gene-level intensities |

Use the full set of eligible expressed genes so that the scoring function can construct a background. Rows are genes and columns are samples or cells. Use unique, nonempty row and column names, finite real values, and at least two observations. Signature IDs must use the same species and identifier namespace as the matrix, with at least six signature genes matched to matrix rows.

<details>
<summary>Single-cell and microarray examples</summary>

```r
expr_sc <- readRDS("single_cell_log_normalized_expression.rds")
sc_result <- calculate_circscore(expr_sc, ctb_genes, data_type = "single_cell")

expr_array <- read.csv("microarray_normalized_expression.csv",
                       row.names = 1, check.names = FALSE)
array_result <- calculate_circscore(expr_array, ctb_genes, data_type = "microarray")
```

For single-cell data, retain the normalized gene-by-cell matrix as a dense matrix or sparse `dgCMatrix`. Natural-log normalized values require checking the transformation before conversion. Raw counts, scaled residuals and low-dimensional embeddings are unsuitable inputs. The [expression-scale notes](docs/method.md#expression-scale) describe the exact transform.

</details>

## How CircScore works

<p align="center">
  <img src="assets/circscore-workflow.svg" width="880" alt="CircScore workflow showing abundance estimation, matched background sampling, gene-wise centering, and the background-minus-signature score">
</p>

1. **Estimate gene abundance.** Use the row mean for bulk RNA-seq and microarrays. For single-cell inputs, apply the [base-2 abundance transform](docs/method.md#expression-scale) before binning.
2. **Match the background.** Divide genes into up to 100 quantile-based abundance bins. In each of 1,000 rounds, draw the number of signature matches in each occupied signature bin, without replacement within a round. The candidate pool includes every gene in that bin, including signature genes.
3. **Center each gene.** Subtract its mean across the supplied observations on the original input scale.
4. **Compute the score.** Subtract mean centered signature expression from the mean centered background across the draws. The implementation uses draw frequencies to compute this mean while retaining sparse matrix storage.

```math
\mathrm{CircScore}_q = S_{\mathrm{random},q} - S_{\mathrm{CTB},q}
```

A positive score means centered signature expression is below its matched background in observation $q$. A negative score means it is above. The [method reference](docs/method.md) gives the equations, binning details and edge cases.

## Function interface

```r
calculate_circscore(
  expr,
  ctb_genes,
  data_type = c("bulk", "single_cell", "microarray"),
  seed = 123L
)
```

Pass a real-valued matrix, numeric data frame, or `Matrix::dgCMatrix` as `expr` and a character vector of gene IDs as `ctb_genes`. The platform defaults to `"bulk"`. The default seed is `123L`. The implementation fixes the requested bin count at 100, background rounds at 1,000 and minimum signature matches at six.

| Returned object | Contents |
| --- | --- |
| `scores` | One row per input observation, in input order, with `observation_id`, `CircScore`, `S_random` and `S_CTB` |
| `diagnostics` | Input dimensions, signature matches and missing IDs, match fraction, binning settings and seed |
| `bins` | Per-bin counts of genes, signature matches and total background selections |

Review `result$diagnostics$ctb_match_fraction` and `result$diagnostics$missing_ctb_genes` before interpreting scores.

## Interpretation

The supplied cohort determines both the abundance bins and the centering reference. Score intended comparison groups together on a compatible normalized scale. Centering groups in separate runs can remove the between-group shift of interest.

Interpret the sign and magnitude in the context of the chosen signature and cohort. Links to disease severity or circadian disruption require independent evidence for that context. CircScore does not estimate circadian phase or amplitude, establish causality, or provide an absolute or clinically validated disruption threshold.

## Citation

When citing the software, use the version or commit you ran. A citation for the first release is

> *CircScore* (v1.0.0) [Computer software]. GitHub. [Versioned release](https://github.com/DrZoggg/CircScore/releases/tag/v1.0.0)

CircScore adapts the expression-matched program-scoring strategy described by Jerby-Arnon L, Shah P, Cuoco MS, et al. A Cancer Cell Program Promotes T Cell Exclusion and Resistance to Checkpoint Blockade. *Cell*. 2018, 175(4), 984–997.e24. [doi:10.1016/j.cell.2018.09.006](https://doi.org/10.1016/j.cell.2018.09.006)
