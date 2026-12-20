# CircScore method reference

[CircScore website](https://drgezhang.com/circscore/) · [Repository overview](../README.md) · [R implementation](../CircScore.R)

CircScore computes an abundance-matched expression contrast for a study-defined gene set. Select genes to investigate circadian disruption in the disease or biological state of interest, taking tissue, cell type and disease stage into account. The set can include downstream responses as well as genes with established circadian roles. The algorithm returns one score per sample or cell.

![The four scoring steps: estimate gene abundance, draw a matched background, center gene expression, and subtract the gene-set score from the background score](../assets/circscore-workflow.svg)

## Expression scale

Supply a preprocessed gene-by-observation expression matrix with unique, nonempty gene and observation identifiers and finite real-valued entries. Use a consistent normalization across the input observations and the same species and gene identifier namespace for the matrix and gene set. Include a broad gene universe so the bins have candidate background genes. There must be at least two observations and six matched genes from the supplied set.

| `data_type` | Input expression |
| --- | --- |
| `"bulk"` | Normalized gene-level RNA-seq expression on a consistent, documented scale. |
| `"microarray"` | Preprocessed and normalized gene-level microarray intensities. |
| `"single_cell"` | Nonnegative, log-normalized gene-level RNA-seq expression compatible with the base-2 abundance transformation below. |

If a single-cell matrix was generated as `log1p(x)` and the intended input is `log2(1 + x)` for the same underlying normalized values `x`, divide the matrix by `log(2)` before scoring. This conversion changes the supplied score scale as well as the values used to estimate abundance. The function checks nonnegativity in the single-cell branch. The caller must verify the log base and preprocessing. Supply normalized gene-level values in place of raw counts, z-scored residuals, or embeddings.

## Algorithm

Let $M_{iq}$ be the supplied value for gene $i$ in observation $q$, and let $N$ be the number of observations. CircScore deduplicates the supplied gene IDs and matches them to the expression matrix. The matched gene set $C$ has size $K$. Genes missing from the matrix are reported in the diagnostics.

### 1. Estimate per-gene abundance

```math
E_i = \begin{cases}
\displaystyle \frac{1}{N}\sum_{q=1}^{N} M_{iq}, & \text{bulk RNA-seq or microarray}, \\
\displaystyle \log_2\!\left(1+\frac{1}{N}\sum_{q=1}^{N} 10(2^{M_{iq}}-1)\right), & \text{single-cell RNA-seq}.
\end{cases}
```

The single-cell abundance formula applies the base-2 inverse transformation and a factor of 10 before averaging. This transformation is used only to create the abundance bins. Centering and scoring use the original supplied matrix $M$.

### 2. Draw an abundance-matched background

Compute 101 equally spaced quantile boundaries of $E_i$ with R's type-7 estimator and merge duplicates. Assign genes to up to 100 left-closed intervals, including the largest abundance in the final interval. If all abundances are identical, assign all genes to one bin.

For each bin $b$, let $K_b$ be the number of matched set members in that bin. In each of 1,000 rounds, draw $K_b$ genes uniformly without replacement from the entire bin, including members of the supplied set. The union across bins in round $r$ is the background set $B_r$ of size $K$. A gene can be drawn again in a later round. Bins without matched set members contribute no draws. The implementation iterates by occupied bin, then by round, using the specified seed (default `123L`) and the Mersenne-Twister, Inversion, and Rejection RNG settings. It restores the caller's RNG kind and state on exit.

### 3. Center and aggregate expression

Center each gene across all input observations by subtracting its mean on the supplied expression scale.

```math
\overline M_i = \frac{1}{N}\sum_{q=1}^{N}M_{iq}, \qquad Z_{iq} = M_{iq} - \overline M_i.
```

Average the centered values over the matched set members and over all background selections, respectively.

```math
S_{\mathrm{set},q} = \frac{1}{K}\sum_{i\in C} Z_{iq}, \qquad
S_{\mathrm{random},q} = \frac{1}{1000K}\sum_{r=1}^{1000}\sum_{i\in B_r} Z_{iq}.
```

The code tallies each gene's total number of background selections, $c_i$, and uses $c_i/(1000K)$ as its background weight. A matched member of the gene set receives a weight of $1/K$. All other genes receive a weight of zero in the gene-set term. The implementation computes weighted sums on $M$ and subtracts the corresponding weighted row means. This gives the centered-expression averages while preserving sparse storage for `Matrix::dgCMatrix` input.

### 4. Compute CircScore

```math
\mathrm{CircScore}_q = S_{\mathrm{random},q} - S_{\mathrm{set},q}.
```

The `scores` table follows the input column order and contains both component scores, the final CircScore, and the observation IDs. Use `diagnostics` to inspect gene-set coverage and scoring settings, and `bins` to inspect occupied bins and selection counts.

## Interpretation and reuse

- A positive CircScore means the mean centered expression of the gene set is lower than the matched background mean. A negative score means it is higher. The relationship between this direction and circadian disruption depends on the gene set and its biological validation. The score estimates a relative transcriptomic contrast. Circadian phase, amplitude, and clinical cutoffs require separate evidence.
- The mean score across the supplied observations is zero up to floating-point rounding, because every gene is centered across those observations. Score intended comparison groups together on a compatible normalized scale. Scoring each group separately centers each group around zero and can remove the difference of interest.
- The input observations define the centering reference and help determine the abundance bins. The gene universe, expression scale, ID mapping, and gene-set coverage also affect the result. Interpret comparisons across independently scored cohorts in light of these dependencies.
- A bin that contains only members of the supplied gene set gives the same genes to both terms in every round. If that happens in every bin with matched set members, the contrast collapses to zero up to rounding. Check `bins` for background availability and `diagnostics` for unmatched gene IDs.
- For single-cell analyses, account for donor or sample replication when drawing biological inferences from cell-level scores.
- Record the software revision, R version, platform branch, preprocessing, gene universe and order, gene-set definition and coverage, and seed so the analysis can be reproduced.
