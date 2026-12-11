# CircScore method reference

[Repository overview](../README.md) · [R implementation](../CircScore.R)

CircScore computes an abundance-matched expression contrast for an investigator-defined circadian-associated critical transition biomarker (CTB) signature. Choose the signature for the disease or biological state, tissue or cell type, disease stage, and question under study. The algorithm takes that signature as input and returns one score per sample or cell.

![The four scoring steps: estimate gene abundance, draw a matched background, center gene expression, and subtract the CTB score from the background score](../assets/circscore-workflow.svg)

## Expression scale

Supply a preprocessed gene-by-observation expression matrix with unique, nonempty gene and observation identifiers and finite real-valued entries. Use a consistent normalization across the input observations and the same species and gene identifier namespace for the matrix and signature. Include a broad gene universe so the bins have candidate background genes. There must be at least two observations and six matched signature genes.

| `data_type` | Input expression |
| --- | --- |
| `"bulk"` | Normalized gene-level RNA-seq expression on a consistent, documented scale. |
| `"microarray"` | Preprocessed and normalized gene-level microarray intensities. |
| `"single_cell"` | Nonnegative, log-normalized gene-level RNA-seq expression compatible with the base-2 abundance transformation below. |

If a single-cell matrix was generated as `log1p(x)` and the intended input is `log2(1 + x)` for the same underlying normalized values `x`, divide the matrix by `log(2)` before scoring. This conversion changes the supplied score scale as well as the values used to estimate abundance. The function checks nonnegativity in the single-cell branch. The caller must verify the log base and preprocessing. Supply normalized gene-level values in place of raw counts, z-scored residuals, or embeddings.

## Algorithm

Let $M_{iq}$ be the supplied value for gene $i$ in observation $q$, and let $N$ be the number of observations. CircScore deduplicates the supplied signature IDs and matches them to the expression matrix. The matched gene set $C$ has size $K$. Genes missing from the matrix are reported in the diagnostics.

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

For each bin $b$, let $K_b$ be the number of matched CTB genes in that bin. In each of 1,000 rounds, draw $K_b$ genes uniformly without replacement from the entire bin, including its CTB genes. The union across bins in round $r$ is the background set $B_r$ of size $K$. A gene can be drawn again in a later round. Bins without CTB matches contribute no draws. The implementation iterates by occupied bin, then by round, using the specified seed (default `123L`) and the Mersenne-Twister, Inversion, and Rejection RNG settings. It restores the caller's RNG kind and state on exit.

### 3. Center and aggregate expression

Center each gene across all input observations by subtracting its mean on the supplied expression scale.

```math
\overline M_i = \frac{1}{N}\sum_{q=1}^{N}M_{iq}, \qquad Z_{iq} = M_{iq} - \overline M_i.
```

Average the centered values over the matched CTB genes and over all background selections, respectively.

```math
S_{\mathrm{CTB},q} = \frac{1}{K}\sum_{i\in C} Z_{iq}, \qquad
S_{\mathrm{random},q} = \frac{1}{1000K}\sum_{r=1}^{1000}\sum_{i\in B_r} Z_{iq}.
```

The code tallies each gene's total number of background selections, $c_i$, and uses $c_i/(1000K)$ as its background weight. A matched CTB gene receives a signature weight of $1/K$. All other genes receive a signature weight of zero. The implementation computes weighted sums on $M$ and subtracts the corresponding weighted row means. This gives the centered-expression averages while preserving sparse storage for `Matrix::dgCMatrix` input.

### 4. Compute CircScore

```math
\mathrm{CircScore}_q = S_{\mathrm{random},q} - S_{\mathrm{CTB},q}.
```

The `scores` table follows the input column order and contains both component scores, the final CircScore, and the observation IDs. Use `diagnostics` to inspect signature coverage and scoring settings, and `bins` to inspect occupied bins and selection counts.

## Interpretation and reuse

- A positive CircScore means the mean centered CTB expression is lower than the matched background mean. A negative score means it is higher. The relationship between this direction and circadian disruption depends on the signature and its biological validation. The score estimates a relative transcriptomic contrast. Circadian phase, amplitude, and clinical cutoffs require separate evidence.
- The mean score across the supplied observations is zero up to floating-point rounding, because every gene is centered across those observations. Score intended comparison groups together on a compatible normalized scale. Scoring each group separately centers each group around zero and can remove the difference of interest.
- The input observations define the centering reference and help determine the abundance bins. The gene universe, expression scale, ID mapping, and signature coverage also affect the result. Interpret comparisons across independently scored cohorts in light of these dependencies.
- A bin that contains only CTB genes gives the same genes to both terms in every round. If that happens in every signature-bearing bin, the contrast collapses to zero up to rounding. Check `bins` for background availability and `diagnostics` for missing signature genes.
- For single-cell analyses, account for donor or sample replication when drawing biological inferences from cell-level scores.
- Record the software revision, R version, platform branch, preprocessing, gene universe and order, signature definition and coverage, and seed so the analysis can be reproduced.

## Methodological antecedent

The expression-matched background strategy follows the approach described in the *Gene sets overall expression* section of Jerby-Arnon L, Shah P, Cuoco MS, et al. *A Cancer Cell Program Promotes T Cell Exclusion and Resistance to Checkpoint Blockade*. Cell. 2018;175(4):984–997.e24. [doi:10.1016/j.cell.2018.09.006](https://doi.org/10.1016/j.cell.2018.09.006).
