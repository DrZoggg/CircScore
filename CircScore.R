# =============================================================================
# CircScore | Context-specific circadian transcriptomic scoring
# =============================================================================
# Standalone R implementation of expression-matched, background-adjusted scoring.
# Supply a study-defined gene set for the biological state and circadian question.
# See README.md and docs/method.md for input scales, assumptions and outputs.
#
# Parameters
#   expr       Gene-by-observation real-valued matrix, numeric data frame, or
#              Matrix::dgCMatrix. Unique gene and observation IDs are required.
#   gene_set   Study-defined gene IDs,
#              in the same species and identifier namespace as rownames(expr).
#   data_type  "bulk", "single_cell", or "microarray".
#   seed       Integer RNG seed (default: 123L).
#
# Returns
#   scores      Observation-level CircScore, S_random and S_set.
#   diagnostics Gene set coverage and scoring configuration.
#   bins        Expression-bin counts and background sampling counts.
#
# The scoring direction is S_random - S_set. The input dataset defines the
# abundance bins and gene-wise centering reference, so scores are dataset-relative.
# =============================================================================

calculate_circscore <- function(
    expr,
    gene_set,
    data_type = c("bulk", "single_cell", "microarray"),
    seed = 123L,
    ctb_genes = NULL
) {
  data_type <- match.arg(data_type)
  n_bins <- 100L
  n_rounds <- 1000L
  
  # At least six genes in the input set must match expression rows.
  min_matched_genes <- 6L
  valid_seed <- length(seed) == 1L && is.numeric(seed) && !is.complex(seed) &&
    is.finite(seed) && seed == floor(seed) &&
    seed >= 0L && seed <= .Machine$integer.max
  if (!valid_seed) {
    stop("seed must be a single integer between 0 and the maximum integer supported by R.", call. = FALSE)
  }
  seed <- as.integer(seed)

  # Validate matrix orientation, real-valued inputs, and unique identifiers.
  if (is.data.frame(expr)) {
    is_real_column <- vapply(
      expr, function(column) is.numeric(column) && !is.complex(column), logical(1)
    )
    if (!all(is_real_column)) {
      stop("Every column in the expression data frame must contain real-valued expression data.", call. = FALSE)
    }
    expr <- as.matrix(expr)
  }
  is_sparse <- inherits(expr, "dgCMatrix")
  is_dense <- is.matrix(expr) && is.numeric(expr) && !is.complex(expr)
  if (!is_dense && !is_sparse) {
    stop("expr must be a real-valued matrix, a numeric data frame, or a Matrix::dgCMatrix.", call. = FALSE)
  }
  if (is_sparse && !requireNamespace("Matrix", quietly = TRUE)) {
    stop("Sparse matrix input requires the Matrix package.", call. = FALSE)
  }
  if (nrow(expr) < 1L || ncol(expr) < 2L) {
    stop("The expression matrix must contain at least one gene and two samples or cells.", call. = FALSE)
  }

  gene_ids <- rownames(expr)
  observation_ids <- colnames(expr)
  if (is.null(gene_ids) || anyNA(gene_ids) ||
      any(!nzchar(trimws(gene_ids))) || anyDuplicated(gene_ids) > 0L) {
    stop("Expression matrix row names must be nonempty, unique gene IDs.", call. = FALSE)
  }
  if (is.null(observation_ids) || anyNA(observation_ids) ||
      any(!nzchar(trimws(observation_ids))) || anyDuplicated(observation_ids) > 0L) {
    stop("Expression matrix column names must be nonempty, unique sample or cell IDs.", call. = FALSE)
  }
  values <- if (is_sparse) expr@x else expr
  if (any(!is.finite(values))) {
    stop("The expression matrix contains NA, NaN, or infinite values. Check and resolve these values before scoring.", call. = FALSE)
  }

  # Accept the v1.0.0 named input for compatibility.
  if (missing(gene_set)) {
    gene_set <- ctb_genes
  } else if (!missing(ctb_genes)) {
    stop("Both gene_set and ctb_genes were supplied. Use a single gene set argument.", call. = FALSE)
  }
  if (!is.character(gene_set) || !length(gene_set) || anyNA(gene_set) ||
      any(!nzchar(trimws(gene_set)))) {
    stop("gene_set must be a nonempty character vector of gene IDs with no missing values.", call. = FALSE)
  }

  requested_genes <- unique(gene_set)
  is_set_gene <- gene_ids %in% requested_genes
  n_matched <- sum(is_set_gene)
  matched_genes <- gene_ids[is_set_gene]
  missing_genes <- setdiff(requested_genes, matched_genes)
  if (n_matched < min_matched_genes) {
    stop(sprintf(
      "Matched %d/%d gene set members. At least %d are required. Check the gene IDs, species, and expression matrix.",
      n_matched, length(requested_genes), min_matched_genes
    ), call. = FALSE)
  }

  # Step 1 calculates the binning abundance E_i for each gene from the normalized matrix M.
  # q identifies an observation, and N is the number of sample or cell columns being scored.
  # Bulk RNA-seq and microarray use E_i = sum(M_iq) / N on their supplied expression scales.
  # The single-cell branch uses E_i = log2(1 + sum(10 * (2^M_iq - 1)) / N).
  # Gene-wise centering uses the row means of the supplied expression matrix M.
  gene_means <- if (is_sparse) Matrix::rowMeans(expr) else rowMeans(expr)
  abundance <- gene_means
  if (data_type == "single_cell") {
    if (any(values < 0)) {
      stop("single_cell requires nonnegative log-normalized expression values.", call. = FALSE)
    }
    if (is_sparse) {
      linear_expr <- expr
      linear_expr@x <- 10 * (2^expr@x - 1)
      abundance <- log2(Matrix::rowMeans(linear_expr) + 1)
    } else {
      abundance <- log2(rowMeans(10 * (2^expr - 1)) + 1)
    }
  }
  if (any(!is.finite(abundance))) {
    stop("The calculated gene abundances contain non-finite values. Check the expression scale.", call. = FALSE)
  }

  # Preserve the caller's random number generator state for subsequent analysis.
  had_rng_state <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_rng_state <- if (had_rng_state) get(".Random.seed", envir = .GlobalEnv)
  old_rng_kind <- RNGkind()
  on.exit({
    suppressWarnings(do.call(RNGkind, as.list(old_rng_kind)))
    if (had_rng_state) {
      assign(".Random.seed", old_rng_state, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(list = ".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  # Step 2 bins genes by quantiles of E_i and counts matched set genes in each bin.
  # Merge repeated quantile boundaries so ties in abundance share a bin.
  boundaries <- unique(stats::quantile(
    abundance, probs = seq(0, 1, length.out = n_bins + 1L),
    names = FALSE, type = 7
  ))
  if (length(boundaries) == 1L) {
    bin_id <- rep.int(1L, nrow(expr))
  } else {
    bin_id <- cut(abundance, breaks = boundaries, labels = FALSE,
                  include.lowest = TRUE, right = FALSE)
  }
  bin_pool <- split(seq_len(nrow(expr)), bin_id)
  set_genes_per_bin <- vapply(bin_pool, function(indices) sum(is_set_gene[indices]), integer(1))

  # Draw as many genes as there are set matches in each bin, without replacement within a round.
  # Each round draws K genes, where K is the number of matched set genes. All genes in a bin are eligible.
  # Count each gene's selections over 1,000 rounds to compute S_random on centered values.
  set.seed(seed, kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  background_counts <- numeric(nrow(expr))
  for (bin_index in which(set_genes_per_bin > 0L)) {
    candidates <- bin_pool[[bin_index]]
    for (round_index in seq_len(n_rounds)) {
      drawn <- sample.int(length(candidates), size = set_genes_per_bin[bin_index],
                          replace = FALSE)
      selected <- candidates[drawn]
      background_counts[selected] <- background_counts[selected] + 1
    }
  }

  # Step 3 centers each gene across observations to obtain Z_iq = M_iq - mean_q(M_iq).
  # S_set is the mean of Z_iq over the K matched set genes.
  # S_random averages the centered expression of the K matched background genes across all 1,000 draws.
  # Weight the input matrix M by draw frequencies and subtract the weighted row means.
  # This gives the same result as weighting Z directly and preserves sparse storage.
  weights <- cbind(
    S_random = background_counts / (as.double(n_matched) * n_rounds),
    S_set = as.numeric(is_set_gene) / n_matched
  )
  score_uncentered <- if (is_sparse) {
    Matrix::crossprod(weights, expr)
  } else {
    crossprod(weights, expr)
  }
  centering_offset <- as.numeric(crossprod(weights, gene_means))
  s_random <- as.numeric(score_uncentered[1L, ]) - centering_offset[1L]
  s_set <- as.numeric(score_uncentered[2L, ]) - centering_offset[2L]

  # Step 4 subtracts S_set from S_random to obtain CircScore.
  # Scores follow the input column order and are keyed by observation_id.
  scores <- data.frame(
    observation_id = observation_ids,
    CircScore = s_random - s_set,
    S_random = s_random,
    S_set = s_set,
    stringsAsFactors = FALSE
  )
  diagnostics <- list(
    data_type = data_type,
    n_genes = nrow(expr),
    n_observations = ncol(expr),
    n_requested = length(requested_genes),
    n_matched = n_matched,
    match_fraction = n_matched / length(requested_genes),
    matched_genes = matched_genes,
    missing_genes = missing_genes,
    min_matched_genes = min_matched_genes,
    binning_method = "frequency",
    n_bins_requested = n_bins,
    n_bins_occupied = length(bin_pool),
    n_rounds = n_rounds,
    seed = seed
  )
  bins <- data.frame(
    bin = as.integer(names(bin_pool)),
    n_genes = unname(lengths(bin_pool)),
    n_set_genes = unname(set_genes_per_bin),
    n_background_draws = as.double(set_genes_per_bin) * n_rounds,
    row.names = NULL
  )

  # Preserve the v1.0.0 output names as aliases for existing callers.
  scores$S_CTB <- scores$S_set
  diagnostics$n_ctb_requested <- diagnostics$n_requested
  diagnostics$n_ctb_matched <- diagnostics$n_matched
  diagnostics$ctb_match_fraction <- diagnostics$match_fraction
  diagnostics$matched_ctb_genes <- diagnostics$matched_genes
  diagnostics$missing_ctb_genes <- diagnostics$missing_genes
  bins$n_ctb_genes <- bins$n_set_genes

  list(scores = scores, diagnostics = diagnostics, bins = bins)
}
