#' Normalize Counts with Control-Guide Size Factors
#'
#' Divides the counts by DESeq2 size factors (`type = "poscounts"`) that are estimated from a set of
#' control guides over the compared columns only. With the default `controls` every guide sets the size
#' factors (global normalization); pass the rows of the non-targeting or the safe-harbor guides to
#' normalize to those instead. `normalized_lfc()` is the log2 ratio of the mean normalized counts of
#' two sample groups with a pseudocount of 1; no model is fit.
#'
#' @param counts Matrix of read counts with guides in rows and samples in columns.
#' @param columns Columns (names or indices) to normalize. The size factors are estimated over these only.
#' @param controls Rows (indices, names or a logical vector) of the guides that set the size factors.
#'   Default is every guide.
#' @param from,to Columns of the reference and the compared sample group.
#'
#' @return `normalized_counts()` returns the normalized count matrix of `columns`, or `NULL` when a size
#'   factor is undefined because a sample has no positive count among the control guides.
#'   `normalized_lfc()` returns one log2 fold change per guide, `NA` when the normalization is undefined.
#'
#' @details Needs the DESeq2 package.
#' @export
normalized_counts <- function(counts, columns = colnames(counts), controls = seq_len(nrow(counts))) {
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("normalized_counts() needs the DESeq2 package.")
  }
  counts <- round(counts[, columns, drop = FALSE])
  storage.mode(counts) <- "integer"
  if (length(controls) == 0 || !all(colSums(counts[controls, , drop = FALSE] > 0) > 0)) return(NULL)
  col_data <- data.frame(row.names = colnames(counts), group = factor(rep("all", ncol(counts))))
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, col_data, design = ~ 1)
  dds <- DESeq2::estimateSizeFactors(dds, controlGenes = controls, type = "poscounts")
  sweep(counts, 2, DESeq2::sizeFactors(dds), "/")
}

#' @rdname normalized_counts
#' @export
normalized_lfc <- function(counts, from, to, controls = seq_len(nrow(counts))) {
  normalized <- normalized_counts(counts, c(from, to), controls)
  if (is.null(normalized)) return(rep(NA_real_, nrow(counts)))
  log2((rowMeans(normalized[, to, drop = FALSE]) + 1) / (rowMeans(normalized[, from, drop = FALSE]) + 1))
}
