#' Simulate a Screen Shaped Like a Real Screen
#'
#' Runs [sim_crispr()] and [seq_add()] for the design of an existing screen: the same guides, starting
#' abundances, sample groups and read depth per sample. Use it to simulate data that can be compared sample
#' by sample with a pilot or published screen. Settings that describe the biology and the noise
#' (`baseline_gr`, `trt_eff_mu`, `sg_eff_dist`, `distbDNA_mu`, `noise_SD`, ...) go to [sim_crispr()] through `...`.
#' Set the random seed before calling.
#'
#' @param counts Matrix of read counts of the real screen, guides in rows and samples in columns. Rows must be
#'   ordered non-targeting guides, safe-harbor guides, then targeting guides, because [sim_crispr()] assigns
#'   effects by row position.
#' @param groups Named list giving the columns of `counts` of each sample group, with names from `"T0"` (starting
#'   samples), `"ctrl"`, `"ctrl_trt"`, `"ko"` and `"ko_trt"`; empty groups are dropped. At least one condition
#'   besides `"T0"` is needed. The simulated samples keep the names and the order T0, ctrl, ctrl_trt, ko, ko_trt.
#' @param n_ntgt,n_sfhb Number of non-targeting and safe-harbor guides (the first rows of `counts`).
#' @param days Days of growth from the start to the final samples.
#' @param initial Starting abundance of every guide. Default is the row mean of the `"T0"` columns.
#' @param pcr_sd,sf_sd PCR efficiency variation and pipetting error, as in [seq_add()].
#' @param depths Optional read depth for each simulated sample, in the order of the simulated samples. Default is
#'   the column sums of `counts`, so every simulated sample matches the depth of the real one.
#' @param quiet If `TRUE` (default), suppress the messages of [sim_crispr()] and [seq_add()].
#' @param ... Further arguments of [sim_crispr()]. `conditions`, `reps`, `sample_names`, `n_total`,
#'   `initial_dist` and `initial_count` are set from the design and cannot be given; `min_initial_count` defaults to 0.
#'
#' @return A list with the simulated read counts (`counts`, with the row names of `counts` and the sample names),
#'   the true effects of each guide (`true_effects`) and the sample table (`sample_info`).
#' @export
sim_crispr_from_design <- function(counts, groups, n_ntgt, n_sfhb, days, initial = NULL,
                                   pcr_sd = 0.02, sf_sd = 0.03, depths = NULL, quiet = TRUE, ...) {
  counts <- as.matrix(counts)
  order_of_groups <- c("T0", "ctrl", "ctrl_trt", "ko", "ko_trt")

  if (!is.list(groups) || is.null(names(groups)) || !all(names(groups) %in% order_of_groups)) {
    stop("'groups' must be a named list with names from: ", paste(order_of_groups, collapse = ", "), ".")
  }
  groups <- groups[lengths(groups) > 0L]
  groups <- groups[order_of_groups[order_of_groups %in% names(groups)]]
  conditions <- setdiff(names(groups), "T0")
  if (length(conditions) == 0L) stop("'groups' needs at least one condition besides T0.")

  samples <- unlist(groups, use.names = FALSE)
  if (anyDuplicated(samples) > 0L || !all(samples %in% colnames(counts))) {
    stop("'groups' must name distinct columns of 'counts'.")
  }

  if (is.null(initial)) {
    if (is.null(groups[["T0"]])) stop("'initial' is needed when 'groups' has no T0 samples.")
    initial <- rowMeans(counts[, groups[["T0"]], drop = FALSE])
  }

  args <- list(...)
  reserved <- c("conditions", "reps", "sample_names", "n_total", "initial_dist", "initial_count")
  if (any(names(args) %in% reserved)) {
    stop("These arguments are set from the design and cannot be given: ",
         paste(intersect(names(args), reserved), collapse = ", "), ".")
  }
  if (identical(args[["method"]], "both")) stop("method = \"both\" is not supported here; use \"exp\" or \"logit\".")
  if (!"min_initial_count" %in% names(args)) args$min_initial_count <- 0

  design <- list(
    days = days, n_total = nrow(counts), n_ntgt = n_ntgt, n_sfhb = n_sfhb,
    initial_dist = "customize", initial_count = initial,
    conditions = conditions,
    reps = c(T0 = length(groups[["T0"]]), vapply(groups[conditions], length, integer(1))),
    sample_names = samples)

  run <- function() {
    sim <- do.call(sim_crispr, c(design, args))
    reads <- as.matrix(seq_add(
      sim$sim_full, pcr_sd = pcr_sd, sf_sd = sf_sd,
      depths = if (is.null(depths)) colSums(counts[, samples, drop = FALSE]) else depths))
    rownames(reads) <- rownames(counts)
    list(counts = reads, true_effects = sim$true_eff_t, sample_info = sim$sample_info)
  }
  if (quiet) suppressMessages(run()) else run()
}
