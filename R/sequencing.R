#' Simulate Amplification and Sequencing Process
#'
#' This function simulates the sequencing output by applying amplification and sequencing steps to sgRNA count data.
#' It models variability introduced by PCR amplification, library pooling, and sequencing depth.
#'
#' @param wide_data A data frame of sgRNA counts before amplification, typically from a prior simulation step.
#' @param rounds Number of PCR amplification rounds to simulate. Default is 5.
#' @param totalDepth Total sequencing depth to distribute across all samples pooled together. Default is \code{1e9}. Ignored when \code{depths} is given.
#' @param cm_mu Mean of the capture efficiency \eqn{\mu_{\text{cm}}} used in generating \eqn{\mu_{\text{PCR}}}.
#' @param cm_sd Standard deviation \eqn{\sigma_{\text{cm}}} of the capture efficiency.
#' @param pcr_sd Standard deviation of independent sample-level PCR efficiency variation for each guide.
#' @param sf_sd Standard deviation of the log-scale pipetting error in each library's pooled molecule count.
#' @param depths Optional vector with one read depth per column of \code{wide_data}, for matching the depths of real samples. If \code{NULL} (default), \code{totalDepth} reads are shared by the pooled samples.
#'
#' @return A data frame of simulated read counts after amplification, pooling, and sequencing.
#' @export
#'

seq_add <- function(wide_data, rounds=5, totalDepth = 1e9,
                    cm_mu=0.99, cm_sd=0.01,
                    pcr_sd=0.02, sf_sd=0.03, depths = NULL) {

  message("Starting the amplification step.\n")
  afteramp <- amplifyStep(wide_data, rounds=rounds,
                          cm_mu=cm_mu, cm_sd=cm_sd,
                          pcr_sd=pcr_sd)

  message("Amplification completed. Proceeding to sequencing.\n")
  combined_data <- as.data.frame(sequenceStep(amp_frags=afteramp$amp_frags, totalDepth = totalDepth, sf_sd=sf_sd,
                                              depths = depths))

  message("Sequencing completed.")

  return(combined_data)
}


#' Simulate PCR Amplification of sgRNA Fragments
#'
#' This function simulates the PCR amplification process applied to sgRNAs during sequencing library preparation.
#'
#' @param capturedMolecules A data frame or matrix of initial sgRNA molecule counts before amplification.
#' @param rounds Number of PCR amplification rounds to simulate. Default is 5.
#' @param cm_mu Mean of the capture efficiency \eqn{\mu_{\text{cm}}} used in generating \eqn{\mu_{\text{PCR}}}.
#' @param cm_sd Standard deviation \eqn{\sigma_{\text{cm}}} of the capture efficiency.
#' @param pcr_sd Standard deviation \eqn{\sigma_{\text{PCR}}} used in the diagonal covariance matrix \eqn{\Sigma_{\text{PCR}}}.
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{amp_frags}}{A matrix of PCR-amplified fragment counts for each sgRNA and sample.}
#' }
#' @importFrom stats rnorm
#'
amplifyStep <- function(capturedMolecules, rounds,
                        cm_mu=0.99, cm_sd=0.01,
                        pcr_sd=0.02){

  X <- as.matrix(capturedMolecules)

  # Draw independent guide/sample efficiencies without a dense covariance matrix.
  n_guides <- nrow(X)
  n_samples <- ncol(X)
  mu <- stats::rnorm(n_guides, cm_mu, cm_sd)
  efficiencyPCR_mat <- matrix(NA_real_, nrow = n_guides, ncol = n_samples,
                              dimnames = dimnames(X))
  for (sample_index in seq_len(n_samples)) {
    efficiencyPCR_mat[, sample_index] <- stats::rnorm(n_guides, mean = mu, sd = pcr_sd)
  }

  efficiencyPCR_mat <- pmin(efficiencyPCR_mat, 1 - 1e-7)


  amp_mat <- (1 + efficiencyPCR_mat)^rounds


  A <- X*amp_mat
  A <- round(A, digits = 0)

  return(list(amp_frags=A))
}


#' Simulate Sequencing from Amplified Fragments
#'
#' This function simulates the sequencing output from PCR-amplified sgRNA fragments.
#' After amplification, sequencing introduces additional variability due to technical noise.
#'
#' @param amp_frags A matrix or data frame of PCR-amplified fragment counts for each sgRNA (e.g., the output from \code{amplifyStep}).
#' @param totalDepth Total sequencing depth to allocate across all samples pooled together. Ignored when \code{depths} is given.
#' @param sf_sd Standard deviation of the log-scale pipetting error in each library's pooled molecule count.
#' @param depths Optional vector with one read depth per column of \code{amp_frags}; each sample is then sequenced to its own depth instead of sharing \code{totalDepth}.
#'
#' @return A data frame of simulated read counts for each sgRNA after sequencing, incorporating stochastic sampling noise.
#' @importFrom stats rnorm rmultinom
#' @importFrom utils setTxtProgressBar txtProgressBar
#'
sequenceStep <- function(amp_frags, totalDepth, sf_sd=0.03, depths = NULL) {

  if (!is.null(depths) &&
      (length(depths) != ncol(amp_frags) || anyNA(depths) || any(depths < 0) ||
       any(depths >= .Machine$integer.max))) {
    stop("'depths' must give one non-negative read depth below 2^31 for each sample.")
  }

  geneProbs_all <- sweep(amp_frags, MARGIN=2, colSums(amp_frags), `/`)
  # Equimolar pooling: every library contributes the same target number of molecules, set by a
  # common target and not by the smallest library; the lognormal factor is pipetting error.
  totalM <- colSums(amp_frags)
  inputRange <- stats::median(totalM) * exp(stats::rnorm(length(totalM), 0, sd = sf_sd))

  if (any(inputRange >= .Machine$integer.max)) { # largest value in R, just rescaling.
    SCALEALL <- max(inputRange) / .Machine$integer.max
    inputRange <- inputRange/SCALEALL
  }

  afterEq <- matrix(
    0L,
    nrow = nrow(geneProbs_all),
    ncol = ncol(geneProbs_all),
    dimnames = dimnames(geneProbs_all)
  )
  for (ind in seq_len(ncol(geneProbs_all))) {
    afterEq[, ind] <- stats::rmultinom(
      n = 1,
      size = inputRange[ind],
      prob = geneProbs_all[, ind]
    )
  }

  if (!is.null(depths)) {  # each sample is sequenced to its own depth
    reads <- matrix(0L, nrow = nrow(afterEq), ncol = ncol(afterEq), dimnames = dimnames(afterEq))
    for (ind in seq_len(ncol(afterEq))) {
      reads[, ind] <- stats::rmultinom(n = 1, size = round(depths[ind]),
                                       prob = afterEq[, ind])
    }
    return(reads)
  }

  # mix all the samples, give unique gene_sample names
  Probs_all <- afterEq/sum(afterEq)

  # begin sequencing
  if(totalDepth >= 1e9) {
    pb <- utils::txtProgressBar(min = 0, max = totalDepth %/% 1e9, style = 3) ; i=1 # add progressive bar
  }
  splitdepth <- totalDepth
  sum_mycrispr <- matrix(
    0,
    nrow = nrow(Probs_all),
    ncol = ncol(Probs_all)
  )
  while (splitdepth %/% 1e9 > 0) {
    utils::setTxtProgressBar(pb, i); i=i+1 # add progressive bar
    mycrispr_vec <- stats::rmultinom(n=1, size=1e9, prob=as.vector(Probs_all))
    mycrispr <- matrix(mycrispr_vec, nrow = nrow(Probs_all), byrow = F)

    sum_mycrispr <- sum_mycrispr+mycrispr
    splitdepth <- splitdepth - 1e9
  }
  mycrispr_vec <- stats::rmultinom(n=1, size=splitdepth, prob=as.vector(Probs_all))
  mycrispr <- matrix(mycrispr_vec, nrow = nrow(Probs_all), byrow = F)

  sum_mycrispr <- sum_mycrispr+mycrispr

  colnames(sum_mycrispr) <- colnames(amp_frags)
  rownames(sum_mycrispr) <- rownames(amp_frags)
  return(sum_mycrispr)
}
