#' Generate Independent Random Noise for Each sgRNA
#'
#' This function simulates sgRNA-specific noise by drawing independent values from a normal distribution with mean 0
#' and specified standard deviation.
#'
#' @param sd Standard deviation of the noise.
#' @param n_total Total number of sgRNAs to generate noise for.
#'
#' @return A numeric vector of length `n_total`, each element independently drawn from a normal distribution.
#' @importFrom stats rnorm
#' @keywords internal
#'
sim_noise <- function(sd=0.5, n_total){
  return(stats::rnorm(n_total, mean = 0, sd))
}

# Replicates per sample group: a single number applies to T0 and every requested condition; a named
# vector (names from "T0" and the conditions) sets them separately, and T0 may be 0.
.resolve_reps <- function(reps, conditions) {
  groups <- c("T0", conditions)
  if (is.null(names(reps))) {
    if (length(reps) != 1L || !is.finite(reps) || reps < 1) {
      stop("'reps' must be a single positive integer or a named vector with one entry per sample group.")
    }
    reps <- stats::setNames(rep(reps, length(groups)), groups)
  } else {
    if (anyDuplicated(names(reps)) > 0L || !all(groups %in% names(reps))) {
      stop(sprintf("A named 'reps' needs an entry for each of: %s.", paste(groups, collapse = ", ")))
    }
    reps <- reps[groups]
  }
  minimum <- c(0, rep(1, length(conditions)))
  if (any(!is.finite(reps)) || any(reps != round(reps)) || any(reps < minimum)) {
    stop("'reps' must be whole numbers: at least 1 for each condition and at least 0 for T0.")
  }
  reps
}

#' Simulate Pooled CRISPR Screen Data
#'
#' This function generates synthetic data for pooled CRISPR screening experiments under various experimental conditions.
#' It simulates counts by modeling sgRNA knockout effects, treatment effects, interaction effects, sequencing noise,
#' and disturbances such as DNA damage responses. The function supports both exponential and logistic cell growth models.
#'
#' @param method Growth model used to simulate cell population. Options are `"logit"`, `"exp"`, or `"both"`. Default is `"exp"`. `"logit"` uses the logistic growth formula, modeling saturation effects as cell populations approach a carrying capacity. `"exp"` uses exponential growth, assuming unlimited resources and constant growth rate. `"both"` generates output under both logistic and exponential growth models for comparison.
#' @param samples Experimental design for sample generation. Options are `"independent"` or `"matched"`. Default is `"independent"`. `"independent"` means the control and treatment samples are generated independently. `"matched"` means the control and treatment samples are paired, simulating repeated measurements or shared sample origin.
#' @param L Carrying capacity used in the logistic growth model.
#' @param baseline_gr Baseline cell growth rate. This is the intrinsic growth rate before any perturbation effects (e.g., knockout or treatment) are applied.
#'
#' @param trt_eff_mu Mean of the treatment effect. If `NULL`, there is no treatment effect (all zeros).
#' @param trt_eff_sd Standard deviation of the treatment effect.
#'
#' @param sg_eff_prop1 Proportion of sgRNAs with negative knockout effects.
#' @param sg_eff_mu1 Mean knockout effect for sgRNAs with negative effects. If `NULL`, there is no knockout effect (all zeros) and `sg_eff_prop1` and `sg_eff_mu2` are ignored.
#' @param sg_eff_mu2 Mean knockout effect for sgRNAs with positive effects. If not provided, defaults to -1*`sg_eff_mu1`.
#' @param sg_eff_prop0 Proportion of targeting sgRNAs with no knockout effect at all. The effects are drawn first and then zeroed for this share of guides, so values near 1 make knockout effects sparse, with a mix of negative and positive effects set by `sg_eff_prop1`. Default is 0 (every targeting sgRNA has an effect).
#'
#' @param distbDNA_mu Mean of the DNA damage response effect. If `NULL`, there is no DNA damage response effect (all zeros) and `distbDNA_sd` is ignored.
#' @param distbDNA_sd Standard deviation of the DNA damage response effect.
#'
#' @param sg_trt_eff_prop1 Proportion of sgRNAs with negative interaction effects between sgRNA knockout and treatment.
#' @param sg_trt_eff_mu1 Mean interaction effect between sgRNA knockout and treatment for sgRNAs with negative interaction effects. If `NULL`, there is no sgRNA-treatment interaction (all zeros) and `sg_trt_eff_prop1` and `sg_trt_eff_mu2` are ignored.
#' @param sg_trt_eff_mu2 Mean interaction effect between sgRNA knockout and treatment for sgRNAs with positive interaction effects. If not provided, defaults to -1*`sg_trt_eff_mu1`.
#'
#' @param distb_trt_eff_prop1 Proportion of sgRNAs with negative interaction effects between DNA damage response and treatment.
#' @param distb_trt_eff_mu1 Mean interaction effect between DNA damage response and treatment for sgRNAs with negative interaction effects. If `NULL`, there is no DNA damage-treatment interaction (all zeros) and `distb_trt_eff_prop1` and `distb_trt_eff_mu2` are ignored.
#' @param distb_trt_eff_mu2 Mean interaction effect between DNA damage response and treatment for sgRNAs with positive interaction effects. If not provided, defaults to -1*`distb_trt_eff_mu1`.
#'
#' @param sample_noise_SD Standard deviation of the experiment-level shared log-growth noise added to all sgRNAs within a simulated condition. It does not increase with \,code{days}. Default is 0 (none). Because it shifts every sgRNA in a sample by the same factor, library pooling and sequencing remove it, so it only changes the raw counts returned by `sim_crispr()` and has essentially no effect after `seq_add()`.
#' @param noise_SD Standard deviation of optional extra per-sgRNA noise added to the growth rate of every simulated sample (all conditions alike). It is not part of the calibrated model, which attributes replicate variability to `seeding_sd` and the technical steps; set it to 0 to match that model.
#' @param seeding_sd Standard deviation, on the natural-log scale, of the difference in starting abundance between independently seeded samples. Each grown sample starts from the library abundance of sgRNA \eqn{i} times \eqn{e^{\delta_{ij}}}, with \eqn{\delta_{ij} \sim N(0, \mathrm{seeding\_sd}^2)} drawn independently for every sgRNA and sample. It is the same for all sgRNAs, so it does not depend on abundance. T0 samples are not seeded. Default is 0 (no variability).
#' @param days Number of time points (e.g., days) across which the experiment is simulated.
#' @param reps Number of biological replicates. A single number applies to the T0 samples and to every condition. A named vector sets them separately, with names from `"T0"` and the requested `conditions` (for example `c(T0 = 3, ko = 4, ko_trt = 4)`); `T0` may be 0, and entries for conditions that are not requested are ignored.
#' @param n_total Total number of sgRNAs, including knockout, non-targeting, and safe harbor controls.
#' @param n_ntgt Number of non-targeting control sgRNAs.
#' @param n_sfhb Number of safe harbor control sgRNAs.
#' @param initial_dist Distribution used to generate initial sgRNA counts at the start of the experiment.
#'   Options are "normal" (the default), "binomial", or "customize".
#'   If "normal", counts are drawn from a normal distribution.
#'   If "binomial", counts are drawn from a binomial distribution.
#'   If "customize", user-provided counts are used.
#' @param initial_mu Mean of the distribution used to generate initial sgRNA counts.
#'   For "normal", this is the mean of the normal distribution. Default setting is "normal".
#'   For "binomial", this is the number of trials (size) in the binomial distribution.
#' @param initial_sd Standard deviation of the normal distribution used to generate initial sgRNA counts when `initial_dist = "normal"`. If NULL, it is set to `initial_mu / 10`.
#' @param initial_binom_prob Success probability of the binomial distribution used to generate initial sgRNA counts when `initial_dist = "binomial"`. If NULL, the default value is 0.5.
#' @param initial_count Numeric vector of user-defined initial sgRNA counts. Required when `initial_dist = "customize"`. Length must equal `n_total`.
#' @param min_initial_count Minimum allowed initial sgRNA count. Initial counts below this value are raised to it, so with the default of 10 low counts are not reproduced as given (`sim_crispr_from_design()` sets it to 0). Initial counts are the same in every sample unless `seeding_sd` is positive, in which case each grown sample is seeded independently.
#' @param conditions Which conditions to simulate besides the T0 samples (always returned): any of `"ctrl"` (no knockout, no treatment), `"ctrl_trt"` (treatment only), `"ko"` (knockout), and `"ko_trt"` (knockout plus treatment). Conditions not listed are not computed. Default is all four. Treatment terms that the requested conditions do not use are ignored (no treated condition: `trt_eff_mu` and every interaction setting; no `"ko_trt"`: the interaction settings), and an `NA` mean for a treatment term means none.
#' @param sg_trt_eff_prop0 Proportion of targeting sgRNAs with no knockout-treatment interaction at all. The interaction effects are drawn first and then zeroed for this share of guides, so values near 1 make the interaction sparse. Default is 0 (every targeting sgRNA has an interaction).
#' @param distb_trt_eff_prop0 Proportion of cutting sgRNAs (targeting and safe-harbor) with no DNA damage-treatment interaction at all. With the default 0, every cutting sgRNA carries the interaction (a global, two-way effect of cutting and treatment); larger values make it focal, a guide-specific effect that depends on the sgRNA as well as on DNA damage and treatment.
#' @param sg_trt_eff_follow_ko If `TRUE`, the knockout-treatment interaction follows the knockout effect instead of being drawn independently. The drawn interaction effects are reassigned so the largest go to the guides with the largest knockout effect, with the sign of that guide's knockout effect (a depleted guide is further depleted by treatment, an enriched one further enriched); `sg_trt_eff_prop1` and `sg_trt_eff_mu2` then only shape the magnitudes and the signs of any interactions left over once every knockout-affected guide has one. Those leftovers go to random guides with no knockout effect. Default is `FALSE` (independent draws).
#' @param sg_eff_dist Optional distribution of knockout effects of the targeting sgRNAs, used instead of the signed-exponential mixture set by `sg_eff_prop1`, `sg_eff_mu1`, `sg_eff_mu2` and `sg_eff_prop0`, which are then ignored. Either the result of [fit_effect_distribution()] (estimated from a pilot or previous screen) or a numeric vector of growth-rate effects per day, resampled with replacement. Default is `NULL` (use the theoretical mixture).
#' @param sg_trt_eff_dist Optional distribution of knockout-by-treatment interaction effects of the targeting sgRNAs, in the same forms as `sg_eff_dist`. When given, `sg_trt_eff_prop1`, `sg_trt_eff_mu1`, `sg_trt_eff_mu2` and `sg_trt_eff_prop0` are ignored. Default is `NULL`.
#' @param sample_names Optional names for the simulated samples, one per sample in column order: the T0 samples first, then the conditions in the order `ctrl`, `ctrl_trt`, `ko`, `ko_trt`. Default is `NULL` (names such as `y0_rep1` and `ko_rep1`).
#' @param sfhb_distb_effect,sfhb_distb_trt_effect Optional numeric vectors of cutting and cutting-by-treatment growth-rate effects per day for the safe-harbor guides, in their input row order. Each must have length `n_sfhb`. When supplied, these values replace the corresponding random effects for safe-harbor guides only; targeting-guide effects are unchanged. `NULL` retains the random draws.
#' @param trt_ko_scale Fraction of the targeting-guide KO effect retained under treatment (0 to 1; default 1). The difference from untreated KO contributes to the reported total interaction.
#' @return A list containing simulated read count matrices and the corresponding true effects for each sgRNA.
#' The structure of the returned list depends on the specified `method`:
#' \itemize{
#'   \item If \code{method = "logit"}: returns \code{sim_raw}, \code{true_eff_t}, \code{sim_full}, and \code{sample_info} for logistic growth.
#'   \item If \code{method = "exp"}: returns \code{sim_raw}, \code{true_eff_t}, \code{sim_full}, and \code{sample_info} for exponential growth.
#'   \item If \code{method = "both"}: returns \code{sim_logit_raw}, \code{sim_exp_raw}, \code{true_eff_t}, \code{sim_logit_full}, \code{sim_exp_full}, and \code{sample_info}.
#' }
#'
#' \describe{
#'   \item{\code{sim_raw}, \code{sim_logit_raw}, \code{sim_exp_raw}}{Raw counts from knockout samples only.}
#'   \item{\code{true_eff_t}}{Matrix of true effect values for each sgRNA under different conditions (e.g., knockout, treatment, interaction).}
#'   \item{\code{sim_full}, \code{sim_logit_full}, \code{sim_exp_full}}{Full raw count matrix including initial sgRNA counts, control samples, and knockout samples.}
#'   \item{\code{sample_info}}{Data frame mapping each column of the full count matrix to its \code{condition} (\code{T0}, \code{ctrl}, \code{ctrl_trt}, \code{ko}, \code{ko_trt}) and \code{replicate} index within that condition.}
#'   \item{\code{params}}{List containing all input parameters used to run the simulation.}
#' }
#' @importFrom stats rbinom rnorm

sim_crispr <- function(method = "exp",
                       samples = "independent",
                       L=10000,
                       baseline_gr = 1,

                       trt_eff_mu= -0.5,
                       trt_eff_sd= 0.01,

                       sg_eff_prop1 = 0.5, ##Set large KO effect
                       sg_eff_mu1 = -0.3,
                       sg_eff_mu2 = NULL,

                       distbDNA_sd=0.02,
                       distbDNA_mu=-0.01,

                       sg_trt_eff_prop1 = 0.7,
                       sg_trt_eff_mu1 = -0.2,
                       sg_trt_eff_mu2 = NULL,

                       distb_trt_eff_prop1 = 1,
                       distb_trt_eff_mu1 = -0.001,
                       distb_trt_eff_mu2 = NULL,

                       sample_noise_SD=0,
                       noise_SD=0.005,
                       days=5,
                       reps=3,
                       n_total=1000,
                       n_ntgt=100,
                       n_sfhb=50,

                       initial_dist="normal",
                       initial_mu=NULL,
                       initial_sd=NULL,
                       initial_binom_prob=NULL,
                       initial_count=NULL,
                       min_initial_count=10,
                       conditions = c("ctrl", "ctrl_trt", "ko", "ko_trt"),
                       sg_trt_eff_prop0 = 0,
                       distb_trt_eff_prop0 = 0,
                       sg_eff_prop0 = 0,
                       sg_trt_eff_follow_ko = FALSE,
                       sg_eff_dist = NULL,
                       sg_trt_eff_dist = NULL,
                       sample_names = NULL,
                       sfhb_distb_effect = NULL,
                       sfhb_distb_trt_effect = NULL,
                       trt_ko_scale = 1,
                       distb_trt_eff_sd = NULL,
                       seeding_sd = 0) {
  if (!is.numeric(seeding_sd) || length(seeding_sd) != 1L ||
      !is.finite(seeding_sd) || seeding_sd < 0)
    stop("'seeding_sd' must be a single non-negative number.")
  if (!is.numeric(trt_ko_scale) || length(trt_ko_scale) != 1L ||
      !is.finite(trt_ko_scale) || trt_ko_scale < 0 || trt_ko_scale > 1)
    stop("'trt_ko_scale' must be a single number between 0 and 1.")
  if (!is.null(distb_trt_eff_sd) &&
      (!is.numeric(distb_trt_eff_sd) || length(distb_trt_eff_sd) != 1L ||
       !is.finite(distb_trt_eff_sd) || distb_trt_eff_sd < 0))
    stop("'distb_trt_eff_sd' must be NULL or a single non-negative number.")
  #### Try to distinguish non targeting vs safe harbor (safe harbor make still have a "KO" effect due to cutting hurting the cell's overall fitness)

  valid_methods <- c("logit", "exp", "both")
  if (!method %in% valid_methods) {stop("Invalid method specified. Use 'logit', 'exp', or 'both'.")}

  valid_samples <- c("independent", "matched")
  if (!samples %in% valid_samples) {stop("Invalid samples specified. Use 'independent' or 'matched'.")}

  all_conditions <- c("ctrl", "ctrl_trt", "ko", "ko_trt")
  conditions <- match.arg(conditions, all_conditions, several.ok = TRUE)
  conditions <- all_conditions[all_conditions %in% conditions]

  # Treatment terms the requested conditions do not use are dropped; NA means none.
  unset <- function(x) is.null(x) || (length(x) == 1L && is.na(x))
  if (!any(c("ctrl_trt", "ko_trt") %in% conditions) || unset(trt_eff_mu)) trt_eff_mu <- NULL
  if (!"ko_trt" %in% conditions) {
    sg_trt_eff_mu1 <- sg_trt_eff_mu2 <- distb_trt_eff_mu1 <- distb_trt_eff_mu2 <- NULL
    sg_trt_eff_dist <- NULL
    sg_trt_eff_prop0 <- distb_trt_eff_prop0 <- 0
    sg_trt_eff_follow_ko <- FALSE
  }
  if (unset(sg_trt_eff_mu1)) sg_trt_eff_mu1 <- NULL
  if (unset(sg_trt_eff_mu2)) sg_trt_eff_mu2 <- NULL
  if (unset(distb_trt_eff_mu1)) distb_trt_eff_mu1 <- NULL
  if (unset(distb_trt_eff_mu2)) distb_trt_eff_mu2 <- NULL

  valid_initial_dist <- c("normal", "binomial", "customize")

  if (is.null(initial_dist) || length(initial_dist) != 1 || !is.character(initial_dist)) {
    stop("'initial_dist' must be a single character value.")
  }
  if (!initial_dist %in% valid_initial_dist) {
    stop("Invalid 'initial_dist'. Choose one of: 'normal', 'binomial', 'customize'.")
  }

  if (length(days) != 1L || !is.finite(days) || days <= 0) {
    stop("'days' must be a single positive number.")
  }
  if (n_ntgt < 0 || n_sfhb < 0 || n_ntgt + n_sfhb > n_total) {
    stop("'n_ntgt' and 'n_sfhb' must be non-negative and sum to at most 'n_total'.")
  }
  reps_by_condition <- .resolve_reps(reps, conditions)
  n_samples <- sum(reps_by_condition)
  if (!is.null(sample_names) &&
      (!is.character(sample_names) || length(sample_names) != n_samples ||
       anyNA(sample_names) || anyDuplicated(sample_names) > 0L)) {
    stop(sprintf("'sample_names' must be %d unique names, one per simulated sample (T0 first, then the conditions in the order ctrl, ctrl_trt, ko, ko_trt).",
                 n_samples))
  }

  if (length(sg_trt_eff_prop0) != 1L || is.na(sg_trt_eff_prop0) ||
      sg_trt_eff_prop0 < 0 || sg_trt_eff_prop0 > 1) {
    stop("'sg_trt_eff_prop0' must be a single number between 0 and 1.")
  }
  if (length(distb_trt_eff_prop0) != 1L || is.na(distb_trt_eff_prop0) ||
      distb_trt_eff_prop0 < 0 || distb_trt_eff_prop0 > 1) {
    stop("'distb_trt_eff_prop0' must be a single number between 0 and 1.")
  }
  if (length(sg_eff_prop0) != 1L || is.na(sg_eff_prop0) ||
      sg_eff_prop0 < 0 || sg_eff_prop0 > 1) {
    stop("'sg_eff_prop0' must be a single number between 0 and 1.")
  }
  if (length(sg_trt_eff_follow_ko) != 1L || is.na(sg_trt_eff_follow_ko) ||
      !is.logical(sg_trt_eff_follow_ko)) {
    stop("'sg_trt_eff_follow_ko' must be TRUE or FALSE.")
  }
  .check_effect_dist(sg_eff_dist, "sg_eff_dist")
  .check_effect_dist(sg_trt_eff_dist, "sg_trt_eff_dist")
  check_sfhb_effect <- function(x, name) {
    if (!is.null(x) && (!is.numeric(x) || length(x) != n_sfhb || any(!is.finite(x)))) {
      stop(sprintf("'%s' must be NULL or a finite numeric vector of length n_sfhb.", name))
    }
  }
  check_sfhb_effect(sfhb_distb_effect, "sfhb_distb_effect")
  check_sfhb_effect(sfhb_distb_trt_effect, "sfhb_distb_trt_effect")

  if (initial_dist == "customize") {
    if (is.null(initial_count)) {
      stop("When 'initial_dist' is 'customize', 'initial_count' must be provided.")
    }
    if (!is.numeric(initial_count) || anyNA(initial_count)) {
      stop("'initial_count' must be a numeric vector with no NA values.")
    }
    if (length(initial_count) != n_total) {
      stop(sprintf("'initial_count' must have length %d (same as n_total).", n_total))
    }
  }


  #################################
  ###### Simulation Settings ######
  #################################

  n_sgRNA <- n_total-n_ntgt-n_sfhb

  # generate y0
  if (initial_dist == "binomial") {
    if (is.null(initial_mu)) initial_mu <- 1000
    if (is.null(initial_binom_prob)) initial_binom_prob <- 0.5
    y0 <- stats::rbinom(n_total, size = initial_mu, prob = initial_binom_prob)

    message(sprintf(
      "Initial sgRNA counts generated using binomial distribution (size = %g, prob = %g).",
      initial_mu, initial_binom_prob
    ))

  } else if (initial_dist == "normal") {
    if (is.null(initial_mu)) initial_mu <- 1000
    if (is.null(initial_sd)) initial_sd <- initial_mu / 10
    y0 <- round(pmax(0, stats::rnorm(n_total, mean = initial_mu, sd = initial_sd)))

    message(sprintf(
      "Initial sgRNA counts (y0) generated using normal distribution (mean = %g, sd = %g).",
      initial_mu, initial_sd
    ))

  } else if (initial_dist == "customize") {
    y0 <- initial_count

    message("Initial sgRNA counts (y0) generated using user-provided initial_count.")
  }

  min_y0 <- min_initial_count
  if (any(y0 < min_y0)) {
    warning(sprintf("y0 contains values < %d; setting them to %d.", min_y0, min_y0))
    y0[y0 < min_y0] <- min_y0
  }



  # knockout effect 
  # KO indicator: 1 for targeting sgRNAs, 0 for ntgt/sfhb
  ko_eff <- c(rep(0, n_ntgt), rep(0, n_sfhb), rep(1, n_sgRNA))

  sg_eff <- c(rep(0, n_ntgt + n_sfhb),
              .draw_effects(n_sgRNA, sg_eff_dist, sg_eff_prop1, sg_eff_mu1, sg_eff_mu2,
                            prop0 = sg_eff_prop0))

  # DNA disturb effect (cutting burden); NULL mean means none
  disturb_eff <- if (is.null(distbDNA_mu)) {
    numeric(n_total)
  } else {
    c(rep(0, n_ntgt), stats::rnorm(n_sgRNA+n_sfhb, mean=distbDNA_mu, sd=distbDNA_sd))
  }
  sfhb_rows <- n_ntgt + seq_len(n_sfhb)
  if (!is.null(sfhb_distb_effect)) disturb_eff[sfhb_rows] <- sfhb_distb_effect

  # treatment or toxin effects # negative value indicates a toxin
  if (is.null(trt_eff_mu)) {
    trt_eff <- rep(0, n_total)
  } else {
    trt_eff <- stats::rnorm(n_total, mean = trt_eff_mu, sd=trt_eff_sd)
  }

  # interactive effect between sgRNA and treatment/toxin from a exponential distribution
  sg_trt_eff <- c(rep(0, n_ntgt + n_sfhb),
                  .draw_effects(n_sgRNA, sg_trt_eff_dist, sg_trt_eff_prop1,
                                sg_trt_eff_mu1, sg_trt_eff_mu2,
                                prop0 = sg_trt_eff_prop0))
  if (sg_trt_eff_follow_ko) {
    targeting <- n_ntgt + n_sfhb + seq_len(n_sgRNA)
    sg_trt_eff[targeting] <- .couple_interaction_to_ko(sg_trt_eff[targeting], sg_eff[targeting])
  }
  if ("ko_trt" %in% conditions && trt_ko_scale != 1)
    sg_trt_eff <- sg_trt_eff + (trt_ko_scale - 1) * sg_eff

  # interactive effect between distrub DNA and treatment/toxin from a exponential
  
  n_distb <- n_sfhb + n_sgRNA

  # zeros for ntgt only. A numeric distb_trt_eff_sd draws Normal(distb_trt_eff_mu1, distb_trt_eff_sd)
  # and ignores prop1, mu2 and prop0; NULL keeps the signed-exponential draw (and an unset mu1 stays zero).
  distb_trt_eff <- c(rep(0, n_ntgt),
                     if (is.null(distb_trt_eff_sd) || is.null(distb_trt_eff_mu1)) {
                       .draw_two_group_effects(n_distb, distb_trt_eff_prop1,
                                               distb_trt_eff_mu1, distb_trt_eff_mu2,
                                               prop0 = distb_trt_eff_prop0)
                     } else {
                       stats::rnorm(n_distb, mean = distb_trt_eff_mu1, sd = distb_trt_eff_sd)
                     })
  if (!is.null(sfhb_distb_trt_effect) && "ko_trt" %in% conditions) {
    distb_trt_eff[sfhb_rows] <- sfhb_distb_trt_effect
  }


  #########################
  ###### True Effect ######
  #########################

  # sprintf, not paste0: paste0("x", integer(0)) returns "x" rather than character(0)
  guide_ids <- c(sprintf("ntgt%d", seq_len(n_ntgt)),
                 sprintf("sfhb%d", seq_len(n_sfhb)),
                 sprintf("sg%d", seq_len(n_sgRNA)))

  # ko_eff zeroes the KO terms for control guides
  true_eff_t <- data.frame(KO = sg_eff * ko_eff, TRT = trt_eff,
                           INT = ko_eff * sg_trt_eff, Distb = disturb_eff,
                           DistbINT = distb_trt_eff, row.names = guide_ids)
  true_eff_t$sgID <- guide_ids


  ##############################
  ###### Start Simulation ######
  ##############################

  contrast_mat <- matrix(data = c(0, 0, 0, 0, 0,
                                  0, 1, 0, 0, 0,
                                  1, 0, 0, 1, 0,
                                  1, 1, 1, 1, 1),
                         nrow = 4, ncol=5, byrow = T)
  rownames(contrast_mat) <- c("ctrl","ctrl_trt", "ko", "ko_trt")
  colnames(contrast_mat) <- c("sgRNA_effect", "trt_effect", "interaction",
                              "distb_effect", "distb_int")


  # per-guide growth-rate effect, one column per column of contrast_mat
  effects <- cbind(sg_eff * ko_eff, trt_eff, ko_eff * sg_trt_eff,
                   disturb_eff, distb_trt_eff)

  # a condition's effect on growth rate is the same in every replicate
  condition_effect <- lapply(conditions, function(condition) {
    drop(effects %*% contrast_mat[condition, ])
  })
  names(condition_effect) <- conditions

  sample_noise_per_day <- sample_noise_SD / days

  # Shared by every sample of a replicate when samples = "matched";
  # with "independent" each sample draws its own.
  draw_replicate_terms <- function() {
    list(shared_noise = stats::rnorm(5, mean = 0, sd = sample_noise_per_day),
         y0 = pmax(floor(y0), min_initial_count))
  }

  # Each grown sample is seeded independently: its starting abundance is the library abundance times
  # a guide-specific log-normal factor with the same SD on the log scale for every guide.
  seed_start <- function(start) {
    if (seeding_sd == 0) return(start)
    start * exp(stats::rnorm(length(start), 0, seeding_sd))
  }

  condition_growth_rate <- function(condition, terms) {
    growth_rate <- baseline_gr + condition_effect[[condition]] +
      sum(contrast_mat[condition, ] * terms$shared_noise) +
      sim_noise(sd=noise_SD, n_total = n_total)
    growth_rate
  }


  # T0 samples first, then each requested condition; replicates are numbered within their condition
  sample_info <- data.frame(
    condition = rep(names(reps_by_condition), times = reps_by_condition),
    replicate = sequence(reps_by_condition),
    stringsAsFactors = FALSE)
  sample_info$column <- if (is.null(sample_names)) {
    paste0(ifelse(sample_info$condition == "T0", "y0", sample_info$condition),
           "_rep", sample_info$replicate)
  } else {
    sample_names
  }
  sample_info <- sample_info[, c("column", "condition", "replicate")]

  replicate_terms <- if (samples == "matched") {
    lapply(seq_len(max(reps_by_condition)), function(i) draw_replicate_terms())
  }

  make_count_matrix <- function() {
    matrix(NA_real_, nrow = n_total, ncol = nrow(sample_info),
           dimnames = list(guide_ids, sample_info$column))
  }
  exp_counts <- if (method != "logit") make_count_matrix()
  logit_counts <- if (method != "exp") make_count_matrix()

  for (i in seq_len(nrow(sample_info))) {
    condition <- sample_info$condition[i]
    terms <- if (samples == "matched") {
      replicate_terms[[sample_info$replicate[i]]]
    } else {
      draw_replicate_terms()
    }

    if (condition == "T0") {
      if (!is.null(exp_counts)) exp_counts[, i] <- terms$y0
      if (!is.null(logit_counts)) logit_counts[, i] <- terms$y0
    } else {
      growth_rate <- condition_growth_rate(condition, terms)
      start <- seed_start(terms$y0)
      if (!is.null(exp_counts)) {
        exp_counts[, i] <- floor(start * exp(growth_rate * days))
      }
      if (!is.null(logit_counts)) {
        logit_counts[, i] <- floor(L / (1 + ((L / start) - 1) * exp(-growth_rate * days)))
      }
    }
  }

  if (method != "logit") {
    raw_exp_count_wide <- as.data.frame(exp_counts)
    sub_exp_wide_data <- raw_exp_count_wide[, sample_info$condition %in% c("ko", "ko_trt"), drop = FALSE]
  }

  if (method != "exp") {
    raw_lgst_count_wide <- as.data.frame(logit_counts)
    sub_lgst_wide_data <- raw_lgst_count_wide[, sample_info$condition %in% c("ko", "ko_trt"), drop = FALSE]
  }

  params <- mget(names(formals(sim_crispr)), envir = environment())

  message("\nRaw sgRNA counts ready. Proceed with seq_add() to simulate sequencing reads.")


  if (method == "logit") return(list(sim_raw=sub_lgst_wide_data,true_eff_t = true_eff_t,
                                     sim_full=raw_lgst_count_wide, sample_info=sample_info, params=params))
  if (method == "exp") return(list(sim_raw=sub_exp_wide_data,true_eff_t = true_eff_t,
                                   sim_full=raw_exp_count_wide, sample_info=sample_info, params=params))
  if (method == "both") return(list(sim_logit_raw=sub_lgst_wide_data, sim_exp_raw=sub_exp_wide_data, true_eff_t = true_eff_t,
                                    sim_logit_full=raw_lgst_count_wide, sim_exp_full=raw_exp_count_wide,
                                    sample_info=sample_info, params=params))
}
