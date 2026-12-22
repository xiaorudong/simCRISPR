#' Estimate an Effect Distribution from Pilot or Previous Screen Data
#'
#' Estimates the distribution of true guide-level effects (for example knockout effects, or
#' knockout-by-treatment interactions) from observed log2 fold-changes of a pilot or previous
#' screen, for use as `sg_eff_dist` or `sg_trt_eff_dist` in [sim_crispr()] instead of the
#' theoretical signed-exponential mixture.
#'
#' Each observed log2 fold-change is treated as a true effect plus Gaussian noise. The distribution of
#' true effects is estimated non-parametrically (a discrete prior on a grid, fit by EM), so it can have
#' a spike near zero and a long tail without a parametric shape. The estimate is converted to a growth
#' rate per day using `days`, so it can be used in simulations with a different number of days.
#'
#' The Gaussian-noise assumption fails where the log2 fold-change saturates, for example guides that
#' drop out completely (zero counts) in strongly depleting screens. Effects beyond that floor cannot be
#' recovered and the fitted tail will be too shallow; compare simulated and observed zero-count
#' fractions and tail quantiles before relying on the fit.
#'
#' @param lfc Numeric vector of observed log2 fold-changes of the targeting guides (for example
#'   knockout versus start for knockout effects, or treatment versus knockout for interaction effects),
#'   normalized the way the simulated data will be analysed.
#' @param days Number of days over which `lfc` accumulated (for example the screen length for
#'   knockout versus start). Used to convert log2 fold-change to a growth rate per day.
#' @param noise_sd Standard deviation of the noise on `lfc`. If `NULL`, it is estimated as
#'   `IQR / 1.349` of `controls` when given, otherwise of `lfc`. The spread of `lfc` includes real effect
#'   variation, so this is conservative and gives a narrower estimated distribution; control-based noise
#'   gives a wider one. [sim_crispr()] adds its own guide-level noise (`noise_SD`) on top of the drawn
#'   effects, so the two should be considered together.
#' @param controls Optional numeric vector of log2 fold-changes of control (non-targeting or
#'   safe-harbor) guides, used to estimate `noise_sd` when it is `NULL`.
#' @param center Value of `lfc` that corresponds to no effect. Defaults to the median of `lfc`, so that
#'   a global shift (for example a DNA damage response) is not counted as a knockout effect.
#' @param step Spacing of the grid of candidate effects, in log2 units. Defaults to
#'   `max(0.05, round(noise_sd / 8, 2))`.
#' @param bin_width Width, in log2 units, of the histogram bins used for the fit.
#' @param iterations Number of EM iterations.
#' @param x An object returned by `fit_effect_distribution()`.
#' @param ... Unused.
#'
#' @return An object of class `simcrispr_effect_dist`, a list with the growth-rate-per-day grid
#'   (`rate`), its probability `weights`, the grid half-spacing `half_width` (used to jitter draws), and
#'   the inputs `days`, `noise_sd`, `center`, `n`.
#' @examples
#' set.seed(1)
#' lfc <- c(rnorm(900, 0, 0.3), rnorm(100, -2, 0.5))
#' dist <- fit_effect_distribution(lfc, days = 10)
#' dist
#' @importFrom stats IQR median dnorm
#' @export
fit_effect_distribution <- function(lfc, days, noise_sd = NULL, controls = NULL,
                                    center = stats::median(lfc, na.rm = TRUE), step = NULL,
                                    bin_width = 0.05, iterations = 1000L) {
  if (!is.numeric(lfc)) stop("'lfc' must be a numeric vector.")
  lfc <- lfc[is.finite(lfc)]
  if (length(lfc) < 50L) stop("'lfc' needs at least 50 finite values.")
  if (length(days) != 1L || !is.finite(days) || days <= 0) {
    stop("'days' must be a single positive number.")
  }
  if (length(bin_width) != 1L || !is.finite(bin_width) || bin_width <= 0) {
    stop("'bin_width' must be a single positive number.")
  }
  if (length(center) != 1L || !is.finite(center)) stop("'center' must be a single finite number.")

  if (is.null(noise_sd)) {
    reference <- if (is.null(controls)) lfc else controls[is.finite(controls)]
    if (length(reference) < 10L) stop("Too few values to estimate 'noise_sd'; supply it directly.")
    noise_sd <- stats::IQR(reference) / 1.349
  }
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd <= 0) {
    stop("'noise_sd' must be a single positive number.")
  }
  if (is.null(step)) step <- max(0.05, round(noise_sd / 8, 2))

  grid <- seq(floor(min(lfc) - center) - 4, ceiling(max(lfc) - center), by = step)

  lower <- floor(min(lfc) / bin_width) * bin_width
  upper <- max(ceiling(max(lfc) / bin_width) * bin_width, lower + bin_width)
  breaks <- seq(lower, upper, by = bin_width)
  n_bins <- length(breaks) - 1L
  bin_counts <- tabulate(findInterval(lfc, breaks, rightmost.closed = TRUE), nbins = n_bins)
  bin_mids <- breaks[-1L] - bin_width / 2

  likelihood <- outer(bin_mids, grid, function(m, e) stats::dnorm(m, mean = center + e, sd = noise_sd))
  weights <- rep(1 / length(grid), length(grid))
  for (iteration in seq_len(iterations)) {
    mixture <- pmax(as.vector(likelihood %*% weights), 1e-300)
    weights <- weights * as.vector(crossprod(likelihood, bin_counts / mixture)) / sum(bin_counts)
  }

  structure(list(rate = grid * log(2) / days, weights = weights,
                 half_width = step / 2 * log(2) / days,
                 days = days, noise_sd = noise_sd, center = center, n = length(lfc)),
            class = "simcrispr_effect_dist")
}

#' @rdname fit_effect_distribution
#' @export
print.simcrispr_effect_dist <- function(x, ...) {
  log2fc <- x$rate * x$days / log(2)
  cat("simCRISPR effect distribution estimated from", x$n, "log2 fold-changes\n")
  cat(sprintf("  noise SD %.3g, center %.3g, days %g\n", x$noise_sd, x$center, x$days))
  cat(sprintf("  share within +/-0.5 log2: %.3f | below -1: %.3f | below -2: %.3f | above +1: %.3f\n",
              sum(x$weights[abs(log2fc) <= 0.5]), sum(x$weights[log2fc < -1]),
              sum(x$weights[log2fc < -2]), sum(x$weights[log2fc > 1])))
  invisible(x)
}

# Draws n effects (growth rate per day) from an estimated distribution or, for a plain numeric
# vector, by resampling it with replacement.
.draw_effects_from_dist <- function(n, dist) {
  if (inherits(dist, "simcrispr_effect_dist")) {
    k <- sample.int(length(dist$rate), n, replace = TRUE, prob = dist$weights)
    return(dist$rate[k] + stats::runif(n, -dist$half_width, dist$half_width))
  }
  dist[sample.int(length(dist), n, replace = TRUE)]
}

# Theoretical two-group mixture by default; an estimated or user-supplied distribution when given.
.draw_effects <- function(n, dist, prop1, mu1, mu2 = NULL, prop0 = 0) {
  if (is.null(dist)) return(.draw_two_group_effects(n, prop1, mu1, mu2, prop0))
  .draw_effects_from_dist(n, dist)
}

.check_effect_dist <- function(dist, name) {
  if (is.null(dist) || inherits(dist, "simcrispr_effect_dist")) return(invisible(NULL))
  if (!is.numeric(dist) || length(dist) < 1L || anyNA(dist) || any(!is.finite(dist))) {
    stop(sprintf("'%s' must be NULL, the result of fit_effect_distribution(), or a numeric vector of per-day growth-rate effects.", name))
  }
  invisible(NULL)
}

# Two-group exponential effects: a `prop1` share of guides draw magnitudes with
# mean |mu1| and the rest with mean |mu2|, each signed like its mu.
# mu1 = NULL means no effect (zeros); mu2 = NULL mirrors mu1; a `prop0` share of
# guides gets no effect at all, which makes the effects sparse.
.draw_two_group_effects <- function(n, prop1, mu1, mu2 = NULL, prop0 = 0) {
  if (is.null(mu1)) return(numeric(n))
  if (is.null(mu2)) mu2 <- -mu1
  is_group1 <- stats::rbinom(n, size = 1, prob = prop1) == 1
  mag <- numeric(n)
  mag[ is_group1] <- stats::rexp(sum( is_group1), rate = 1 / abs(mu1))
  mag[!is_group1] <- stats::rexp(sum(!is_group1), rate = 1 / abs(mu2))
  effect <- mag * ifelse(is_group1, sign(mu1), sign(mu2))
  effect[stats::rbinom(n, size = 1, prob = prop0) == 1] <- 0
  effect
}

# Reassigns drawn interaction effects so they follow the knockout effects: the
# largest |interaction| go to the guides with the largest |KO| effect and take
# the sign of that guide's KO effect. Interactions left once every KO-affected
# guide has one go to random guides without a KO effect and keep their sign.
.couple_interaction_to_ko <- function(int_eff, ko_eff) {
  out <- numeric(length(int_eff))
  drawn <- int_eff[int_eff != 0]
  drawn <- drawn[order(abs(drawn), decreasing = TRUE)]
  ko_guides <- which(ko_eff != 0)
  ko_guides <- ko_guides[order(abs(ko_eff[ko_guides]), decreasing = TRUE)]

  n_coupled <- min(length(drawn), length(ko_guides))
  if (n_coupled > 0L) {
    coupled <- ko_guides[seq_len(n_coupled)]
    out[coupled] <- abs(drawn[seq_len(n_coupled)]) * sign(ko_eff[coupled])
  }
  n_left <- length(drawn) - n_coupled
  if (n_left > 0L) {
    free <- which(ko_eff == 0)
    out[free[sample.int(length(free), n_left)]] <- drawn[n_coupled + seq_len(n_left)]
  }
  out
}
