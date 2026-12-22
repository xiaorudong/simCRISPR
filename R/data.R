#' Example Pooled CRISPR Screen: Doxorubicin Knockout Screen (Subset)
#'
#' A subset of the doxorubicin gene-by-environment screen of Kim et al. (2026): HepG2/C3A cells
#' carrying a pooled knockout library, sequenced before editing (`T0`), after knockout
#' (`KO`), and after knockout plus doxorubicin exposure (`TRT`). It contains all non-targeting and
#' safe-harbor guides and 1,000 randomly chosen targeting guides of the 3,206-guide library, and is
#' intended as a pilot dataset for [fit_effect_distribution()].
#'
#' @format A list with four elements:
#' \describe{
#'   \item{`counts`}{Integer matrix of raw read counts, 1,105 guides by 11 samples. Rows are
#'   ordered non-targeting, safe-harbor, then targeting guides, as [sim_crispr()] orders them.}
#'   \item{`guide_info`}{Data frame with `sgRNA`, `gene`, and `type` (`"non-targeting"`,
#'   `"safe-harbor"`, or `"targeting"`) for each row of `counts`.}
#'   \item{`sample_info`}{Data frame with `sample` (column of `counts`), `condition` (`"T0"`,
#'   `"KO"`, `"TRT"`), and `replicate`.}
#'   \item{`days`}{Length of the screen in days (7).}
#' }
#' @source Kim et al. (2026), physiologically relevant doxorubicin knockout screen; see the
#'   `data-raw/doxo_example.R` script in the package source.
#' @examples
#' data(doxo_example)
#' dim(doxo_example$counts)
#' table(doxo_example$guide_info$type)
"doxo_example"
