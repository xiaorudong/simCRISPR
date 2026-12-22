---
output:
  html_document: default
  pdf_document: default
---
# simCRISPR <img src="man/figures/logo.png" align="right" height="139" alt="simCRISPR hex sticker" />

**simCRISPR** is an R package for simulating pooled CRISPR screening data under a wide range of experimental designs, including gene-by-environment (GxE) screens in which cells are exposed to a chemical or other treatment.
It models guide-level biological effects and the technical noise of sample preparation and sequencing, so that analysis methods can be benchmarked against a known ground truth.

## Features

- **Guide types:** targeting, non-targeting and safe-harbor sgRNAs.
- **Biological effects:** knockout effects, treatment effects, knockout-by-treatment interactions, DNA damage response (DDR) effects from editing, and DDR-by-treatment interactions.
- **Effect distributions:** a theoretical signed mixture of exponentials, or a distribution estimated from the log2 fold-changes of a pilot or previous screen.
- **Growth models:** exponential or logistic growth, with independent or matched control and treatment samples.
- **Technical effects:** PCR amplification bias, library equalization and sequencing depth.
- **Design:** any number of guides, replicates and days, and user-supplied starting abundances.
- **Ground truth:** the true effect of every guide is returned with the counts.

## Installation

Install the development version from GitHub:

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("bachergroup/simCRISPR")
```

The normalization examples require DESeq2. If needed, install BiocManager from
CRAN and run `BiocManager::install("DESeq2")`.
To build the vignette during installation, add `build_vignettes = TRUE`; this
also requires `knitr`, `rmarkdown` and Pandoc (available with RStudio).

## Quick start

`sim_crispr_from_design()` simulates and sequences a screen using a count matrix
as a design template. It preserves guide/sample names and, by default, matches
each sample's read depth. 

```r
library(simCRISPR)
data(doxo_example)
counts <- doxo_example$counts
guides <- doxo_example$guide_info
cols <- split(doxo_example$sample_info$sample, doxo_example$sample_info$condition)
groups <- list(T0 = cols$T0, ko = cols$KO, ko_trt = cols$TRT)

set.seed(1)
run <- sim_crispr_from_design(
  counts, groups, n_ntgt = sum(guides$type == "non-targeting"),
  n_sfhb = sum(guides$type == "safe-harbor"), days = doxo_example$days,
  method = "exp", baseline_gr = log(2),
  trt_eff_mu = 0, trt_eff_sd = 0,
  sg_eff_prop1 = 0.1, sg_eff_mu1 = -0.3, sg_eff_mu2 = 0,
  sg_trt_eff_prop0 = 0.9, sg_trt_eff_prop1 = 0.5, sg_trt_eff_mu1 = -0.1,
  distbDNA_mu = -0.02, distbDNA_sd = 0,
  distb_trt_eff_mu1 = 0.02, distb_trt_eff_sd = 0,
  trt_ko_scale = 1, sg_trt_eff_follow_ko = FALSE,
  seeding_sd = 0.15, noise_SD = 0, sample_noise_SD = 0,
  pcr_sd = 0.03, sf_sd = 0.01
)

dim(run$counts)
head(run$true_effects)
```

Rows must be ordered non-targeting, safe-harbor, then targeting guides.
`sim_crispr_from_design()` returns:

| Element | Contents |
|---|---|
| `counts` | Sequenced guide counts with the input guide IDs and requested sample names |
| `true_effects` | True per-guide effects: `KO`, `TRT`, `INT`, `Distb` and `DistbINT`, as growth rates per day |
| `sample_info` | Condition and replicate of each count-matrix column |

Use `method = "exp"` or `"logit"` and select the desired conditions through `groups`.
For a new design, supply a template with the desired guide/sample names,
an `initial` abundance vector and `depths` in group order.

## Knockout and interaction effect distributions

By default, the knockout effects of targeting guides (and the knockout-by-treatment interactions) are drawn from a signed mixture of exponentials set by `sg_eff_prop1`, `sg_eff_mu1`, `sg_eff_mu2` and `sg_eff_prop0` (and the `sg_trt_eff_*` equivalents).
Alternatively, estimate the distribution from the log2 fold-changes of a pilot or previous screen and pass it in:

```r
nt <- which(guides$type == "non-targeting")
safe <- which(guides$type == "safe-harbor")
target <- which(guides$type == "targeting")
lfc <- normalized_lfc(counts, from = cols$T0[1:2], to = cols$KO[1:3], controls = nt)
eff <- fit_effect_distribution(
  lfc[target], days = doxo_example$days,
  center = median(lfc[safe]), noise_sd = 0.75 * IQR(lfc[nt]) / 1.349)
eff
```

Pass `sg_eff_dist = eff` to `sim_crispr_from_design()` instead of the KO mixture
arguments above. `sg_eff_dist` and `sg_trt_eff_dist` also accept numeric vectors
of growth-rate effects per day, which are resampled.
The normalization require DESeq2. 

The estimate assumes Gaussian noise on the log2 fold-change, so it cannot recover effects beyond the point where guides drop out completely.
In strongly depleting screens, compare the simulated zero-count fraction and tail quantiles with the pilot data.

## Example data and vignette

`doxo_example` is a subset of a doxorubicin GxE screen (all non-targeting and safe-harbor guides and 1,000 targeting guides, with T0, knockout and treated samples).
To access a worked example comparing both simulation routes:

```r
data(doxo_example)
vignette("simCRISPR-pilot-data", package = "simCRISPR")
```

## Functions

| Function | Purpose |
|---|---|
| `seq_add()` | Add PCR amplification and sequencing to simulated counts, optionally to a read depth per sample |
| `sim_crispr_from_design()` | Simulate a screen with the guides, starting abundances, sample groups and read depths of a real screen |
| `normalized_counts()`, `normalized_lfc()` | Normalize counts with control-guide size factors (needs DESeq2) and compute log2 fold changes |
| `fit_effect_distribution()` | Estimate an effect distribution from the log2 fold-changes of a pilot or previous screen |
| `doxo_example` | Example screen data |


## Citation

If you use simCRISPR, please cite the accompanying manuscript:

Zhu Z, Dong X, Kim C, Maugee C, Barbazuk WB, Vulpe CD, Bacher R. *simCRISPR: Modeling Experimental Complexity in Pooled CRISPR Screens. bioRxiv 2026.05.14.725042; doi: https://doi.org/10.64898/2026.05.14.725042 

The example data come from Kim et al. (2026), cited in the data documentation (`?doxo_example`).

## Getting help

Please report bugs and ask questions on the [issue tracker](https://github.com/bachergroup/simCRISPR/issues).

## License

MIT, see `LICENSE`.

## Tutorial

[Read the pilot-data tutorial online](https://bachergroup.github.io/simCRISPR/simCRISPR-pilot-data.html). No installation required.
