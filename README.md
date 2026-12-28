# simCRISPR

> [!IMPORTANT]
> The latest version of **simCRISPR** is available at
> [bachergroup/simCRISPR](https://github.com/bachergroup/simCRISPR).
> Please refer to the new repository for the latest updates, installation
> instructions, documentation, and examples.

## Overview

**simCRISPR** is an R package for simulating pooled CRISPR screening data under various experimental designs.
It models biological and technical variability, including sgRNA knockout effects, treatment and interaction effects, PCR amplification, and sequencing noise.
The framework is designed to support method development and benchmarking in CRISPR screening analysis.

## Installation

You can install the latest version of `simCRISPR` from GitHub using:

```r
if (!requireNamespace("devtools", quietly = TRUE))
    install.packages("devtools")
    
    devtools::install_github("bachergroup/simCRISPR")
```

