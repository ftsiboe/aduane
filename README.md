Food, Fiber, and Fuel Consumption Cogiter
================
Francis Tsiboe (<ftsiboe@hotmail.com>)

<!-- README.md is generated from README.Rmd. Please edit that file -->

<!-- badges: start -->

[![Project Status: Active – Stable and actively
developed](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/ftsiboe/aduane/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ftsiboe/aduane/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/ftsiboe/aduane/actions/workflows/pkgdown.yaml/badge.svg)](https://ftsiboe.github.io/aduane/)
[![codecov](https://codecov.io/gh/ftsiboe/aduane/graph/badge.svg?token=KIE05NKNU8)](https://codecov.io/gh/ftsiboe/aduane)
![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)
![R \>= 4.1](https://img.shields.io/badge/R-%3E=4.1-blue) [![Contributor
Covenant](https://img.shields.io/badge/Contributor%20Covenant-2.1-4baaaa.svg)](code_of_conduct.md)
<!-- badges: end -->

## Overview

**`aduane`** (“food” in Twi) is a curated, reproducible research package
on **household consumption in Ghana**, spanning **food, fiber, and
fuel**. It brings together analytical tools, empirical datasets, and
reproducible code to investigate how household-level factors and market
conditions shape consumption of food (diet and nutrition), fiber
(clothing and textiles), and fuel (household energy) — including demand,
expenditure patterns, and welfare outcomes. The overarching aim is to
generate rigorous, policy-relevant insights into household consumption
in Ghana and similar developing-country contexts.

## Data

The project draws on the **Ghana Living Standards Surveys (GLSS)** —
population-based surveys conducted approximately every five years —
which provide longitudinal insight into household consumption and
expenditure across food, fiber, and fuel budgets in regions of Ghana:
[GLSS1](https://microdata.statsghana.gov.gh/index.php/catalog/7),
[GLSS2](https://microdata.statsghana.gov.gh/index.php/catalog/4),
[GLSS3](https://microdata.statsghana.gov.gh/index.php/catalog/12),
[GLSS4](https://microdata.statsghana.gov.gh/index.php/catalog/14),
[GLSS5](https://microdata.statsghana.gov.gh/index.php/catalog/5),
[GLSS6](https://microdata.statsghana.gov.gh/index.php/catalog/72), and
[GLSS7](https://microdata.statsghana.gov.gh/index.php/catalog/97).

## Methods

- **Demand-system estimation** — QUAIDS (Quadratic Almost Ideal Demand
  System) and EASI (Exact Affine Stone Index) models of household
  consumption.
- **Matching techniques** — propensity-score and Mahalanobis-distance
  matching to reduce model dependency and mitigate self-selection bias
  ([Abadie & Imbens,
  2006](https://doi.org/10.1111/j.1468-0262.2006.00655.x); [Abadie &
  Imbens, 2016](https://doi.org/10.3982/ECTA11293)).

## Studies in progress

The `data-raw/manuscript/` directory organizes the empirical work into
study modules, each with its own analysis code, literature, and
manuscript drafts:

- **`gh_demand_cereal`** — food: demand for rice, local vs. imported.
- **`gh_demand_poultry`** — food: demand for fresh vs. frozen chicken.
- **`gh_demand_energy`** — fuel: household energy demand.

## Installation

``` r
# install.packages("devtools")
devtools::install_github("ftsiboe/aduane")
```

## Data and code availability

All datasets and code are made openly available to promote transparency,
replication, and future research. You are welcome to use these resources
freely. If you plan to use them for projects beyond direct replication,
please let us know to help track the repository’s reach and impact.

------------------------------------------------------------------------

**📚 Citation**

If you find this repository useful, please consider starring the project
and citing the associated studies. Citation details for specific papers
will be listed here as they are published.

**📬 Contact**

Constructive feedback is highly appreciated, and collaborations using
this package are actively encouraged. Please reach out to Francis Tsiboe
(<ftsiboe@hotmail.com>).
