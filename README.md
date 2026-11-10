# mnlfa

**Moderated Nonlinear Factor Analysis (MNLFA) in R**

`mnlfa` implements the stepwise MNLFA procedure for assessing measurement invariance across observed moderator variables (e.g. age, sex, group membership). A key advantage over existing implementations is full support for **multidimensional models** — multiple latent variables (facets) per domain — as well as an optional acquiescence factor for questionnaire data with reversed items.

## Installation

```r
# install.packages("devtools")
devtools::install_github("zieglema/mnlfa_R")
```

## Dependencies

The package uses [OpenMx](https://openmx.ssri.psu.edu/) as its fitting backend via the [mxsem](https://github.com/jhorzek/mxsem) interface. Both are installed automatically.

```r
install.packages("OpenMx", repos = "https://openmx.ssri.psu.edu/OpenMx3/")
install.packages("mxsem")
```

## Pipeline overview

| Step | Function | Purpose |
|------|----------|---------|
| 1 | — | Define per-facet baseline model strings |
| 2 | `run_mxsem()` | Fit baseline CFAs |
| 3 | `add_latent_mean_regression()` + `significant_mean_moderators()` | Screen latent mean moderation |
| 4 | `add_latent_variance_moderation()` + `significant_var_moderators()` | Screen latent variance moderation |
| 5 | `moderate_loadings_and_intercepts()` + `significant_item_moderators()` | Screen item-level DIF |
| 5b | `summarise_anchor_candidates()` + `plot_anchor_candidates()` | Review IC table & plot for anchor selection |
| 6 | — | Select anchor items |
| 7 | `combine_sig_moderators()` | Combine all significant moderations |
| 8 | `create_acquiescence_lines()` | Build acquiescence factor (optional) |
| 9 | `build_full_domain_models()` | Assemble full domain model string |
| 10 | `run_mxsem()` | Fit domain model |
| 11 | `add_covariance_moderation()` | Screen covariance moderation (optional) |
| 12 | `build_all_individual_parameters()` | Compute person-specific parameters |
| 13 | `extract_moderation_table()` | Summary table of all moderation effects |
| 14 | `compute_conditional_parameters()` + `plot_conditional_parameters()` | Interaction plots |

## Data preparation

> **Continuous moderators must be mean-centred or z-standardised before running the pipeline.**

The latent mean intercept is fixed to 0 in all screening models, so moderator = 0 must represent the average person. Z-standardising is recommended (`age_z <- as.numeric(scale(age))`), which also makes effect sizes comparable across moderators. Binary moderators (e.g. sex coded 0/1) do not need centering — the reference group naturally has a latent mean of 0.

## Usage

See `mnlfa_sim_3factor.R` for a fully annotated simulation script (3 facets × 10 items, 2 moderators), and `mnlfa_worked_example.Rmd` for a narrative worked example with explanations.

## References

- Bauer, D. J. (2017). A more general model for testing measurement invariance and differential item functioning. *Psychological Methods*, 22(3), 507–526.  <https://doi.org/10.1037/met0000077>
- Gottfredson, N. C., et al. (2019). Simplifying the implementation of modern scale scoring methods with an automated R package: Automated moderated nonlinear factor analysis (aMNLFA). *Addictive Behaviors*, 94, 65–73. <https://doi.org/10.1016/j.addbeh.2018.10.031>
- Kolbe, L., et al. (2024). Assessing measurement invariance with moderated nonlinear factor analysis using the R package OpenMx. *Psychological Methods*, 29(2), 388–406. <https://doi.org/10.1037/met0000501>

## Author

Matthias Ziegler — Humboldt-Universität zu Berlin
[![ORCID](https://img.shields.io/badge/ORCID-0000--0003--4994--9519-green)](https://orcid.org/0000-0003-4994-9519)
