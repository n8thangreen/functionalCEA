# Bayesian cost-effectiveness analysis with spline response surfaces. Using GAMs and functional data analysis

> **Pilot Study & R Package** for Health Technology Assessment (HTA) and continuous, multidimensional Cost-Effectiveness Analysis (CEA) using non-parametric Functional Data Analysis (FDA).

---

## Overview

Traditional Cost-Effectiveness Analysis (CEA) evaluates health interventions across discrete, static trial arms. However, clinical interventions—such as drug dosage, treatment duration, or biological targets—naturally exist along continuous scales. Discrete approximations often fail to identify the true optimal strategy.

**`functionalCEA`** provides a continuous statistical framework using **B-splines** and **Tensor Product Splines** to model smooth cost and effectiveness surfaces over continuous multidimensional strategy spaces $\mathcal{S} \subset \mathbb{R}^d$.

---

## Key Features

- **1D Continuous CEA (`fit_fcea_1d`)**: Fits B-spline FDA models (`fda` package) to estimate continuous cost and effectiveness curves, compute derivatives ($dC/dx, dE/dx$), evaluate Instantaneous ICERs ($dC/dE$), and quantify uncertainty via non-parametric bootstrap.
- **2D Multidimensional Strategy Space (`fit_fcea_2d`)**: Models joint strategy dimensions (e.g. Dose $\times$ Time) using tensor product splines (`mgcv::gam`), calculates continuous Net Monetary Benefit (NMB) surfaces, identifies optimal strategy coordinates ($s^* = \arg\max \text{NMB}$), and traces decision boundaries ($\text{NMB} = 0$).
- **Sensitivity Gradient Fields**: Computes spatial gradient vector fields ($\nabla \text{NMB} = (\frac{\partial \text{NMB}}{\partial x}, \frac{\partial \text{NMB}}{\partial y})$) to pinpoint regions where cost-effectiveness is most sensitive to strategy changes.
- **Uncertainty Quantification**: Provides confidence bands for 1D curves and Bayesian posterior probability heatmaps ($P(\text{NMB} > 0)$) for 2D decision boundaries.
- **Model Validation (`validate_fcea_1d`, `validate_fcea_2d`)**: Automated $k$-fold cross-validation, AIC, and GCV criteria for tuning spline basis dimensions.

---

## Package Structure

```
functionalCEA/
├── DESCRIPTION             # R package metadata & dependencies
├── NAMESPACE               # Package exports
├── R/
│   ├── sim_data.R          # Synthetic data generators for 1D and 2D trial data
│   ├── fcea_1d.R           # 1D B-spline FDA fitting, derivatives, & bootstrap CI
│   ├── fcea_2d.R           # 2D GAM tensor product splines, NMB, gradients, & UQ
│   ├── model_validation.R  # k-fold cross-validation & AIC/GCV tuning routines
│   └── plot_fcea.R         # ggplot2 visualization suite for 1D and 2D FCEA
├── tests/
│   └── testthat/           # Comprehensive unit tests (100% pass rate)
└── methods.qmd             # Quarto report demonstrating the pilot feasibility study
```

---

## Quickstart Example

```r
library(functionalCEA)

# 1. Simulate 2D trial data (Dose x Time)
dat <- sim_data_2d(n_obs = 300, seed = 101)

# 2. Fit 2D Continuous FCEA Model
fit <- fit_fcea_2d(dat, wtp = 150, k = 5, grid_res = 80, n_boot = 100)
print(fit)

# 3. Visualize NMB Heatmap and Decision Boundary (NMB = 0)
plot_fcea_2d(fit, type = "nmb_heatmap")

# 4. Plot 2D Sensitivity Gradient Field
plot_fcea_2d(fit, type = "gradient_field")

# 5. Evaluate Probability of Cost-Effectiveness Surface P(NMB > 0)
plot_fcea_2d(fit, type = "prob_ce")
```

---

## Documentation & Report

For full theoretical formulation, formulas, and reproducible code outputs, see the Quarto pilot report:
- [methods.qmd](file:///C:/Users/Nathan/Documents/R/functionalCEA/methods.qmd)
- Vision Document: [inst/APP27272 Vision and Approach.pdf](file:///C:/Users/Nathan/Documents/R/functionalCEA/inst/APP27272%20Vision%20and%20Approach.pdf)
