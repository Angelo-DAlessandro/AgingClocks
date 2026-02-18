# Shiny App — Metabolomics Aging Clock (Age-Leak Proof)

Interactive Shiny application to **train an elastic-net metabolomics aging clock** (on a large reference cohort) and **map external cohorts** onto the training population with multiple guardrails against **age leakage**. The app includes cohort overlap visualization, **ΔAge / residual age acceleration** analysis with effect sizes and ANCOVA, feature importance exploration, a hardened volcano analysis, and optional screening of non-clock variables (e.g., BMI, oxidative/osmotic/storage metrics if present).

## Key features

### Training and modeling
- **Elastic-net regression (glmnet)** with **10-fold CV** across a grid of alpha values (0.1 → 1.0); automatically selects the alpha with lowest MAE.
- Multiple transform options for input features:
  - **Raw**
  - **Within-sample ranks** (batch-robust; transforms each sample’s feature vector to ranks scaled to [0,1])
  - **Autoscale** (feature-wise z-score; MetaboAnalyst-style)  
- Feature filtering and selection:
  - Remove high-missingness features (default: **>20% missing**)
  - Median imputation (training medians saved and reused for test mapping)
  - Select **Top-K** features by **|Spearman correlation with Age|** (default: 500)

### “Age-leak proof” guardrails
The app is designed to prevent predictors that encode age (or age proxies embedded as metadata columns) from entering the model:
- **Hard exclusion by name**: drops predictors that look like *Age* (e.g., `Age`, `ChronologicalAge`, etc.) and common metadata fields like `Sex`, `Gender`, `BMI`, `BodyMassIndex`.
- **Correlation/identity guard**: drops any predictor **perfectly correlated with Age** (|r| ≥ 0.999) or **numerically identical** to Age after alignment.

### Outputs and interpretation
- Training diagnostics:
  - **MAE**, **r**, and **R²** for Predicted vs Chronological Age
- Per-sample outputs:
  - **Predicted Age**
  - **ΔAge** = Predicted − Chronological
  - **Residual Age Acceleration** (residual from Predicted_Age ~ Age; reduces age-dependence)

### Mapping / external cohort comparison
- Apply the trained clock to a test CSV (same feature ordering; missing features imputed using training medians).
- Overlap plot: training “cloud” + test cohort points on the same Predicted vs Age plane.
- ΔAge comparison between Train and Test:
  - Welch t-test
  - Wilcoxon test
  - **Cliff’s delta** effect size + magnitude
  - **ANCOVA**: Predicted_Age ~ Age × Group (Train vs Test), with group-specific slopes/intercepts.

### Feature importance and volcano
- **Feature importance**: non-zero elastic-net coefficients ranked by |coefficient| with interactive bar plot (RdBu / Viridis scale) and downloadable table.
- **Volcano (hardened)**: compares top vs bottom deciles of **Residual Age Acceleration** (min group size safeguards), outputs log fold-difference of means and BH-FDR.

### Modifier analyses
- Sex and BMI modifiers (if present):
  - Residual by Sex
  - ΔAge by Sex
  - Residual vs BMI with regression line and Spearman correlation

### Screening non-clock variables (optional)
If columns exist in the uploaded dataset (e.g., `BMI`, `Oxidative`, `Osmotic`, `Storage`), the app screens associations with **Residual Age Acceleration** and reports BH-corrected p-values, generating plots for significant hits.

---

## Repository contents
Typical minimal structure:

