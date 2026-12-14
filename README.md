# Annuity Fair Market Value Prediction

Predictive analytics project modeling the fair market value (FMV) of insurance annuities from policy characteristics, with an emphasis on principled variable selection and honest out-of-sample evaluation.

## Problem

Annuity portfolios must be valued for financial reporting, risk management and potential reinsurance or secondary-market transactions. A transparent, well-validated regression model that identifies which policy features drive fair market value supports both valuation and model-risk review.

## Dataset

- 10,000 insurance policy records with 23 candidate predictors.
- The original dataset is restricted and is not published in this repository. A clearly labeled synthetic dataset with the same structure will be provided for reproducibility.

## Methodology

- Data preprocessing and dataset merging
- Exhaustive best-subset selection
- Forward variable selection
- Regression modeling with training/testing evaluation
- Residual diagnostics
- Reproducible visualizations

## Recorded Results

Results recorded from the original project, pending verification against the recovered original files:

| Metric | Value |
|---|---|
| Training observations | 7,000 |
| Testing observations | 3,000 |
| Test R² | ≈ 0.6703 |
| Test RMSE | ≈ 17,623.98 |

## Status

Repository reconstruction in progress. Original code is being recovered; where original code cannot be recovered, the implementation will be reconstructed from the documented methodology and labeled as a reconstructed implementation.

## Limitations

- Linear regression assumes additive, approximately linear effects; interactions and nonlinearities may matter for some policy features.
- Results depend on the valuation assumptions embedded in the original FMV figures.

## Future Improvements

- Regularized regression (ridge/LASSO) and gradient boosting benchmarks
- Prediction intervals and calibration analysis
