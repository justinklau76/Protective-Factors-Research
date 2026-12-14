# NSCH 2023–2024 manuscript analysis

Reconstructed Python code for the updated Lau and Soni manuscript. The original execution scripts were not retained in the accessible files. This is a reconstruction, not a verbatim copy of those scripts.

## Run locally

Use Python 3.10+ in a fresh virtual environment. Obtain the combined CAHMI/DRC dataset under its data-use agreement. Do not publish or redistribute the individual-level data in this repository.

```sh
pip install -r requirements.txt
python analysis.py "2023-2024_NSCH_Topical_CAHMI_DRC(2).csv" --out results
python figures.py --results results
```

The complete analysis may take several minutes. The included notebook is a Colab launcher. Upload the Python files and the CSV privately to the notebook runtime. Do not commit the CSV to GitHub.

## Methods

The primary model uses 36,139 complete cases, normalized combined child weights, a binomial GLM, and a with-replacement stratified household-score sandwich covariance. The full sampling frame is preserved in variance estimation by treating observations outside the analysis domain as zero score contributions. FDR correction is applied separately to the 15 primary exposure tests, 15 categorical global tests, and 30 exploratory interactions. The categorical model also adjusts for Hispanic ethnicity. Predicted probability intervals are conditional on the observed covariate distribution. Multiple imputation pools six poverty imputations only; it does not impute missing predictors. The original models use HC1 covariance for comparison.

## Verification and limitations

The reconstructed script was executed on the supplied dataset and reproduced the 106,537 survey records, 40,357 eligible adolescents, 40,132 valid outcomes, and 36,139 complete cases. The primary, nested, original HC1, ethnicity, categorical and current-depression regressions reproduced saved estimates to numerical precision, as did the categorical joint tests. The execution reached screen-time testing and timed out during the later sections; standardized predictions, pooled poverty models, interaction tests, VIF and figure generation have not been fully rerun in this reconstruction. The archived aggregate outputs from the prior analysis are supplied in reference_results for comparison. They are not generated anew by this run. Figure scripts recreate the analytical plots, not necessarily the exact published visual styling. Independent validation against R survey remains recommended. Review all outputs before submission and disclose AI-assisted code development accurately.

## Streamlined manuscript update (December 2026)

The current standard-citation and online-citation manuscripts report four tables and one forest plot. The underlying models are unchanged. Run `python manuscript_tables.py --results results` to export their numerical sources and `python figures.py --results results` to generate the single forest plot. The full analysis deliberately retains exploratory outputs for transparency; these are not supplementary manuscript requirements.

A fresh run reproduced the primary, descriptive, ethnicity, current, categorical, screen-time, missingness, selection and predicted probability outputs against the archived results. Pooled poverty point estimates and the five reported confidence intervals agree at manuscript precision; small p-value and interval differences remain because of the pooling degrees-of-freedom implementation. The run reached its execution limit before completing interaction and VIF verification. The archived outputs are retained unchanged. The figure is a recreation, not a pixel-identical copy. Independent R survey validation is still outstanding. Do not claim the full workflow is independently validated.

The code was developed with AI assistance. Authors should review, understand, verify and disclose that assistance in accordance with their journal's policy.
