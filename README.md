# Factors Associated With Lifetime Depression Diagnosis Among U.S. Adolescents: A Cross-Sectional Analysis of the 2023–2024 National Survey of Children's Health

## Project Overview

This study examines how family relationships, daily habits, social participation, and community resources are associated with adolescent depression diagnosis using 2023–2024 National Survey of Children's Health (NSCH) data.

The study included 40,132 adolescents aged 12–17 with known lifetime depression diagnosis status, including 36,139 with complete data for the main analysis.

This repository contains the Python code, statistical results, and verification files for the revised manuscript. 

## Statistical Methods

- **Survey-weighted statistics:** Estimate characteristics of the U.S. adolescent population.
- **Multivariable logistic regression:** Examine associations while controlling for other variables.
- **Multinomial logistic regression:** Compare adolescents with no diagnosis history, past-only diagnosis, and current depression.
- **Adjusted odds ratios and 95% confidence intervals:** Measure the strength and uncertainty of associations.
- **Benjamini–Hochberg false discovery rate (FDR) correction:** Reduce false-positive findings across multiple tests.
- **Multiple imputation:** Estimate missing predictor values and combine results across multiple datasets.
- **Sensitivity analyses:** Check whether findings remain consistent under different statistical assumptions.

Additional models adjusted separately for caregiver mental health, insurance coverage, and access to usual preventive care to examine whether diagnosis and reporting differences could affect the findings.

FDR correction was applied across 15 primary tests and separately across 45 multinomial comparisons.

## Main Findings

The weighted prevalence of lifetime depression diagnosis was 10.81% (95% CI: 10.21–11.40%).

Five factors were associated with lower odds of lifetime depression diagnosis after FDR correction:

| Factor | Adjusted Odds Ratio | 95% Confidence Interval |
|---|---:|---:|
| Parent–child communication | 0.703 | 0.634–0.781 |
| Volunteering | 0.754 | 0.651–0.875 |
| Physical activity | 0.769 | 0.706–0.837 |
| Neighborhood support | 0.776 | 0.656–0.917 |
| Bedtime consistency | 0.784 | 0.693–0.886 |

All five remained statistically significant after estimating missing predictor values. Recommended sleep duration also met the FDR significance threshold in this sensitivity analysis.

## Survey Design

The analysis accounted for:

- Survey weights
- 106,537 household primary sampling units (PSUs)
- 102 sampling strata
- 106,435 survey design degrees of freedom

A stratified household-level sandwich covariance estimator was used to calculate standard errors while accounting for the survey's sampling design.

Records outside the study population contributed zero scores to preserve the full survey structure when estimating variance. A with-replacement variance calculation with a degrees-of-freedom adjustment was used rather than a finite-population correction.

## Repository Files

| File or Folder | Description |
|---|---|
| `reanalysis.py` | Main statistical analysis |
| `verify_analysis.py` | Checks numerical results |
| `requirements.txt` | Required Python packages |
| `NSCH_Reviewer_Revision_Colab.ipynb` | Google Colab notebook |
| `results/` | Aggregate statistical results |
| `verification/` | Earlier verification results and log |
| `.gitignore` | Helps protect private data |

## Running the Analysis

Software versions: Python 3.12.16, NumPy 2.3.5, pandas 2.2.3, and SciPy 1.17.0.

An authorized copy of the combined 2023–2024 NSCH dataset is required.

### Run Locally

```bash
python -m venv .venv

# macOS/Linux
source .venv/bin/activate

# Windows
.venv\Scripts\activate

pip install -r requirements.txt

python reanalysis.py "2023-2024_NSCH_Topical_CAHMI_DRC(2).csv" --out results_reproduced
```

The analysis creates 20 datasets with estimated missing predictor values, using three rounds of estimation per dataset. Results are combined using Rubin's rules to account for uncertainty in the estimated values.

A fixed random seed (20261225) allows the process to be reproduced. Using `--imputations 0` skips the missing-predictor analysis for a quick test.

### Run in Google Colab

Open the included notebook, privately upload the authorized dataset, `reanalysis.py`, and `requirements.txt`, and run the notebook cells.

Use `reanalysis.py` rather than earlier scripts in the repository's history.

## Statistical Outputs

- `primary.csv`: Main regression results and FDR-adjusted q-values.
- `outcome_groups.csv`, `multinomial.csv`: Comparisons across the three diagnosis groups.
- `ascertainment.csv`: Adjustments for diagnosis and reporting-related factors using the same participants in each comparison.
- `demographics.csv`, `missingness.csv`: Participant characteristics and missing data patterns.
- `ethnicity.csv`, `poverty_imputations.csv`, `predictor_imputation.csv`: Sensitivity analyses.
- `categorical.csv`, `categorical_joint.csv`, `screen_nonlinear.csv`: Categorical and nonlinear analyses.
- `model1.csv`, `model2.csv`, `no_adversity.csv`: Alternative regression models.
- `metadata.json`: Sample sizes, survey design, software versions, and analysis settings.

Additional exploratory results are included for transparency and reproducibility.

## Reproducibility and Verification

The full analysis was rerun on December 28, 2026, using the original NSCH dataset and documented software versions.

- All 15 statistical CSV files reproduced within numerical tolerance.
- All 20 imputations completed successfully.
- The metadata file was identical.
- All five main findings were reproduced.
- All three nested regression models passed numerical verification.
- Both Python scripts completed without errors.

| Verification Measure | Maximum Absolute Difference |
|---|---:|
| Regression coefficients | 5.75e-8 |
| Standard errors | 4.86e-9 |
| Statistical CSV values | 8.46e-12 |

The nested models were checked using BFGS, an alternative method for estimating regression coefficients, and a separate calculation of survey-adjusted standard errors.

CSV comparisons used relative and absolute tolerances of 1e-7 and 1e-10. Nested model verification used coefficient and standard error difference thresholds of 1e-5 and 1e-6. All checks passed.

Earlier verification also confirmed that all 106,537 poverty classifications matched the first poverty imputation variable (FPL_I1).

### Repeat Verification

After running the main analysis, run:

```bash
python verify_analysis.py "2023-2024_NSCH_Topical_CAHMI_DRC(2).csv" --reproduced results_reproduced --out verification_reproduced
```

Without `--reproduced`, the script checks only the nested models and category counts.

The latest rerun confirmed the earlier results without changing the statistical code or findings.

## Limitations

- Cross-sectional data identify associations but cannot establish causation.
- Missing data, diagnosis reporting, and measurement timing may affect the findings.
- Estimating missing values does not eliminate all uncertainty.
- The multinomial regression and multiple imputation methods have not been independently validated using another survey statistics software package.

## Data Access and Attribution

This study uses the combined 2023–2024 NSCH indicator dataset prepared by the Child and Adolescent Health Measurement Initiative (CAHMI) Data Resource Center for Child and Adolescent Health, supported by HRSA Cooperative Agreement U59MC27866.

- [CAHMI Dataset Access](https://www.childhealthdata.org/dataset)
- [NSCH Codebook and Instructions](https://www.childhealthdata.org/help/dataset/2023-2024-combined-nsch-dataset---codebook-instruction)
- [HRSA National Surveys](https://mchb.hrsa.gov/data/national-surveys)

No individual-level survey data are included. Aggregate files containing small category counts, including `demographics.csv` and `missingness.csv`, should be reviewed against applicable disclosure requirements.
