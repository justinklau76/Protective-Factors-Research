# NSCH 2023–2024 Manuscript Analysis

## Project Overview

This repository contains the Python code for our research paper, *Factors Associated With Lifetime Depression Diagnosis Among U.S. Adolescents: A Cross-Sectional Analysis of the 2023–2024 National Survey of Children’s Health*.

The goal of this study was to identify which family, lifestyle, and community factors were most strongly associated with lower odds of depression among U.S. adolescents.

## How to Run the Code

Python 3.10 or newer is recommended. Before running the analysis, download the combined 2023–2024 NSCH dataset from CAHMI/DRC and install the required Python libraries.

```sh
pip install -r requirements.txt
python analysis.py "2023-2024_NSCH_Topical_CAHMI_DRC(2).csv" --out results
python figures.py --results results
```

The runtime of the full analysis may take a few minutes.

A Google Colab notebook is also included for users who prefer to run the analysis online. Upload the Python files and dataset privately to the Colab runtime.

The individual-level dataset is not included in this repository because of the data-use agreement. Please do not upload or redistribute the dataset through GitHub.

## Methods

The primary analysis included 36,139 adolescents with complete data. We used survey-weighted logistic regression to examine the relationship between 15 potential protective factors and lifetime depression diagnosis.

The analysis accounted for the survey design, including stratification, household-level clustering, and combined child weights. Observations outside the study population were retained in the sampling frame for variance estimation.

Additional analyses included:

- False discovery rate (FDR) correction for multiple comparisons
- Adjustment for Hispanic ethnicity
- Categorical analysis of protective factors
- Analysis of current depression diagnosis
- Multiple imputation using six poverty imputations
- Predicted probabilities
- Exploratory interaction tests
- Variance inflation factor (VIF) analysis
- Comparison with the original HC1 covariance models

FDR correction was performed separately for the 15 primary exposure tests, 15 categorical tests, and 30 exploratory interaction tests. Missing predictors other than poverty were not imputed.

## Verification and Limitations

The reconstructed code was tested using the original dataset and reproduced the following sample sizes:

- Total survey records: 106,537
- Eligible adolescents: 40,357
- Adolescents with valid depression outcomes: 40,132
- Complete cases for the primary analysis: 36,139

The primary regression models and several additional analyses reproduced the original saved results.

However, some parts of the analysis could not be fully verified because of execution time limits. These include the exploratory interaction tests and VIF analysis.

The original aggregate results are included in the `reference_results` folder for comparison. These are archived results rather than newly generated outputs.

Independent verification using the R survey package has not yet been completed.

## Manuscript Update (December 2026)

The updated manuscript contains four tables and one forest plot. The underlying statistical models have not changed.

To generate the manuscript tables and forest plot, run:

```sh
python manuscript_tables.py --results results
python figures.py --results results
```

The updated code reproduced the primary regression, descriptive statistics, ethnicity-adjusted models, current depression models, categorical models, screen-time analysis, missingness analysis, selection analysis, and predicted probabilities.

The pooled poverty estimates and five reported confidence intervals also matched the manuscript at the reported level of precision. Small differences in some p-values and confidence intervals remain because of differences in the pooling method.

The forest plot displays the same analytical results but may differ slightly in appearance from the manuscript figure.

Additional exploratory results are included in this repository for transparency.

## Authors

Justin J.K. Lau — Manhasset Secondary School

Ansh Soni — Department of Psychology, University of Pennsylvania
