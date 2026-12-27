# NSCH 2023–2024 reviewer revision

This archive contains the executed reviewer-requested Python analysis and aggregate results; no individual child records are redistributed. The earlier repository's code was reconstructed. This revision implements the original primary specification using explicit weighted score equations and a stratified household-score sandwich covariance and reproduces its five estimates to published precision. It adds a three-category multinomial model, matched ascertainment adjustments, detailed missingness, a missing-predictor imputation sensitivity, and exploratory alternatives.

## Run locally

Use Python 3.12.16 with the packages in requirements.txt. Obtain the CAHMI 2023–2024 combined indicator CSV privately under its data-use agreement.

```bash
python -m venv .venv
# macOS/Linux: source .venv/bin/activate
# Windows: .venv\Scripts\activate
pip install -r requirements.txt
python reanalysis.py "2023-2024_NSCH_Topical_CAHMI_DRC(2).csv" --out results_reproduced
```

The default run produces 20 imputations with three chained sweeps; it can take several minutes. The optional `--imputations 0` skips the missing-predictor sensitivity for a quick check (do not interpret that run as the final analysis). Do not publish the CSV or individual-level imputed data. Only aggregate outputs are written.

## Outputs

- primary.csv: all primary coefficients, ORs, design-adjusted CIs and exposure FDR q values.
- outcome_groups.csv / multinomial.csv: counts and weighted percentages, all three contrasts from the joint model and 45-test FDR adjustment.
- ascertainment.csv: same-sample original and expanded ORs and CIs, log-odds changes, and sample sizes.
- missingness.csv: raw and weighted missingness overall and by demographic/outcome groups.
- demographics.csv: distributions for all valid, included and excluded adolescents.
- ethnicity.csv / poverty_imputations.csv / predictor_imputation.csv: sensitivity model results.
- categorical.csv / categorical_joint.csv / screen_nonlinear.csv: categorical analysis and screen-time nonlinearity test.
- model1.csv / model2.csv / no_adversity.csv: nested and exploratory alternative specifications.
- metadata.json: verified sample sizes, survey design degrees of freedom, environment and imputation settings.

## Reproducibility and limitations

The survey design uses the full frame of 106,537 unique household PSUs in 102 strata, as directed by the CAHMI combined codebook. Records outside the eligible domain contribute zero scores to the full-frame centering. The with-replacement covariance uses a finite-stratum degrees-of-freedom adjustment, not a finite-population correction. Binary primary results were numerically checked against the earlier saved reference results. The newly implemented multinomial model and imputation method have not been independently cross-validated against a second survey software package; the design-informed donor imputation is a sensitivity analysis, not definitive correction for missingness. Independent survey-software validation remains a limitation.

## GitHub / Colab

This is the current reviewer-revision analysis for the revised manuscript. Use reanalysis.py rather than the earlier reconstructed analysis scripts or notebooks. Earlier repository code is historical and does not reproduce the full revised manuscript. An AI-assisted full repeat run reproduced all 15 original CSV outputs within numerical tolerance, including the 20-imputation results. A separate BFGS optimization and explicit stratum-wise covariance calculation reproduced the three nested models (largest absolute coefficient difference < 1.3e-8; largest SE difference < 2.3e-9). The CAHMI codebook categories and the first poverty imputation were checked; all 106,537 poverty categories matched FPL_I1. The streamlined manuscript and supplement omit standalone tables of the categorical, nested, pooled-poverty and no-adversity analyses; the complete results and verification records remain available in this archive. No analysis code or numerical outputs were changed. An anonymous peer-review manuscript should not include an author-identifying repository link.

This repository update includes the revised analysis and its aggregate outputs. In Colab upload the private CSV and reanalysis.py to the same session, then run `!pip install -r requirements.txt` if uploaded, followed by the same command using `!python`. Keep the dataset out of shared notebooks and public repository. The provided Colab launcher runs the new script.


## Repeat the numerical verification

The primary analysis code and original 15 CSV outputs are unchanged. A portable verification script uses the same data preparation as the main analysis but an alternative BFGS optimizer and explicitly summed stratum covariance. It is not an independent survey-software validation. The included outputs record an AI-assisted verification; they do not imply the authors personally ran it.

From the extracted archive, with the private CSV available locally:

```bash
python reanalysis.py "2023-2024_NSCH_Topical_CAHMI_DRC(2).csv" --out results_reproduced
python verify_analysis.py "2023-2024_NSCH_Topical_CAHMI_DRC(2).csv" --reproduced results_reproduced --out verification_reproduced
```

The first command runs all analyses (20 imputations by default). The second performs the independent numerical check, compares all 15 original CSV results (relative tolerance 1e-7, absolute tolerance 1e-10), and produces aggregate category counts. Without --reproduced it checks only the nested models and counts. The included verification folder contains the actual log and three CSVs: nested_model_check.csv, repeat_run_comparison.csv, and screen_time_counts.csv. Screen-time counts are unweighted and use the same 36,139 complete cases. The <1-hour reference group contains 1,175 adolescents. No individual-level data are included.

## Streamlined manuscript
The manuscript emphasizes the primary model, three-group comparisons, matched-sample diagnosis/reporting checks, missingness, ethnicity and missing-predictor imputation. The optional analyses remain here for transparency and reproducibility. This revision is editorial; it does not represent a new analysis run.


## Data access and attribution

Request your own authorized CAHMI indicator dataset from https://www.childhealthdata.org/dataset. The dataset is the combined 2023–2024 National Survey of Children's Health indicator dataset, assembled by the Child and Adolescent Health Measurement Initiative (CAHMI) Data Resource Center for Child and Adolescent Health, supported by Cooperative Agreement U59MC27866 from HRSA's Maternal and Child Health Bureau. The official codebook and dataset citation instructions are at https://www.childhealthdata.org/help/dataset/2023-2024-combined-nsch-dataset---codebook-instruction. The survey data source is HRSA MCHB, National Survey of Children's Health: https://mchb.hrsa.gov/data/national-surveys. Users must obtain their own copy and comply with the data-use agreement. No individual-level survey data are included.

The two detailed aggregate files, demographics.csv and missingness.csv, contain small aggregate counts in some categories. Before public release, the authors should check applicable disclosure and data-use requirements. Reference results are aggregate statistical outputs rather than person-level records. Keep the original survey CSV and generated record-level data private. Never upload them through the GitHub web interface, even if a .gitignore file is present.
