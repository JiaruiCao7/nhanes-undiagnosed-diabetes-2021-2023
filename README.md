# How well can routine measures flag elevated HbA1c?

**NHANES August 2021–August 2023 · Group 1, BMI5109 · National University of Singapore**

Our group used nine non-glycaemic predictors to identify adults with HbA1c ≥ 6.5% who passed our questionnaire and pregnancy exclusions. We also examined how the weighted proportion varied by age, sex, insurance and income.

When I revisited the analysis, I wanted to check one detail. If XGBoost ranked first on average precision in the submitted results, would it still rank first if the same adults were split differently?

**The ranking changed.** Random forest had the highest mean fold AP in two repeats and XGBoost in three. Across the five repeats, their averages differed by 0.0016. Logistic regression had the highest mean ROC-AUC and precision. At the chosen operating points, only about 5–6% of the people flagged by each model met the HbA1c criterion after weighting.

[Ten-page report](docs/nhanes_screening.pdf) · [Read on GitHub](docs/nhanes_screening.md)

[Audit and corrections](docs/audit.md) · [Five-repeat summary](results/audit/summary.csv) · [All runs](results/audit/repeat.csv) · [Survey results](results/aim2/Table_Aim2_final.csv)

![Average precision across five seeds. Random forest and XGBoost exchange the lead on mean fold AP. Pooled AP gives a different ordering.](results/audit/stability.svg)

## What the models measured

The primary cohort includes **5,026 adults and 126 positive screens**. The weighted screen-positive proportion was **2.20%** (design-based 95% CI 1.76–2.73%). This estimate applies to the restricted study population. A single HbA1c result does not establish a confirmed diagnosis. The models use contemporaneous measurements, including two lipid tests, and do not predict future onset.

| Model | Mean fold AP | Mean fold ROC-AUC | Pooled AP | Sensitivity | Specificity | Precision |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Logistic regression | 0.125 | 0.839 | 0.100 | 81.6% | 71.6% | 6.1% |
| Random forest | 0.142 | 0.818 | 0.100 | 81.9% | 64.5% | 4.9% |
| XGBoost | 0.141 | 0.831 | 0.109 | 81.0% | 68.5% | 5.5% |

Each entry averages five runs on the same participants. Within each run the first two metrics average the five outer folds equally. The other metrics use all held-out predictions together. Each outer fold has its own threshold, selected on inner validation data to target 80% sensitivity. These repeats measure sensitivity to the split and model seed. They do not supply independent samples, design-based performance intervals or external validation.

## What changed after the group submission?

- I checked the merged adult IDs, nine predictors, label, questionnaire routing and survey fields against nine of the 24 original XPT files. I kept the group cohort for comparison. Including nine additional documented questionnaire skips moved the weighted estimate from 2.1955% to 2.2014%.
- I replaced the affected shuffled group splitter with a seeded allocation of whole primary sampling units (PSUs). The original split kept PSUs separate, but its class balancing was unreliable.
- Recomputing metrics from the archived predictions confirmed the original APs. Retraining on those same folds reproduced logistic regression and random forest. XGBoost gave 0.126 mean AP against 0.141 in the archive. The cause remains unresolved.
- The R analysis now builds the design on all 6,750 positive-weight GHB records before restricting it to the eligible adults. The original survey estimates, intervals, adjusted odds ratios and Rao–Scott tests reproduced.

The [original group files](https://github.com/JiaruiCao7/nhanes-undiagnosed-diabetes-2021-2023/tree/705279d8cf47c42a861b1ab28ee2943d63a9ad26) remain available. The tracked files directly in results/aim1 and results/aim2 are the submission archive. The new validation tables are in [results/audit](results/audit). Avoid mixing rows or figures from different runs.

## Reproduce the analysis

Run from the repository root in a fresh Python 3.12 environment. Both input CSVs and all raw files are already present.

```bash
python -m pip install -r requirements.txt pytest
python -m pytest -q
python scripts/nhanes_hba1c_pycharm.py
```

The last command creates a timestamped directory under results/aim1. Use the printed path to inspect the predictions, thresholds, cohort flow and source audit. Options include `--routing-sensitivity`, `--legacy-splits` and `--seed 2027`. The `--quick` option only checks execution.

To regenerate the five primary repeats, one routing analysis and one historical split comparison, then rebuild the chart and summary, run both commands below. They overwrite the aggregate files in results/audit.

```bash
python scripts/repeat.py
python scripts/summarise.py
```

For the survey analysis, install R and the R package `survey`. Keep the same Python environment active. The default uses the submitted membership file after checking it against the raw eligibility rules.

```bash
Rscript scripts/aim2_survey_analysis.R
```

To use a new run, supply its cohort_membership.csv as the first argument. Optional second and third arguments select the verified CSV and output parent. The R bridge reads the raw directory beside that CSV. Set `NHANES_PYTHON` to the Python executable if needed. Pass the printed R output directory to `Rscript scripts/make_figure_aim2.R` to draw the matching figure.

[Automated verification](.github/workflows/reproduce.yml) runs one full 5 × 3 validation, compares it with the stored seed-2026 metrics, passes its membership to R, checks the survey tables and builds the figure.
