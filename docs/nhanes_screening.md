<!-- HEALTH DATA SCIENCE    ·    NHANES / JiaruiCao7/nhanes-undiagnosed-diabetes-2021-2023 / f43b8cef0a94d04a285bf0fdaa5844619359b404 -->

<!-- BMI5109    /    GROUP STUDY AND FOLLOW-UP -->

# Would XGBoost still come first?

*Jiarui Cao · 18 December 2026 · [Analysis version f43b8ce](https://github.com/JiaruiCao7/nhanes-undiagnosed-diabetes-2021-2023/tree/f43b8cef0a94d04a285bf0fdaa5844619359b404)*

> XGBoost had the highest mean fold average precision in our NHANES group submission at NUS. I wanted to know how much that answer depended on who ended up in the same test fold.

We used the August 2021–August 2023 US National Health and Nutrition Examination Survey. Among 5,026 adults who met our criteria, 126 had a measured HbA1c of at least 6.5%. We asked how well nine other measurements and questionnaire fields could identify them.

I repeated the comparison five times with the same adults. XGBoost came first three times on mean fold average precision (AP). Random forest came first twice. When I averaged the five scores, the forest was ahead by 0.0016.

| Model | Mean fold AP | Mean fold AUC | Sensitivity | Precision |
| --- | ---: | ---: | ---: | ---: |
| Logistic regression | 0.1251 | 0.8389 | 81.6% | 6.07% |
| Random forest | 0.1421 | 0.8179 | 81.9% | 4.92% |
| XGBoost | 0.1406 | 0.8315 | 81.0% | 5.45% |

*Each entry averages the five revised runs. AUC refers to the area under the ROC curve. Sensitivity and precision use survey-weighted held-out predictions at thresholds chosen inside each training set.*

### What would a flag mean?

If I took 100 people flagged by logistic regression, I’d expect roughly six to meet the HbA1c criterion under this comparison. The weighted proportion in the eligible population was about two in 100. The difference matters, and so do the follow-up checks for everyone else.

This is a same-visit screening question. The predictors include two cholesterol tests. We have one HbA1c measurement per participant and no later outcome here. I’d describe what the models identified as an elevated reading. The data can’t tell me who would receive a confirmed diagnosis or develop diabetes later.

### What belongs to which analysis?

Our group compared the models and estimated subgroup proportions. I’ve kept those results intact. This report follows my checks of the source files, the archived predictions and the revised splits. The last two sections return to the survey estimates and show how to rerun each part.

[Group archive](https://github.com/JiaruiCao7/nhanes-undiagnosed-diabetes-2021-2023/tree/705279d8cf47c42a861b1ab28ee2943d63a9ad26) · [Audit](../docs/audit.md) · [Five repeats](../results/audit/summary.csv) · [Survey table](../results/aim2/Table_Aim2_final.csv)

---

<!-- COHORT    /    THE DENOMINATOR -->

## How did 11,933 records become 5,026?

> I could account for 6,002 adults with a measured HbA1c and a positive blood-sample weight. The merged file started with 6,001. I went back to the questionnaire for the missing row.

One adult had code 9 for DIQ010, the question about a previous diabetes diagnosis. The merge retained codes 1, 2 and 3. That explains the first difference. The eligibility checks then remove people in a fixed order, so each excluded person is counted once.

| Step in the check | Removed | Remaining |
| --- | ---: | ---: |
| Demographic records | — | 11,933 |
| Aged at least 18 | 3,780 | 8,153 |
| Positive phlebotomy weight | 2,124 | 6,029 |
| Measured HbA1c | 27 | 6,002 |
| DIQ010 in 1, 2, 3 | 1 | 6,001 |
| Exclude reported diabetes | 820 | 5,181 |
| Reported treatment or unknown medication answer | 86 | 5,095 |
| Conservative questionnaire exclusions | 11 | 5,084 |
| **Pregnancy rules in the release group** | 58 | 5,026 |

*The last step removes 37 known pregnancies and 21 unknown statuses. Public pregnancy status is restricted to women aged 20–44. Records outside that group can still have missing status.*

### Why I checked the weights before filtering

The blood-test file has 7,199 rows across ages. In the XPT reader, 449 zeros can appear as tiny positive numbers around 5.4e−79. A literal test for a weight greater than zero would count them. I checked the codebook counts and the gap to the first positive weight, then set magnitudes below 1e−60 to zero for this field.

That left 6,750 positive-weight records for the survey design. The 449 rows also lacked HbA1c, so this check didn’t change the final adult cohort. I use the full design before restricting it to the study group.

### Where I drew the boundary

The primary sample retains 170 eligible borderline responses. A skipped treatment question doesn’t rule out all medication use. I kept the group’s criteria so I could compare its predictions with a rerun on the same people.

[Source reconstruction](../scripts/source_audit.py) · [Eligibility flow](../results/aim1/cohort_flow.csv) · [GHB codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/GHB_L.htm) · [Questionnaire](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/DIQ_L.htm)

---

<!-- DATA CHECKS    /    NINE INPUTS -->

## When is a blank answer expected?

> Nine people answered “don’t know” to the prediabetes question. Their medication field was blank. The questionnaire tells me why they never got that next question.

For adults reporting no diabetes, the oral medication question depends on a yes answer to DIQ160. Nine unknown answers therefore explain nine skips. Two other people had no DIQ160 response recorded. I left those two out under both versions.

| Eligibility rule | Adults | At threshold | Weighted share |
| --- | ---: | ---: | ---: |
| **Group rule, retained as primary** | 5,026 | 126 | 2.1955% |
| Include nine documented skips | 5,035 | 127 | 2.2014% |

The change was 0.0059 percentage points. The alternative run also moved sampling units between folds. If its AP changes, I can’t assign the difference to those nine people alone.

### What I checked against the source files

I matched IDs, values and missingness in nine of the 24 XPT modules. Together they cover the predictors below, the response, the survey design and eligibility fields. The check says nothing about unrelated columns in the merged file.

| Input | Source or calculation | Missing |
| --- | ---: | ---: |
| Age and sex | DEMO | 0 each |
| Income-to-poverty ratio | DEMO | 639 |
| Waist-to-height ratio | BMX, four decimals | 202 |
| Systolic blood pressure | BPXO, mean of available readings | 157 |
| HDL and total cholesterol | HDL and TCHOL | 233 each |
| Health insurance | HIQ, binary indicator | 12 |
| Smoking status | SMQ, three categories | 8 |

*Counts are in the primary cohort. Missing fields can occur together. The “never” smoking label in the CSV means fewer than 100 lifetime cigarettes.*

### What went into the prediction?

I used a list of nine allowed inputs. Sex contributes one encoded column and smoking contributes two, giving ten columns after encoding. I kept HbA1c and diagnosis questions out of the predictors. In each training partition the code fits median imputation and scaling for numeric fields, including the insurance indicator. It uses the most frequent category and one-hot encoding for sex and smoking.

[Questionnaire rules](../docs/audit.md) · [Field checks](../scripts/source_audit.py) · [Encoded columns](../results/aim1/predictor_columns.csv) · [Alternative run](../results/audit/repeat.csv)

---

<!-- VALIDATION    /    WHO STAYS TOGETHER -->

## Why keep a sampling unit together?

> Each person should appear once in the held-out results for a model. I also wanted everyone from the same survey sampling unit to appear on the same side of each split.

A primary sampling unit (PSU) here is identified by its masked number together with its stratum. There are 30 such pairs across 15 strata. The earlier split kept them intact, but shuffling in the original splitter could misalign the group labels and the counts used for balancing.

### How I checked the revised split

For each partition I try 512 seeded ways of assigning whole PSUs. I compare each fold with its share of four totals. Those are people, positive screens, survey weight and positive-screen weight. Both outcomes must be present. The assignment minimises the mean squared relative deviation among the candidates. I don’t use model scores to choose it.

| Outer test fold, seed 2026 | PSUs | Adults | Positive | Share of weight |
| --- | ---: | ---: | ---: | ---: |
| 1 | 6 | 957 | 29 | 21.39% |
| 2 | 6 | 1,013 | 22 | 19.36% |
| 3 | 6 | 961 | 24 | 20.65% |
| 4 | 6 | 991 | 27 | 20.71% |
| 5 | 6 | 1,104 | 24 | 17.89% |
| **Total** | 30 | 5,026 | 126 | 100% |

*The first fold leaves 4,069 adults and 97 positives for training. Displayed weight shares can differ from 100% in total through rounding.*

### What happens inside each training set?

The other 24 PSUs form three inner validation folds of eight. I fit preprocessing again inside each split. I rescale training weights to average one and leave their ratios intact. Each model gets the same partitions, with no extra class weights or oversampling.

Logistic regression tries C of 0.1 and 1. The forest tries depth and minimum leaf size pairs (3, 20) and (5, 30). XGBoost tries depth and minimum child weight pairs (2, 5) and (3, 10). Each tree model uses 150 trees in a full run.

I take the setting with the higher mean inner AP and use its held-out inner scores to choose a threshold. Only then do I fit on all outer training records and score the untouched fold.

[Split and fit code](../scripts/nhanes_hba1c_pycharm.py) · [Integrity tests](../tests/test_integrity.py) · [Splitter issue](https://github.com/scikit-learn/scikit-learn/issues/32478)

---

<!-- REPRODUCIBILITY    /    THREE COMPARISONS -->

## Did I reproduce the original result?

> I got 0.1412 for XGBoost from the saved predictions. When I trained it again on the original folds, I got 0.1261. Both numbers matter.

I first checked that every adult had one held-out prediction per model, that the weights and outcomes matched the cohort, and that each flag agreed with its stored probability and threshold. I then recalculated AP within each fold and averaged the five scores.

| Mean fold AP | Saved predictions | Same folds, refit | New folds, 2026 |
| --- | ---: | ---: | ---: |
| Logistic regression | 0.1231 | 0.1231 | 0.1292 |
| Random forest | 0.1355 | 0.1355 | 0.1475 |
| **XGBoost** | 0.1412 | 0.1261 | 0.1413 |

*Each column answers a separate question. The first checks the arithmetic, the second retrains on the historical allocation and the third runs the revised design.*

### How I can get the old score without training

For the archived XGBoost rows, the five weighted APs run from about 0.063 to 0.207. Giving each fold equal weight gives the original headline number.

```python
import pandas as pd
from sklearn.metrics import average_precision_score as ap
rows = pd.read_csv("results/aim1/oof_predictions.csv")
x = rows[rows.combination == "xgb"]
scores = [ap(g.y, g.probability, sample_weight=g.survey_weight)
          for _, g in x.groupby("fold")]
print(sum(scores) / len(scores))
```

### What I still can’t explain

The first outer fold selected different XGBoost settings in the historical refit. Across the five folds, 192 threshold decisions changed in the audit. The archived run used Python 3.14 and the audit used 3.12. Both standard and CPU-only XGBoost 3.4.1 gave 0.1261 in the audit. Those observations leave the cause open.

The new allocation happens to give 0.1413, very close to 0.1412. I’d still report the historical refit discrepancy. The new result comes from a different comparison.

[Archived scores](../results/aim1/comparison.csv) · [Fold details](../results/aim1/fold_metrics.csv) · [Refits](../results/audit/repeat.csv) · [Audit notes](../docs/audit.md)

---

<!-- RANKING    /    FIVE REPEATS -->

## How can the runner-up have the higher mean?

> The forest’s lead in the second run was 0.0124. XGBoost’s lead in the fifth was less than 0.001. Counting wins treats them as equal.

| Seed | Logistic | Forest | XGBoost | Forest minus XGBoost |
| --- | ---: | ---: | ---: | ---: |
| 2026 | 0.1292 | 0.1475 | 0.1413 | +0.0062 |
| 2027 | 0.1331 | 0.1654 | 0.1530 | +0.0124 |
| 2028 | 0.1201 | 0.1297 | 0.1344 | −0.0046 |
| 2029 | 0.1151 | 0.1383 | 0.1435 | −0.0052 |
| 2030 | 0.1281 | 0.1297 | 0.1307 | −0.0010 |
| **Mean fold AP** | 0.1251 | 0.1421 | 0.1406 | +0.0016 |

*I calculate differences before rounding. Each seed changes the PSU allocation and stochastic model seeds together. The numbers identify the random seeds.*

![The mean-fold and pooled AP rankings differ over five runs.](figures/ranking.png)

*The green squares are random forest, orange triangles XGBoost and blue circles logistic regression. Both charts use the same five seeds and vertical scale.*

### What changes when I pool the predictions?

AP adds up precision at successive cut-offs, weighting each term by the gain in recall. On the left I calculate it within each fold and average five numbers. On the right I rank all held-out scores together. Now a score from one fitted model can outrank a score from another fold’s fit.

Across the five runs, pooled AP averaged 0.1086 for XGBoost, 0.1004 for the forest and 0.1000 for logistic regression. The preferred model depends on how the comparison is defined. These repeats reuse the same 126 positive screens, so I wouldn’t treat them as five independent studies.

[Repetition code](../scripts/repeat.py) · [Per-run metrics](../results/audit/repeat.csv) · [Aggregation code](../scripts/summarise.py) · [Summary](../results/audit/summary.csv)

---

<!-- THRESHOLDS    /    WHO GETS FLAGGED -->

## How many people would I flag to find 180?

> At the chosen operating points, logistic regression and the forest would each flag about 180 people who meet the threshold in a group of 10,000. The forest would also flag roughly 700 more people below it.

I took the largest threshold that still reached 80% weighted sensitivity on the inner held-out scores. Each outer fold gets its own threshold. On new records the sensitivity can land above or below 80%. The number was a target for comparing models.

| Five-run mean | Sensitivity | Specificity | Precision | Mean fold AUC |
| --- | ---: | ---: | ---: | ---: |
| **Logistic regression** | 81.60% | 71.62% | 6.07% | 0.839 |
| Random forest | 81.90% | 64.48% | 4.92% | 0.818 |
| XGBoost | 80.95% | 68.46% | 5.45% | 0.831 |

### Put the three models on the same denominator

Suppose 10,000 people had the same weighted screen-positive proportion as the eligible survey group. I’d expect 219.55 to meet the threshold. For logistic regression I multiply that by 0.8160, then multiply the remaining 9,780.45 by 1 − 0.7162.

| Approximate counts | Flagged, high HbA1c | Flagged, below | Missed, high |
| --- | ---: | ---: | ---: |
| Logistic regression | 179 | 2,776 | 40 |
| Random forest | 180 | 3,474 | 40 |
| XGBoost | 178 | 3,085 | 42 |

*Illustration using unrounded mean rates. Cells are rounded separately. A ratio calculated from these averages can differ slightly from mean run-level precision. These are illustrative counts, separate from the survey records.*

### Why I keep both 6.07% and 2.20% in view

Of those flagged by logistic regression, around 6% met the criterion, compared with 2.20% in the weighted study group. I’d expect to find a higher proportion among those flagged, but most would still fall below the threshold.

AUC describes the ordering of positive and negative scores. It doesn’t tell me how many follow-up tests the chosen cut-off would generate. I’d need a separate population, a practical comparator and evidence about the costs of missed and unnecessary checks before suggesting a screening policy.

[Operating points](../results/audit/summary.csv) · [Threshold selection](../scripts/nhanes_hba1c_pycharm.py) · [Weighted prevalence](../results/aim2/prevalence_by_group.csv)

---

<!-- SURVEY DESIGN    /    POPULATION SHARES -->

## Why do 126 out of 5,026 give me 2.20%?

> Dividing the two counts gives 2.51%. For the survey estimate, each participant represents a different number of people.

I sum the phlebotomy weights of the 126 positive screens and divide by the total weight of all eligible adults. This gives 2.1955%, with a design-based 95% interval of 1.76% to 2.73%. The denominator represents the restricted study population.

```text
Unweighted   number at or above 6.5%   / number eligible
Weighted     sum(weight * indicator)   / sum(weight) over eligible adults
```

### Why the R analysis starts before the exclusions

The survey design uses 6,750 positive-weight blood-test records with 15 strata and 30 masked PSUs. I define the eligible adults as a domain within that design. The survey package estimates each proportion with a logit-based interval. Training a classifier with case weights alone wouldn’t provide these intervals.

| Group | Adults | At threshold | Weighted share | 95% interval |
| --- | ---: | ---: | ---: | ---: |
| 18–39 years | 1,580 | 12 | 0.72% | 0.45–1.17% |
| 40–59 years | 1,414 | 40 | 2.79% | 2.04–3.83% |
| 60 years and above | 2,032 | 74 | 3.71% | 2.88–4.77% |
| Female | 2,763 | 59 | 1.87% | 1.44–2.42% |
| Male | 2,263 | 67 | 2.53% | 1.78–3.59% |
| Insured | 4,554 | 108 | 2.05% | 1.61–2.61% |
| Uninsured | 460 | 17 | 3.35% | 1.92–5.77% |
| Income ratio at least 2 | 2,889 | 62 | 1.81% | 1.30–2.50% |
| Income ratio below 2 | 1,498 | 50 | 3.06% | 2.12–4.40% |
| Income missing | 639 | 14 | 2.09% | 0.80–5.33% |

*Age, sex, insurance and income are separate breakdowns. An adult appears in several rows. Insurance is missing for 12 adults, including one positive screen.*

The uninsured group had 17 positive screens. Its estimate of 3.35% comes with a wider interval than the insured group’s. I’d keep those counts and intervals beside the percentages whenever comparing the two.

[Survey design](../scripts/aim2_survey_analysis.R) · [Design inputs](../scripts/survey_input.py) · [Full estimates](../results/aim2/prevalence_by_group.csv) · [Variance guidance](https://wwwn.cdc.gov/nchs/nhanes/tutorials/varianceestimation.aspx)

---

<!-- ASSOCIATIONS    /    A DIFFERENT MODEL -->

## Which comparison does the p-value belong to?

> The income row has a p-value of 0.019 in the group table and 0.011 in the regression output. They answer different questions.

The Rao–Scott test compares the two reported income groups without adjusting for the other predictors. I leave out 639 people whose income was missing for that test. The survey regression retains a category for missing income, adjusts for age group, sex and insurance, and excludes the 12 missing insurance responses. That leaves 5,014 adults and 125 positive screens.

![Adjusted odds ratios and 95 per cent confidence intervals, with a reference line at one.](figures/adjusted_odds.png)

*Adjusted odds ratios on a log scale with 95% confidence intervals. Both income rows compare against a ratio of at least two. The vertical line marks equal odds.*

### What changes after adjustment?

At the same modelled age group, sex and insurance status, the estimated odds for the lower income group were 1.83 times those for the higher group (95% interval 1.19 to 2.80). This is an odds comparison. The raw difference in weighted proportions was about 1.25 percentage points.

The oldest group had 6.59 times the adjusted odds of the youngest (4.19 to 10.37). For the uninsured comparison the interval ran from 0.89 to 3.61. It includes one and also allows a sizeable increase. I’d hesitate to call the two groups alike.

| Unadjusted survey test | Age | Sex | Insurance | Reported income |
| --- | ---: | ---: | ---: | ---: |
| Rao–Scott p-value | <0.001 | 0.177 | 0.111 | 0.019 |

### Why I keep this model separate

This regression describes cross-sectional associations within a survey design. The nine-input classifier asks how well held-out scores rank people. A useful predictor can add little to an adjusted association, and neither analysis tells me what would happen if someone’s income or insurance changed.

[Survey tests](../results/aim2/rao_scott_tests.csv) · [Adjusted odds](../results/aim2/regression_model.csv) · [Combined table](../results/aim2/Table_Aim2_final.csv) · [R code](../scripts/aim2_survey_analysis.R)

---

<!-- REPRODUCTION    /    FILES AND CHECKS -->

## Which results should I compare on a rerun?

> I’d start by checking the 5,026 IDs. The same row count could still hide a different group of people.

I keep our submitted estimates directly under results/aim1 and results/aim2. New validation runs go into their own directories. The five-run tables live under results/audit. Only rows marked primary in repeat.csv enter the summary. The routing and historical runs test different decisions.

### Check the archive and run one full comparison

Use Python 3.12 in a fresh environment from the repository root. The input files are included. The tests check eligibility, altered source fields, whole PSU assignments, tied thresholds and the archived predictions. The third command writes one new run and prints its directory.

```bash
python -m pip install -r requirements.txt pytest
python -m pytest -q
python scripts/nhanes_hba1c_pycharm.py --seed 2026
```

For this seed I’d expect 29, 22, 24, 27 and 24 positive screens in the five outer test folds, in order. The mean fold APs should be about 0.1292 for logistic regression, 0.1475 for random forest and 0.1413 for XGBoost. The quick option uses a smaller design and serves only as a code check.

### Repeat the five seeds and two sensitivity runs

```bash
python scripts/repeat.py
python scripts/summarise.py
```

These commands overwrite the local audit summaries. Keep a copy if you want to compare outputs. The historical split needs the pinned scikit-learn version. The script discards individual validation files after summarising each run.

### Rebuild the survey table

With R and the survey package installed, keep the Python environment active. The default checks the submitted membership against the source rules, rebuilds the design and writes the estimates to a new directory. To use a fresh run, pass its membership CSV as the first argument.

```bash
Rscript scripts/aim2_survey_analysis.R
```

I’d check the design size, weighted proportion and regression denominator separately. For predictive performance I still have five ways of dividing one dataset. A genuinely new sample would answer a question that more random seeds can’t.

[Environment](../requirements.txt) · [Integrity checks](../tests/test_integrity.py) · [Survey checks](../tests/check_survey.R) · [Workflow](../.github/workflows/reproduce.yml) · [Audit and sources](../docs/audit.md)
