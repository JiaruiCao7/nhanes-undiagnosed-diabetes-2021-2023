# Audit of the NHANES group analysis

The group study had two separate questions. How well could a model rank adults by the chance of a positive screen? How common was that screen in each survey subgroup? I checked the data shared by both analyses before revisiting either result.

## 1. Reconstructing the denominator

| Check in order | Remaining |
| --- | ---: |
| DEMO records | 11,933 |
| Age at least 18 | 8,153 |
| Positive phlebotomy weight in GHB | 6,029 |
| Observed HbA1c | 6,002 |
| DIQ010 equal to 1, 2 or 3 | 6,001 |
| Exclude 820 reporting diabetes | 5,181 |
| Exclude 85 reporting treatment and one unknown medication answer | 5,095 |
| Exclude nine unknown prediabetes responses and two unexplained missing responses | 5,084 |
| Exclude 37 known pregnancies and 21 unknown statuses in the release group | 5,026 |

The extra adult with a measured HbA1c had DIQ010 = 9. That accounts for the difference between 6,002 and the 6,001 merged records. The [source check](../scripts/source_audit.py) requires the exact ID set and compares missing values as well as observed values. It validates the fields used here, not every column or every file in the original merge.

[CDC’s GHB codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/GHB_L.htm) specifies WTPH2YR. In this XPT reader, 449 recorded zeros appear as values near 5.4 × 10⁻⁷⁹. A literal greater-than-zero check would incorrectly retain them. The loader checks the published counts and positive range before constructing the 6,750-record design. These 449 records have no HbA1c result and did not enter the original adult analysis.

| Predictor | Raw reconstruction |
| --- | --- |
| Age, sex, family income-to-poverty ratio | [DEMO](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/DEMO_L.htm) RIDAGEYR, RIAGENDR, INDFMPIR |
| Waist-to-height ratio | [BMX](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/BMX_L.htm) BMXWAIST / BMXHT, four decimal places |
| Systolic blood pressure | [BPXO](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/BPXO_L.htm) mean of available BPXOSY1–3, two decimal places |
| HDL and total cholesterol | [HDL](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/HDL_L.htm) LBDHDD and [TCHOL](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/TCHOL_L.htm) LBXTC |
| Insurance | [HIQ](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/HIQ_L.htm) HIQ011 1/2 mapped to 1/0, other responses missing |
| Smoking | [SMQ](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/SMQ_L.htm) SMQ020 = 2 means fewer than 100 lifetime cigarettes. Among those answering yes, SMQ040 = 3 means former and 1/2 means current. |

All nine inputs matched after applying the original rounding rules. The stored smoking label “never” means below the questionnaire threshold and can include people who have smoked.

## 2. Which missing answers are expected?

[DIQ check items 159 and 065](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/DIQ_L.htm) explain why blank treatment answers need context. Insulin is skipped outside the diagnosed group. For adults reporting no diabetes, the oral medication question is asked if DIQ160 is yes. Nine respondents answered “don’t know” to DIQ160. Their missing DIQ070 was an expected skip. The two other records had DIQ160 itself missing, so I left their routing unresolved.

I retained the conservative group exclusion as the primary comparison. The alternative adds nine adults, including one positive screen, giving 127/5,035 and a weighted 2.2014%. The primary result was 126/5,026 and 2.1955%. The alternative model run also reallocates PSUs, so its performance difference cannot be attributed solely to those nine records.

The study retains eligible borderline responses. Absence of a reported treatment does not exclude every glucose-lowering drug. Public RIDEXPRG status is available only for women aged 20–44. Pregnancy outside this range cannot be ruled out. The outcome is a single HbA1c ≥ 6.5% within these restrictions. [NIDDK discusses confirmation](https://www.niddk.nih.gov/health-information/diagnostic-tests/a1c-test) and limitations of HbA1c. The original variable name diabetes_undiagnosed is retained for file compatibility.

## 3. Predictions and validation

I checked participant IDs, fold membership, source labels, survey weights, reference risks, classifications and reconstructed AP, ROC-AUC and confusion counts from the archived out-of-fold records. Every participant has one held-out record per model. No PSU crosses outer folds. The nine-variable whitelist excludes HbA1c, the outcome and diagnostic questionnaire fields. Median/mode imputation, scaling and encoding are fitted within the relevant training partition. Tuning and threshold selection use inner held-out probabilities only.

### Why the split changed

The original scikit-learn 1.7.2 implementation shuffles group class counts without applying the same permutation to group IDs. I checked the installed source against [scikit-learn issue 32478](https://github.com/scikit-learn/scikit-learn/issues/32478). This affects stratification without demonstrating train/test leakage.

The revised split uses the combination of stratum and masked PSU. For each partition, 512 seeded candidate allocations keep group counts as equal as possible. The objective is the mean squared relative deviation from the per-fold target for sample count, positive count, total weight and positive weight. Each target equals its total divided by the number of folds. Both outcomes must be present. This is a balancing heuristic. No model score enters the allocation. Inner folds use only outer-training records. Thirty PSUs give six per outer fold and eight per inner validation fold.

### What reproduced?

| Mean fold AP | Archived scores | Retrained on historical folds | Revised split, seed 2026 |
| --- | ---: | ---: | ---: |
| Logistic regression | 0.1231 | 0.1231 | 0.1292 |
| Random forest | 0.1355 | 0.1355 | 0.1475 |
| XGBoost | 0.1412 | 0.1261 | 0.1413 |

The original run records Python 3.14.0. The audit used Python 3.12 with the same five named model and data package versions. Both standard and CPU-only XGBoost 3.4.1 gave 0.1261 on the historical folds here. The first outer fold selected a different XGBoost configuration. Across the five folds, 192 XGBoost threshold decisions changed. This establishes a reproducibility gap. The available records cannot establish its cause. A similar number under a new split does not reproduce the historical model.

### Interpreting the repeats

The [run table](../results/audit/repeat.csv) separates primary, routing and historical split runs. Each primary seed from 2026 to 2030 changes the splits and stochastic model seeds together. Within a run, models share folds. Survey weights are rescaled to mean one for fitting and used for evaluation. No oversampling or additional class weights are applied. Two configurations per model compete on mean inner-fold AP. The largest inner out-of-fold threshold reaching weighted sensitivity of 80% determines each outer operating point.

Average precision (AP) summarises the ranking using precision at successive recall increments. Averaging it across folds and computing it once across pooled predictions answer different questions. The pooled version also compares scores from separately fitted models. Neither is accuracy. The Brier skill reference is each outer training set’s weighted outcome fraction. Sensitivity and precision describe performance at the selected thresholds. A mean precision of 6.1% for logistic regression leaves many false positives even with a ROC-AUC near 0.84.

The five repeats reuse participants. Their spread is descriptive. There are only 126 observed positive screens, no external test cohort and no design-based performance confidence intervals. The study does not establish a clinically usable threshold or a superior algorithm.

## 4. Survey estimates

Following [CDC’s survey variance guidance](https://wwwn.cdc.gov/nchs/nhanes/tutorials/varianceestimation.aspx), the R script builds the design on all 6,750 positive-weight GHB records before subsetting. The former 6,001-row starting table happened to retain all 15 strata and 30 masked PSUs. The revised calculation reproduced the archived weighted percentages, logit intervals, adjusted odds ratios, coefficient p-values and Rao–Scott tests in [the verification run](https://github.com/JiaruiCao7/nhanes-undiagnosed-diabetes-2021-2023/actions/runs/48991751257).

Insurance analyses and regression omit 12 missing responses, leaving 5,014 adults with 125 positive screens. The 639 missing income records form a category in the regression. The income Rao–Scott test compares only the two reported categories. The p column of the combined table is the unadjusted group test. Coefficient-specific p-values are in [regression_model.csv](../results/aim2/regression_model.csv). These are cross-sectional associations. Small groups, particularly those with few positive screens, warrant caution.
