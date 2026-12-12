"""Regression checks on the public snapshot and original group tables."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import average_precision_score, roc_auc_score

from scripts import nhanes_hba1c_pycharm as study
from scripts.source_audit import design_frame, read_modules

ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "data/nhanes_diabetes_2021_2023_verified.csv"
RAW = ROOT / "data/raw"
ARCHIVE = ROOT / "results/aim1"


@pytest.fixture(scope="module")
def baseline():
    return study.build_cohort(CSV)


def test_source_to_domain(baseline):
    cohort, flow, manifest, audit = baseline
    assert list(audit["upstream_counts"].values()) == [11933, 8153, 6029, 6002, 6001]
    assert not any(audit["raw_key_field_mismatch_counts"].values())
    assert len(cohort) == 5026 and audit["positive"] == 126
    assert audit["weighted_prevalence"] == pytest.approx(0.02195481721481928)
    assert flow.excluded.sum() + len(cohort) == 6001
    old = pd.read_csv(ARCHIVE / "cohort_membership.csv")
    assert set(manifest.query("included == 1").participant_id) == set(
        old.query("included == 1").participant_id
    )
    np.testing.assert_array_equal(
        cohort[study.TARGET_COLUMN], cohort.hba1c_percent >= 6.5
    )


def test_routing(baseline):
    primary = baseline[0]
    alt, _, manifest, meta = study.build_cohort(CSV, routing_sensitivity=True)
    extra = manifest[
        manifest.included.eq(1) & ~manifest.participant_id.isin(primary.participant_id)
    ]
    assert (
        len(extra) == 9
        and extra.diq160_raw.eq(9).all()
        and extra.diq070_raw.isna().all()
    )
    assert len(alt) == 5035 and meta["positive"] == 127
    assert meta["exclusions_in_order"]["unresolved_pills_skip"] == 2


def test_design():
    d = design_frame(read_modules(RAW))
    assert len(d) == 6750 and d.WTPH2YR.min() > 4391
    assert d.survey_strata.nunique() == 15
    assert d.groupby("survey_strata").survey_psu.nunique().eq(2).all()


@pytest.mark.parametrize(
    "field",
    ["avg_systolic_bp_mmhg", "WTPH2YR", "diabetes_undiagnosed", "smoking_status"],
)
def test_reject_changed_input(tmp_path, baseline, field):
    d = pd.read_csv(CSV)
    row = d.participant_id.eq(baseline[0].participant_id.iloc[0])
    d.loc[row, field] = "unknown" if field == "smoking_status" else -999
    test = tmp_path / "broken.csv"
    d.to_csv(test, index=False)
    with pytest.raises(ValueError):
        study.build_cohort(test, raw_dir=RAW)


def test_group_splits(baseline):
    d = baseline[0]
    groups = (d.survey_strata.astype(str) + "_" + d.survey_psu.astype(str)).values
    y = d.diabetes_undiagnosed.values
    w = d.WTPH2YR.values

    def check(idx, n, seed):
        parts = study.make_splits(y[idx], groups[idx], n, seed, w[idx])
        np.testing.assert_array_equal(
            np.sort(np.concatenate([te for _, te in parts])), np.arange(len(idx))
        )
        for tr, te in parts:
            assert set(groups[idx[tr]]).isdisjoint(groups[idx[te]])
            assert len(np.unique(y[idx[te]])) == 2
        return parts

    for seed in range(2026, 2031):
        for k, (tr, te) in enumerate(check(np.arange(len(y)), 5, seed), 1):
            assert len(np.unique(groups[te])) == 6
            check(tr, 3, seed + k)


def test_threshold_ties():
    y = np.array([1, 1, 0, 1])
    p = np.array([0.9, 0.4, 0.4, 0.1])
    w = np.array([3, 1, 1, 1])
    assert study.threshold_at_recall(y, p, w, 0.8) == pytest.approx(0.4)


def test_archived_oof(baseline):
    d = baseline[0].set_index("participant_id")
    oof = pd.read_csv(ARCHIVE / "oof_predictions.csv")
    report = pd.read_csv(ARCHIVE / "comparison.csv").set_index("combination")
    pooled = pd.read_csv(ARCHIVE / "pooled_metrics.csv").set_index("model")
    assert oof.groupby("psu_group").fold.nunique().eq(1).all()
    assert set(oof.combination) == {"lr", "rf", "xgb"}
    for name, g in oof.groupby("combination"):
        assert g.participant_id.is_unique and set(g.participant_id) == set(d.index)
        src = d.loc[g.participant_id]
        np.testing.assert_allclose(g.survey_weight, src.WTPH2YR)
        np.testing.assert_array_equal(g.y, src.diabetes_undiagnosed)
        np.testing.assert_array_equal(g.predicted, g.probability >= g.threshold)
        np.testing.assert_array_equal(
            g.psu_group,
            src.survey_strata.astype(str) + "_" + src.survey_psu.astype(str),
        )

        def ap(z):
            return average_precision_score(
                z.y, z.probability, sample_weight=z.survey_weight
            )

        aps = []
        for _, test in g.groupby("fold"):
            train = g[g.fold != test.fold.iloc[0]]
            np.testing.assert_allclose(
                test.reference_probability,
                np.average(train.y, weights=train.survey_weight),
            )
            aps.append(ap(test))
        assert np.mean(aps) == pytest.approx(report.loc[name, "AP_mean"])
        assert ap(g) == pytest.approx(pooled.loc[name, "AP"])
        assert roc_auc_score(
            g.y, g.probability, sample_weight=g.survey_weight
        ) == pytest.approx(pooled.loc[name, "ROC_AUC"])
        for label, actual, predicted in [
            ("TP", 1, 1),
            ("TN", 0, 0),
            ("FP", 0, 1),
            ("FN", 1, 0),
        ]:
            assert ((g.y == actual) & (g.predicted == predicted)).sum() == pooled.loc[
                name, label
            ]


def test_predictor_whitelist(baseline):
    assert set(study.PREDICTORS) == {
        "age_years",
        "sex",
        "smoking_status",
        "waist_to_height_ratio",
        "avg_systolic_bp_mmhg",
        "hdl_cholesterol_mg_dl",
        "total_cholesterol_mg_dl",
        "family_income_poverty_ratio",
        "has_health_insurance",
    }
    x = baseline[0][study.PREDICTORS].copy()
    train = x.iloc[:100]
    transformer = study.preprocessor(x, list(study.CATEGORICAL_LEVELS))
    transformer.fit(train)
    medians = transformer.named_transformers_["num"].named_steps["impute"].statistics_
    np.testing.assert_allclose(medians, train[study.NUMERIC_PREDICTORS].median())
    assert transformer.transform(x.iloc[100:]).shape == (len(x) - 100, 10)


def test_manifest_must_match_eligibility(tmp_path):
    from scripts.survey_input import prepare

    ids = pd.read_csv(ARCHIVE / "cohort_membership.csv")
    ids.loc[0, "included"] = 1 - ids.loc[0, "included"]
    ids.to_csv(tmp_path / "wrong.csv", index=False)
    with pytest.raises(ValueError, match="Manifest"):
        prepare(CSV, tmp_path / "wrong.csv", tmp_path / "out.csv")


def test_balance_against_legacy(baseline):
    d = baseline[0]
    g = (d.survey_strata.astype(str) + "_" + d.survey_psu.astype(str)).to_numpy()
    y = d.diabetes_undiagnosed.to_numpy()
    w = d.WTPH2YR.to_numpy()

    def loss(legacy):
        folds = study.make_splits(y, g, 5, 2026, w, legacy=legacy)
        counts = np.array(
            [[len(t), y[t].sum(), w[t].sum(), w[t] @ y[t]] for _, t in folds]
        )
        return np.mean((counts / counts.mean(axis=0) - 1) ** 2)

    assert loss(False) < loss(True)
