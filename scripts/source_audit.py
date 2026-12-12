"""Reconstruct the analysis inputs from the supplied NHANES XPT snapshots."""

from pathlib import Path

import numpy as np
import pandas as pd

MODULES = ("DEMO", "GHB", "DIQ", "BMX", "BPXO", "SMQ", "HDL", "TCHOL", "HIQ")


def read_modules(folder):
    modules = {}
    for name in MODULES:
        key = name + "_L"
        df = pd.read_sas(Path(folder) / (key + ".XPT"), format="xport", encoding=None)
        if df.SEQN.isna().any() or df.SEQN.duplicated().any():
            raise ValueError(f"Non-unique or missing SEQN in {key}")
        modules[key] = df.set_index("SEQN")
    return modules


def design_frame(raw):
    demo = raw["DEMO_L"]
    gh = raw["GHB_L"]
    # SAS numeric zeros can decode as 16**-65 in pandas XPORT. The codebook
    # gives an exact zero count and a gap to the first positive weight.
    w = gh.WTPH2YR.mask(gh.WTPH2YR.abs() < 1e-60, 0)
    if (
        w.eq(0).sum() != 449
        or w.gt(0).sum() != 6750
        or len(gh) != 7199
        or not w[w > 0].between(4391.82, 241728.86).all()
    ):
        raise ValueError("GHB_L weights disagree with the 2021–23 codebook")
    design = demo.loc[w[w > 0].index, ["SDMVSTRA", "SDMVPSU"]].assign(WTPH2YR=w)
    if design.isna().any().any():
        raise ValueError("Incomplete survey design")
    return design.rename(
        columns={"SDMVSTRA": "survey_strata", "SDMVPSU": "survey_psu"}
    ).rename_axis("participant_id")


def verify_predictors(df, raw):
    demo = raw["DEMO_L"]
    design = design_frame(raw)
    adults = demo.index[demo.RIDAGEYR.ge(18)]
    weighted = adults.intersection(design.index)
    measured = weighted.intersection(raw["GHB_L"].LBXGH.dropna().index)
    eligible = measured.intersection(raw["DIQ_L"].query("DIQ010 in [1,2,3]").index)
    if set(df.participant_id) != set(eligible) or len(df) != len(eligible):
        raise ValueError("Merged IDs differ from the reconstructed adult input")
    flow = {
        "demographics": len(demo),
        "adults": len(adults),
        "adults_positive_phlebotomy_weight": len(weighted),
        "adults_with_hba1c": len(measured),
        "adults_with_valid_diq010": len(eligible),
    }
    b = raw["BMX_L"]
    sm = raw["SMQ_L"]
    smoking = sm.SMQ040.map({1: "current", 2: "current", 3: "former"}).where(
        sm.SMQ020.eq(1)
    )
    smoking = smoking.mask(sm.SMQ020.eq(2), "never")
    fields = {
        "waist_to_height_ratio": (b.BMXWAIST / b.BMXHT).round(4),
        "avg_systolic_bp_mmhg": raw["BPXO_L"][["BPXOSY1", "BPXOSY2", "BPXOSY3"]]
        .mean(axis=1)
        .round(2),
        "family_income_poverty_ratio": demo.INDFMPIR.mask(
            demo.INDFMPIR.abs() < 1e-60, 0
        ),
        "hdl_cholesterol_mg_dl": raw["HDL_L"].LBDHDD,
        "total_cholesterol_mg_dl": raw["TCHOL_L"].LBXTC,
        "has_health_insurance": raw["HIQ_L"].HIQ011.map({1: 1, 2: 0}),
        "smoking_status": smoking,
    }
    checks = {}
    actual = df.set_index("participant_id")
    for col, series in fields.items():
        expected = series.reindex(actual.index)
        if col == "smoking_status":
            ok = actual[col].fillna("missing").eq(expected.fillna("missing"))
        else:
            ok = np.isclose(actual[col], expected, rtol=0, atol=1e-9, equal_nan=True)
        checks[col] = int((~ok).sum())
        if checks[col]:
            raise ValueError(f"{col}: {checks[col]} mismatch(es) against XPT")
    return checks, flow
