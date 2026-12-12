"""Validate a manifest against raw eligibility and prepare the full GHB design."""

import sys
from pathlib import Path

import pandas as pd

if __package__:
    from .nhanes_hba1c_pycharm import build_cohort
    from .source_audit import design_frame, read_modules
else:
    from nhanes_hba1c_pycharm import build_cohort
    from source_audit import design_frame, read_modules


def prepare(csv, manifest, output):
    ids = pd.read_csv(manifest)
    if ids.participant_id.duplicated().any() or not ids.included.isin([0, 1]).all():
        raise ValueError("Invalid manifest")
    raw_dir = Path(csv).parent / "raw"

    def key(d):
        return d.set_index("participant_id").included.astype(int).sort_index()

    for sensitivity in (False, True):
        _, _, expected, _ = build_cohort(
            csv, raw_dir=raw_dir, routing_sensitivity=sensitivity
        )
        if key(ids).equals(key(expected)):
            break
    else:
        raise ValueError("Manifest does not match either audited cohort")
    full = design_frame(read_modules(raw_dir))
    fields = [
        "age_years",
        "sex",
        "has_health_insurance",
        "family_income_poverty_ratio",
        "diabetes_undiagnosed",
    ]
    data = pd.read_csv(csv).set_index("participant_id")
    full = full.join(data[fields])
    full["in_cohort"] = full.index.isin(ids.participant_id[ids.included.eq(1)]).astype(
        int
    )
    full["cohort"] = "routing" if sensitivity else "primary"
    if full.in_cohort.sum() != ids.included.sum():
        raise ValueError("Missing eligible IDs")
    full.to_csv(output, na_rep="NA")


if __name__ == "__main__":
    prepare(*sys.argv[1:])
