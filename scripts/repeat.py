"""Full repeated nested validation. Keep detailed participant files local."""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "results/audit"


def run(seed, sensitivity, legacy=False):
    with tempfile.TemporaryDirectory() as tmp:
        cmd = [
            sys.executable,
            str(ROOT / "scripts/nhanes_hba1c_pycharm.py"),
            "--seed",
            str(seed),
            "--output",
            tmp,
        ]
        if legacy:
            cmd.append("--legacy-splits")
        if sensitivity:
            cmd.append("--routing-sensitivity")
        subprocess.run(
            cmd,
            check=True,
            env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"),
        )
        (folder,) = Path(tmp).iterdir()
        return read_run(folder)


def read_run(folder):
    meta = json.loads((folder / "data_audit.json").read_text())
    if meta["quick_check_only"]:
        raise ValueError("Full runs only")
    comp = pd.read_csv(folder / "comparison.csv").set_index("combination")
    pooled = pd.read_csv(folder / "pooled_metrics.csv").set_index("model")
    oof = pd.read_csv(folder / "oof_predictions.csv")
    if (
        oof.duplicated(["participant_id", "combination"]).any()
        or not oof.groupby("participant_id").size().eq(3).all()
    ):
        raise ValueError("Incorrect OOF multiplicity")
    if not oof.groupby("psu_group").fold.nunique().eq(1).all():
        raise ValueError("PSU overlap")
    if len(oof) != 3 * meta["analysis_rows"] or not np.array_equal(
        oof.predicted, oof.probability >= oof.threshold
    ):
        raise ValueError("Invalid OOF predictions")
    table = comp[["AP_mean", "ROC_AUC_mean", "AP_std"]].join(
        pooled[
            [
                "AP",
                "ROC_AUC",
                "sensitivity",
                "specificity",
                "precision",
                "Brier_skill",
                "weighted_prevalence",
            ]
        ].add_prefix("pooled_")
    )
    table["n"] = meta["analysis_rows"]
    table["positives"] = meta["positive"]
    return table.rename_axis("model").reset_index()


def main():
    DEST.mkdir(exist_ok=True)
    rows = []
    for mode, seeds in [("primary", range(2026, 2031)), ("routing", [2026])]:
        for seed in seeds:
            result = run(seed, mode == "routing")
            rows.append(result.assign(cohort=mode, seed=seed))
    rows.append(run(2026, False, True).assign(cohort="legacy_split", seed=2026))
    pd.concat(rows).to_csv(DEST / "repeat.csv", float_format="%.10g", index=False)


if __name__ == "__main__":
    main()
