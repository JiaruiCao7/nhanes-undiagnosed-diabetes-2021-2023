"""Aggregate full runs without implying independence across repeated folds."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

DEST = Path(__file__).resolve().parents[1] / "results/audit"


def main():
    rows = pd.read_csv(DEST / "repeat.csv").query("cohort=='primary'")
    if len(rows) != 15 or rows.groupby("model").seed.nunique().to_dict() != {
        "lr": 5,
        "rf": 5,
        "xgb": 5,
    }:
        raise ValueError("Expected five full primary repeats of three models")
    keys = [
        "AP_mean",
        "ROC_AUC_mean",
        "pooled_AP",
        "pooled_ROC_AUC",
        "pooled_sensitivity",
        "pooled_specificity",
        "pooled_precision",
        "pooled_Brier_skill",
    ]
    rows.groupby("model")[keys].mean().to_csv(DEST / "summary.csv", float_format="%.8f")
    plt.rcParams.update(
        {"svg.fonttype": "none", "svg.hashsalt": "nhanes", "font.size": 10}
    )
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.85))
    fig.subplots_adjust(top=0.70, bottom=0.21, wspace=0.27, left=0.075, right=0.975)
    ink = "#14354a"
    fig.text(
        0.026,
        0.91,
        "Which model ranked first across five repeats?",
        size=16,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.026,
        0.827,
        "Each tick identifies one nested validation run on the same 5,026 adults.",
        color=ink,
        size=11,
    )
    for ax, col, title in zip(
        axes,
        ["AP_mean", "pooled_AP"],
        ["Mean of five outer-fold APs", "AP from pooled out-of-fold scores"],
    ):
        for key, label, c, marker in [
            ("lr", "Logistic regression", "#295495", "o"),
            ("rf", "Random forest", "#00756c", "s"),
            ("xgb", "XGBoost", "#ba4d1e", "^"),
        ]:
            g = rows[rows.model == key].sort_values("seed")
            ax.plot(g.seed, g[col], marker=marker, label=label, color=c, lw=1.5, ms=6)
        ax.set(
            xticks=sorted(rows.seed.unique()),
            yticks=[0.08, 0.10, 0.12, 0.14, 0.16],
            ylim=(0.075, 0.173),
            xlim=(2025.75, 2030.25),
        )
        ax.set_title(title, loc="left", fontsize=11, weight="bold", color=ink)
        ax.tick_params(length=0, pad=6, colors=ink)
        ax.grid(axis="y", color="#d6e1e7")
        ax.spines[:].set_visible(False)
    fig.legend(
        *axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False
    )
    fig.savefig(DEST / "stability.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
