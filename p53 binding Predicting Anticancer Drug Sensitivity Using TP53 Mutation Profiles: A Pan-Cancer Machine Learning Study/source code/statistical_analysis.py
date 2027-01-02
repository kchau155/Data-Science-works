"""Estimate tissue-adjusted differences with HC3 errors and Holm correction."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


def overlap(g):
    return g[g.groupby("tissue").recorded.transform("nunique").eq(2)]


def analyze(frame, outcome="LN_IC50"):
    rows = []
    for drug, g in frame.groupby("DRUG_NAME"):
        both = overlap(g)
        model = smf.ols(f"{outcome} ~ recorded + C(tissue)", data=both).fit(
            cov_type="HC3", use_t=True
        )
        low, high = model.conf_int().loc["recorded"]
        means = both.groupby("recorded")[outcome].mean()
        rows.append(
            dict(
                Drug=drug,
                Eligible=len(g),
                Used=len(both),
                Tissues=both.tissue.nunique(),
                Crude=means[1] - means[0],
                Adjusted=model.params["recorded"],
                Low=low,
                High=high,
                p=model.pvalues["recorded"],
            )
        )
    out = pd.DataFrame(rows).set_index("Drug")
    out["Holm p"] = multipletests(out.p, method="holm")[1]
    return out


def main():
    root = Path(__file__).resolve().parent
    if root.name == "src":
        root = root.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=root / "data" / "processed",
        help="Directory containing processed CSV files",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=root / "results",
        help="Destination for tables and figures",
    )
    args = parser.parse_args()
    data_dir = args.data_dir
    tables = args.output_dir / "tables"
    figures = args.output_dir / "figures"
    for folder in (tables, figures):
        folder.mkdir(parents=True, exist_ok=True)

    path = data_dir / "integrated_dataset.csv"
    df = pd.read_csv(path)
    status = "Mutation_Record_Status"
    groups = ["Other Mutations Only", "TP53 Recorded"]
    assert set(df[status]) == set(groups + ["No Mutation Records"])
    assert not df.duplicated(["model_id", "DRUG_NAME"]).any()
    assert df[["model_id", "tissue", "DRUG_NAME", status]].notna().all().all()
    assert df.groupby("model_id")[[status, "tissue"]].nunique().eq(1).all().all()
    assert np.isfinite(df[["LN_IC50", "AUC"]]).all().all()
    data = df[df[status].isin(groups)].copy()
    data["recorded"] = data[status].eq(groups[1]).astype(int)
    shared = data[data.groupby("model_id").DRUG_NAME.transform("nunique").eq(3)]
    print("Source:", path.name)
    print(
        "Eligible lines:",
        data.model_id.nunique(),
        "| All three drugs:",
        shared.model_id.nunique(),
    )
    print(
        "Excluded without mutation records:",
        df.model_id.nunique() - data.model_id.nunique(),
    )

    primary = analyze(data)
    report = primary.round(3)
    for col in ["p", "Holm p"]:
        report[col] = primary[col].map("{:.3g}".format)
    print(report)

    fig, ax = plt.subplots(figsize=(8, 2.5))
    y = np.arange(len(primary))
    ax.axvline(0, color="0.55", linestyle="--", linewidth=1)
    ax.errorbar(
        primary.Adjusted,
        y,
        xerr=[primary.Adjusted - primary.Low, primary.High - primary.Adjusted],
        fmt="o",
        color="#116960",
        capsize=4,
        label="Tissue-adjusted with 95% CI",
    )
    ax.scatter(
        primary.Crude, y + 0.17, color="#ae551b", marker="D", s=24, label="Unadjusted"
    )
    ax.set_yticks(y, primary.index)
    ax.set_ylim(len(y) - 0.5, -0.55)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set_xlabel("Mean LN_IC50 difference (TP53 recorded minus other mutations only)")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1), ncol=2, frameon=False)
    plt.tight_layout()
    plt.savefig(figures / "adjusted_differences.png", dpi=180, bbox_inches="tight")
    plt.close()

    matched = analyze(shared)
    auc = analyze(data, "AUC")
    checks = pd.DataFrame(
        {
            "Primary LN_IC50": primary.Adjusted,
            "Shared lines used": matched.Used,
            "Shared LN_IC50": matched.Adjusted,
            "Shared, Holm p": matched["Holm p"].map("{:.3g}".format),
            "AUC difference": auc.Adjusted,
        }
    )
    print(checks.round(4).to_string())

    primary.to_csv(tables / "adjusted_ln_ic50.csv")
    matched.to_csv(tables / "shared_ln_ic50.csv")
    auc.to_csv(tables / "adjusted_auc.csv")
    checks.to_csv(tables / "sensitivity_checks.csv")
    print(f"Saved results in {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
