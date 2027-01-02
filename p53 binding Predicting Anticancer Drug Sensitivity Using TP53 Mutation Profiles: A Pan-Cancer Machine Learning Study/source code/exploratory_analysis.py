"""Summarize drug coverage, mutation effects and response distributions."""

import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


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
    tp = pd.read_csv(data_dir / "tp53_filtered.csv")
    status = "Mutation_Record_Status"
    assert not df.duplicated(["model_id", "DRUG_NAME"]).any()
    assert df[["model_id", status, "LN_IC50", "AUC"]].notna().all().all()
    lines = (
        df[["model_id", status, "tissue", "cancer_type", "TP53_Record_Count"]]
        .drop_duplicates()
        .set_index("model_id")
    )
    assert lines.index.is_unique
    records = tp.groupby("model_id").size()
    expected = lines.loc[lines[status].eq("TP53 Recorded"), "TP53_Record_Count"]
    assert records.sort_index().equals(expected.sort_index())
    print(
        f"{len(df):,} responses · {len(lines)} cell lines · {lines.tissue.nunique()} tissues · {lines.cancer_type.nunique()} cancer types"
    )

    coverage = pd.crosstab(df.model_id, df.DRUG_NAME).reindex(lines.index)
    summary = coverage.groupby(lines[status]).sum()
    summary.insert(0, "All lines", lines[status].value_counts())
    summary.loc["Total"] = summary.sum()
    print(summary)
    shared = coverage.eq(1).all(axis=1)
    print(f"{shared.sum()} lines have all three drugs ({shared.mean():.1%}).")

    effects = tp.groupby("model_id").effect.nunique()
    print(
        f"{len(tp)} records across {len(records)} lines. {(records > 1).sum()} lines have multiple records and {(effects > 1).sum()} have multiple effect types."
    )
    freq = tp.groupby("effect").model_id.nunique().sort_values()
    ax = freq.plot.barh(
        figsize=(7, 2.3),
        color="#166962",
        ylabel="",
        title="Cell lines by recorded effect",
    )
    ax.bar_label(ax.containers[0], padding=4)
    ax.set_xlim(0, freq.max() * 1.15)
    ax.set_xticks([])
    ax.spines[:].set_visible(False)
    plt.tight_layout()
    plt.savefig(figures / "mutation_effects.png", dpi=180, bbox_inches="tight")
    plt.close()

    tissues = pd.crosstab(lines.tissue, lines[status])
    tissues.insert(0, "Lines", tissues.sum(axis=1))
    tissues["All three (%)"] = (100 * shared.groupby(lines.tissue).mean()).round(1)
    print(tissues.nlargest(5, "Lines"))

    groups = ["Other Mutations Only", "TP53 Recorded"]
    comparison = df[df[status].isin(groups)]
    stats = comparison.groupby(["DRUG_NAME", status]).agg(
        Lines=("model_id", "nunique"),
        Median_LN_IC50=("LN_IC50", "median"),
        Median_AUC=("AUC", "median"),
    )
    print(stats.round(3))

    fig, axes = plt.subplots(1, 3, figsize=(10, 3.2))
    for ax, (drug, data) in zip(axes, comparison.groupby("DRUG_NAME")):
        values = [data.loc[data[status].eq(g), "LN_IC50"] for g in groups]
        boxes = ax.boxplot(
            values,
            patch_artist=True,
            medianprops={"color": "black"},
            flierprops={"markersize": 3, "alpha": 0.4},
        )
        for box, color in zip(boxes["boxes"], ["#a6bfd7", "#60b5a5"]):
            box.set_facecolor(color)
        ax.set_xticks([1, 2], ["Other only", "TP53"])
        ax.set_title(drug)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("LN_IC50")
    plt.tight_layout()
    plt.savefig(figures / "drug_response.png", dpi=180, bbox_inches="tight")
    plt.close()

    summary.to_csv(tables / "drug_coverage.csv")
    freq.to_csv(tables / "mutation_effect_counts.csv")
    tissues.to_csv(tables / "tissue_coverage.csv")
    stats.to_csv(tables / "response_summary.csv")
    print(f"Saved results in {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
