"""Compare the training mean and two Ridge models with repeated patient splits."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.model_selection import KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import OneHotEncoder
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score

status = "Mutation_Record_Status"
SEED, REPEATS = 42, 10

# Split patients once per repeat, then reuse the assignments across drugs.
features = {"Tissue": ["tissue"], "Tissue + TP53": ["tissue", status]}


def predict_fold(train, test, cols):
    model = make_pipeline(
        OneHotEncoder(handle_unknown="ignore"),
        Ridge(alpha=1.0, solver="lsqr", tol=1e-8),
    )
    model.fit(train[cols], train.LN_IC50)
    return model.predict(test[cols])


def evaluate(frame):
    batches = []
    ids = np.sort(frame.patient_id.unique())
    for repeat in range(REPEATS):
        split = KFold(5, shuffle=True, random_state=SEED + repeat)
        for fold, (tr, te) in enumerate(split.split(ids)):
            training = frame[frame.patient_id.isin(ids[tr])]
            testing = frame[frame.patient_id.isin(ids[te])]
            assert set(training.model_id).isdisjoint(testing.model_id)
            for drug, test in testing.groupby("DRUG_NAME"):
                train = training[training.DRUG_NAME.eq(drug)]
                out = test[["model_id", "DRUG_NAME", "LN_IC50", status]].copy()
                out["repeat"], out["fold"] = repeat, fold
                out["Train mean"] = train.LN_IC50.mean()
                for label, cols in features.items():
                    out[label] = predict_fold(train, test, cols)
                batches.append(out)
    oof = pd.concat(batches, ignore_index=True)
    assert len(oof) == len(frame) * REPEATS
    assert not oof.duplicated(["repeat", "model_id", "DRUG_NAME"]).any()
    return oof


def score(oof):
    rows = []
    for (drug, rep), g in oof.groupby(["DRUG_NAME", "repeat"]):
        y = g.LN_IC50
        for label in ["Train mean", *features]:
            pred = g[label]
            rows.append(
                [
                    drug,
                    rep,
                    label,
                    len(y),
                    mean_absolute_error(y, pred),
                    np.sqrt(mean_squared_error(y, pred)),
                    r2_score(y, pred),
                ]
            )
    return pd.DataFrame(
        rows, columns=["Drug", "Repeat", "Model", "Lines", "MAE", "RMSE", "R²"]
    )


def gains(scores):
    wide = scores.pivot(index=["Drug", "Repeat"], columns="Model", values="MAE")
    delta = wide["Tissue"] - wide["Tissue + TP53"]
    result = delta.groupby(level=0).agg(["mean", "min", "max"])
    result["Reduction (%)"] = 100 * result["mean"] / wide.Tissue.groupby(level=0).mean()
    result["Repeats improved"] = delta.gt(0).groupby(level=0).sum()
    return result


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
    groups = ["Other Mutations Only", "TP53 Recorded"]
    assert set(df[status]) == set(groups + ["No Mutation Records"])
    assert not df.duplicated(["model_id", "DRUG_NAME"]).any()
    assert df[["model_id", "tissue", "DRUG_NAME", status]].notna().all().all()

    data = df.loc[df[status].isin(groups)].copy()
    assert np.isfinite(data.LN_IC50).all()
    assert data.patient_id.notna().all()
    assert (
        data.groupby("model_id")[["patient_id", status, "tissue"]]
        .nunique()
        .eq(1)
        .all()
        .all()
    )
    patients = np.sort(data.patient_id.unique())
    print(
        len(patients),
        "patients |",
        data.model_id.nunique(),
        "lines |",
        len(data),
        "responses",
    )
    print(pd.crosstab(data.DRUG_NAME, data[status]))

    predictions = evaluate(data)
    print(
        f"{len(predictions):,} held-out predictions per model across {REPEATS} repeats"
    )

    scores = score(predictions)
    summary = scores.groupby(["Drug", "Model"], sort=False)[
        ["Lines", "MAE", "RMSE", "R²"]
    ].mean()
    summary["Lines"] = summary.Lines.astype(int)
    print(summary.round(4))

    impact = gains(scores)
    print(impact.round(5))

    mae = summary.MAE.unstack()
    fig, ax = plt.subplots(figsize=(8, 3.4))
    y = np.arange(len(mae))
    for shift, label, color in [
        (-0.17, "Tissue", "#617893"),
        (0.17, "Tissue + TP53", "#087865"),
    ]:
        bars = ax.barh(y + shift, mae[label], height=0.31, color=color, label=label)
        ax.bar_label(bars, fmt="%.3f", padding=4)
    ax.set_yticks(y, mae.index)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.45)
    ax.set_xlabel("Held-out MAE in LN_IC50 units (lower is better)")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1), ncol=2, frameon=False)
    ax.spines[["top", "right", "left"]].set_visible(False)
    plt.tight_layout()
    plt.savefig(figures / "model_mae.png", dpi=180, bbox_inches="tight")
    plt.close()

    shared = data[data.groupby("model_id").DRUG_NAME.transform("nunique").eq(3)]
    print("Shared lines:", shared.model_id.nunique())
    shared_impact = gains(score(evaluate(shared)))
    print(shared_impact.round(5))

    predictions.to_csv(tables / "held_out_predictions.csv", index=False)
    scores.to_csv(tables / "repeat_metrics.csv", index=False)
    summary.to_csv(tables / "model_metrics.csv")
    impact.to_csv(tables / "mae_reduction.csv")
    shared_impact.to_csv(tables / "shared_mae_reduction.csv")
    print(f"Saved results in {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
