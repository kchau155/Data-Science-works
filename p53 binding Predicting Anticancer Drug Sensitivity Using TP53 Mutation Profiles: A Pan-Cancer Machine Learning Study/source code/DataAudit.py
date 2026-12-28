import pandas as pd
import numpy as np
from pathlib import Path

# Define dataset directory
data_path = Path("datasets")

# Load GDSC2 drug response
gdsc = pd.read_excel(
    data_path / "GDSC2_fitted_dose_response_27Oct23.xlsx"
)

# Load cell model metadata
models = pd.read_csv(
    data_path / "model_list_20261013.csv",
    low_memory=False
)

# Load mutation data
mutations = pd.read_csv(
    data_path / "mutations_summary_20260724.zip",
    compression="zip",
    low_memory=False
)

def missing_summary(df):
    """Return one row per column, with the most missing values first."""
    summary = pd.DataFrame({
        "Data Type": df.dtypes,
        "Missing Values": df.isna().sum(),
        "Missing Percentage": (df.isna().mean() * 100).round(2),
        "Unique Values": df.nunique()
    })
    return summary.sort_values("Missing Percentage", ascending=False)


def audit(name, df):
    print(f"\n{name} | {len(df):,} rows | {len(df.columns):,} columns")
    print(missing_summary(df).to_string())
    extra = df.duplicated().sum()
    percent = 100 * extra / len(df) if len(df) else 0
    print(f"Extra exact duplicate rows: {extra:,} ({percent:.4f}%)")


def main():
    # Inspect each dataset separately to limit memory use.
    gdsc = pd.read_excel(data_path / "GDSC2_fitted_dose_response_27Oct23.xlsx")
    audit("GDSC2", gdsc)

    # Count all rows in repeated pairs, including the first occurrence.
    keys = ["SANGER_MODEL_ID", "DRUG_ID"]
    pairs = gdsc[keys].dropna()
    repeated = pairs.duplicated(keep=False)
    print(f"Rows missing either identifier: {len(gdsc) - len(pairs):,}")
    print(f"Rows in repeated model/drug ID pairs: {repeated.sum():,}")
    print(f"Distinct repeated pairs: {len(pairs[repeated].drop_duplicates()):,}")
    print("\nGDSC2 descriptive statistics")
    print(gdsc.describe().T.to_string())

    models = pd.read_csv(data_path / "model_list_20261013.csv", low_memory=False)
    audit("Cell Model Metadata", models)
    # Overall metadata missing value analysis

    missing_percentage = models.isna().mean() * 100

    print("\nMetadata Missing Value Distribution")
    print("Total Attributes:", len(models.columns))
    print("Complete Attributes:",
          (missing_percentage == 0).sum())
    print("Over 50% Missing:",
          (missing_percentage > 50).sum())
    print("Over 75% Missing:",
          (missing_percentage > 75).sum())
    print("Over 90% Missing:",
          (missing_percentage > 90).sum())
    print("Completely Missing:",
          (missing_percentage == 100).sum())

    # Examine relevant metadata missing values
    relevant_columns = [
        "model_id",
        "patient_id",
        "model_name",
        "tissue",
        "cancer_type",
        "cancer_type_detail",
        "model_type"
    ]
    print("\nRelevant Metadata Missing Values")
    print(missing_summary(models[relevant_columns]).to_string())

    # Identify explicitly unknown values
    print("\nUnknown Metadata Values")
    for column in relevant_columns:
        unknown = (
            models[column]
            .astype("string")
            .str.strip()
            .str.lower()
            .eq("unknown")
            .sum()
        )
        print(f"{column}: {unknown}")    
    mutations = pd.read_csv(
        data_path / "mutations_summary_20260724.zip",
        compression="zip",
        low_memory=False
    )

if __name__ == "__main__":
    main()