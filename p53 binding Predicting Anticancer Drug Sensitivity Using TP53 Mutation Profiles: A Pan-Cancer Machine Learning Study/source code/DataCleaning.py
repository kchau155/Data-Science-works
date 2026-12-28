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

print("\nDataset Dimensions")

print("GDSC2:", gdsc.shape)
print("Cell Model Metadata:", models.shape)
print("Mutations:", mutations.shape)

print("GDSC2 Columns", gdsc.columns.tolist())
print("Cell Model Metadata Columns", models.columns.tolist())
print("Mutation Columns", mutations.columns.tolist())

print("GDSC2 Information", gdsc.info())
print("Cell Model Metadata Information", models.info())
print("Mutation Information", mutations.info())

datasets = {
    "GDSC2": gdsc,
    "Cell Model Metadata": models,
    "Mutations": mutations
}
for name, df in datasets.items():
    print(f"\n{name}")
    print(f"Rows: {df.shape[0]:,}")
    print(f"Columns: {df.shape[1]:,}")
    print(f"Attributes: {df.columns.tolist()}")

# Function for generating a summary of missing values, data types, and unique values for each column in a DataFrame
def missing_summary(df):
    summary = pd.DataFrame({
        "Data Type": df.dtypes,
        "Missing Values": df.isnull().sum(),
        "Missing Percentage": (
            df.isnull().mean() * 100
        ).round(2),
        "Unique Values": df.nunique()
    })
    return summary.sort_values(
        by="Missing Percentage",
        ascending=False
    )

for name, df in datasets.items():
    print(f"\n{name} - Missing Value Analysis")
    print(missing_summary(df).to_string())

#duplicates
for name, df in datasets.items():
    duplicates = df.duplicated().sum()
    percentage = (duplicates / len(df)) * 100

    if duplicates > 0:
        print(f"\n{name}")
        print(f"Duplicate Rows: {duplicates:,}")
        print(f"Duplicate Percentage: {percentage:.4f}%")
    else:
        print(f"\n{name}")
        print("No duplicate rows found.")

print("\nGDSC2 Descriptive Statistics")
print(gdsc.describe().T.to_string())

gdsc_duplicates = gdsc.duplicated(
    subset=["SANGER_MODEL_ID", "DRUG_ID"],
    keep=False
).sum()
print(f"\nGDSC2 Duplicate Rows based on ['SANGER_MODEL_ID', 'DRUG_ID']: {gdsc_duplicates:,}")

#phase 2 - Filtering and feature selections

# 5.1 Drug identification and filtering
print("\nTotal Unique Drugs:")
print(gdsc["DRUG_NAME"].nunique())

print("\nTotal Unique Drug IDs:")
print(gdsc["DRUG_ID"].nunique())

print("\nTotal Unique Cell Lines:")
print(gdsc["SANGER_MODEL_ID"].nunique())

# 5.2 Identify drugs of interest
target_drugs = ["Nutlin", "Cisplatin", "Docetaxel"]
drug_search = gdsc[gdsc["DRUG_NAME"].str.contains("|".join(target_drugs), case=False, na=False)]

print("\nIdentified Drugs:")
print(drug_search[["DRUG_ID", "DRUG_NAME"]].drop_duplicates().to_string(index=False))

# 5.3 Count observations and unique cell lines per drug
drug_summary = drug_search.groupby(
    ["DRUG_ID", "DRUG_NAME"]).agg(
    Total_Observations=("DRUG_NAME", "size"),
    Unique_Cell_Lines=("SANGER_MODEL_ID", "nunique"),
    Missing_IC50=("LN_IC50", lambda x: x.isna().sum())
).reset_index()

print("\nDrug Sample Summary:")
print(drug_summary.to_string(index=False))

# 5.4 Descriptive statistics for selected drugs
drug_statistics = drug_search.groupby(
    ["DRUG_ID", "DRUG_NAME"]
)["LN_IC50"].describe()

print("\nDrug Response Statistics:")
print(drug_statistics.to_string())

#additional cleaning investigation
# Separate Docetaxel observations

doc_1007 = gdsc[gdsc["DRUG_ID"] == 1007].copy()
doc_1819 = gdsc[gdsc["DRUG_ID"] == 1819].copy()

# Extract unique cell-line identifiers

cells_1007 = set(doc_1007["SANGER_MODEL_ID"].dropna())
cells_1819 = set(doc_1819["SANGER_MODEL_ID"].dropna())

# Compare cell-line populations

print("\nDocetaxel Cell Line Comparison")

print("Shared Cell Lines:",len(cells_1007 & cells_1819))

print("Exclusive to 1007:",len(cells_1007 - cells_1819))

print("Exclusive to 1819:",len(cells_1819 - cells_1007))

print("Total Unique Cell Lines:",len(cells_1007 | cells_1819))

# Examine screening concentrations
concentration_summary = drug_search.groupby(
    ["DRUG_ID", "DRUG_NAME"]
)[
    ["MIN_CONC", "MAX_CONC"]
].agg(["min", "max", "nunique"])

print("\nDrug Concentration Comparison")
print(concentration_summary.to_string())

# Merge matching cell lines
doc_comparison = pd.merge(
    doc_1007[["SANGER_MODEL_ID", "LN_IC50"]],
    doc_1819[["SANGER_MODEL_ID", "LN_IC50"]],
    on="SANGER_MODEL_ID",
    how="inner",
    suffixes=("_1007", "_1819"),
    validate="one_to_one"
)

# Calculate response differences
doc_comparison["Difference"] = (doc_comparison["LN_IC50_1819"] - doc_comparison["LN_IC50_1007"])

print("\nPaired Docetaxel Comparison")
print(doc_comparison.describe().to_string())

# Pearson correlation
pearson = doc_comparison["LN_IC50_1007"].corr(
    doc_comparison["LN_IC50_1819"],
    method="pearson"
)

# Spearman correlation
spearman = doc_comparison["LN_IC50_1007"].corr(
    doc_comparison["LN_IC50_1819"],
    method="spearman"
)

print("\nDocetaxel Correlations")
print(f"Pearson Correlation: {pearson:.4f}")
print(f"Spearman Correlation: {spearman:.4f}")

#phase 3 - dataset preparation and integration
# Selected drug identifiers
selected_drugs = [1005, 1007, 1047]

# Filter GDSC2
gdsc_filtered = gdsc[
    gdsc["DRUG_ID"].isin(selected_drugs)
].copy()

# Reserve alternative Docetaxel measurements
docetaxel_alternative = gdsc[
    gdsc["DRUG_ID"] == 1819
].copy()

print("\nFiltered GDSC2 Dimensions:")
print(gdsc_filtered.shape)

# Select relevant attributes

gdsc_filtered = gdsc_filtered[
    [
        "SANGER_MODEL_ID",
        "CELL_LINE_NAME",
        "DRUG_ID",
        "DRUG_NAME",
        "LN_IC50",
        "AUC"
    ]
].copy()

print(gdsc_filtered.head())

# Examine metadata attributes

print("\nCell Model Metadata Columns")

for column in models.columns:
    print(column)

# Examine mutation attributes

print("\nMutation Dataset Columns")

for column in mutations.columns:
    print(column)

print("\nMetadata Sample")
print(models.head(3).T.to_string())

print("\nMutation Sample")
print(mutations.head(3).T.to_string())




# Export processed datasets
output_path = Path(__file__).resolve().parent / "processed_data"
# Create directory if it does not exist
output_path.mkdir(parents=True, exist_ok=True)
# Save datasets
gdsc_filtered.to_csv(
    output_path / "gdsc_filtered.csv",
    index=False
)

docetaxel_alternative.to_csv(
    output_path / "docetaxel_alternative.csv",
    index=False
)

# Verify successful export
print("\nOutput Directory:", output_path)
print("Directory Exists:", output_path.exists())

for file in output_path.iterdir():
    print(file.name, "-", file.stat().st_size, "bytes")

