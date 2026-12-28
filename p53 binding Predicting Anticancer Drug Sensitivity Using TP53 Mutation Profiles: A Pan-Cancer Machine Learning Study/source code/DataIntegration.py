import pandas as pd
from pathlib import Path

# 1. Define directories
base_path = Path("datasets").resolve().parent
data_path = base_path / "datasets"
processed_path = base_path / "processed_data"

# 2. Load filtered GDSC2
gdsc_filtered = pd.read_csv(
    processed_path / "gdsc_filtered.csv"
)

# 3. Load cell model metadata
models = pd.read_csv(
    data_path / "model_list_20261013.csv",
    low_memory=False
)

# 4. Load mutation dataset
mutations = pd.read_csv(
    data_path / "mutations_summary_20260724.zip",
    compression="zip",
    low_memory=False
)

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

# 5. Metadata attribute selection
metadata_columns = [
    "model_id",
    "patient_id",
    "model_name",
    "tissue",
    "cancer_type",
    "cancer_type_detail",
    "model_type"
]

models_filtered = models[metadata_columns].copy()
print("\nFiltered Metadata Dimensions:")
print(models_filtered.shape)

# 6. Standardize model identifiers
gdsc_filtered = gdsc_filtered.rename(
    columns={"SANGER_MODEL_ID": "model_id"}
)
for df in [gdsc_filtered, models_filtered, mutations]:

    df["model_id"] = (
        df["model_id"]
        .astype("string")
        .str.strip()
        .str.upper()
        .replace({"": pd.NA, "UNKNOWN": pd.NA})
    )

# 7. Extract TP53 mutations
tp53 = mutations[
    mutations["gene_symbol"]
    .astype("string")
    .str.strip()
    .str.upper()
    .eq("TP53")
].copy()

print("\nOriginal Mutation Dataset:")
print(mutations.shape)

print("\nTP53 Mutation Dataset:")
print(tp53.shape)

print("\nUnique Models with TP53 Records:")
print(tp53["model_id"].nunique())

# 8. Mutation effect distribution
print("\nTP53 Mutation Effects:")
print(tp53["effect"].value_counts(dropna=False))
print("\nTP53 Mutation Effect Percentages:")
print(
    tp53["effect"]
    .value_counts(normalize=True, dropna=False)
    .mul(100)
    .round(2)
)

# 9. Mutation records per cell model

mutation_counts = tp53.groupby("model_id").size()

print("\nMutation Records Per Model:")
print(mutation_counts.value_counts().sort_index())

print("\nModels with Multiple TP53 Records:")
print((mutation_counts > 1).sum())
print("\nMaximum Records in One Model:")
print(mutation_counts.max())

# 10. Extract unique model identifiers
gdsc_ids = set(gdsc_filtered["model_id"].dropna())
metadata_ids = set(models_filtered["model_id"].dropna())
mutation_ids = set(mutations["model_id"].dropna())
tp53_ids = set(tp53["model_id"].dropna())

# 11. Dataset overlap analysis

print("\nDataset Overlap Analysis")

print("Unique GDSC2 Models:",
      len(gdsc_ids))

print("Unique Metadata Models:",
      len(metadata_ids))

print("Unique Mutation Models:",
      len(mutation_ids))

print("Unique TP53 Models:",
      len(tp53_ids))

print("GDSC2 with Metadata:",
      len(gdsc_ids & metadata_ids))

print("GDSC2 with Mutation Records:",
      len(gdsc_ids & mutation_ids))

print("GDSC2 with TP53 Records:",
      len(gdsc_ids & tp53_ids))

print("GDSC2 Missing Metadata:",
      len(gdsc_ids - metadata_ids))

print("GDSC2 Without Mutation Records:",
      len(gdsc_ids - mutation_ids))

# 12. Mutation availability by drug
for drug, group in gdsc_filtered.groupby("DRUG_NAME"):
    ids = set(group["model_id"].dropna())

    print(f"\n{drug}")
    print("Total Models:", len(ids))
    print("With TP53 Records:", len(ids & tp53_ids))
    print("Other Mutation Records Only:", len((ids & mutation_ids) - tp53_ids))
    print("Without Mutation Records:", len(ids - mutation_ids))

# 13. Restrict TP53 records to selected GDSC2 models
tp53_filtered = tp53[tp53["model_id"].isin(gdsc_ids)].copy()

print("\nFiltered TP53 Dataset Dimensions:")
print(tp53_filtered.shape)
print("\nUnique GDSC2 Models with TP53 Records:")
print(tp53_filtered["model_id"].nunique())
print("\nFiltered TP53 Mutation Distribution:")
print(tp53_filtered["effect"].value_counts(dropna=False))

# 14. Aggregate TP53 mutation records by model
tp53_aggregated = tp53_filtered.groupby("model_id").agg(
    TP53_Record_Count=("gene_symbol", "size"),
    TP53_Effects=("effect",lambda x: ", ".join(sorted(x.dropna().unique()))),
    TP53_Protein_Mutations=("protein_mutation",lambda x: ", ".join(sorted(x.dropna().unique())))
).reset_index()

print("\nAggregated TP53 Dataset:")
print(tp53_aggregated.head(10).to_string())

print("\nAggregated Dimensions:")
print(tp53_aggregated.shape)

#15. Merging aggregated TP53 mutations with records of drug response and metadata
integrated = pd.merge(
    gdsc_filtered,
    models_filtered,
    on="model_id",
    how="left",
    validate="many_to_one"
)
print("After Metadata Merge with GDSC2 Records Dimensions:")
print(integrated.shape)

#16. Merge aggregated TP53 mutation records with the integrated dataset
integrated = pd.merge(
    integrated,
    tp53_aggregated,
    on="model_id",
    how="left",
    validate="many_to_one"
)
print("After TP53 Merge with Integrated Dataset Dimensions:")
print(integrated.shape)

# 17. Establish mutation record availability
integrated["TP53_Record_Count"] = (
    integrated["TP53_Record_Count"]
    .fillna(0)
    .astype(int)
)
integrated["Mutation_Record_Status"] = "No Mutation Records"
integrated.loc[
    integrated["model_id"].isin(mutation_ids),
    "Mutation_Record_Status"
] = "Other Mutations Only"

integrated.loc[
    integrated["model_id"].isin(tp53_ids),
    "Mutation_Record_Status"
] = "TP53 Recorded"

print("\nMutation Record Status Distribution:")
print(integrated["Mutation_Record_Status"].value_counts())

# 18. Validate integrated dataset
print("\nIntegration Validation")
print("Original Observations:", len(gdsc_filtered))
print("Integrated Observations:", len(integrated))
print("Unique Models:", integrated["model_id"].nunique())
print("Missing LN_IC50:", integrated["LN_IC50"].isna().sum())
print("Missing Cancer Types:",
      integrated["cancer_type"].isna().sum())
print("Missing Patient IDs:",
      integrated["patient_id"].isna().sum())
print("Duplicate Model-Drug Pairs:",
      integrated.duplicated(
          subset=["model_id", "DRUG_ID"]
      ).sum())

# Verify observation preservation
assert len(integrated) == len(gdsc_filtered), \
    "Unexpected change in observation count"
assert integrated["model_id"].nunique() == 968, \
    "Unexpected change in unique cell models"
assert integrated["LN_IC50"].isna().sum() == 0, \
    "Missing drug response measurements"
assert integrated.duplicated(
    subset=["model_id", "DRUG_ID"]
).sum() == 0, "Duplicate model-drug pairs detected"
print("\nIntegration validation successful.")

# 19. Export integrated dataset
integrated.to_csv(processed_path / "integrated_dataset.csv", index=False)
# Preserve individual TP53 mutation records
tp53_filtered.to_csv(processed_path / "tp53_filtered.csv", index=False)
print("\nIntegrated datasets successfully exported.")