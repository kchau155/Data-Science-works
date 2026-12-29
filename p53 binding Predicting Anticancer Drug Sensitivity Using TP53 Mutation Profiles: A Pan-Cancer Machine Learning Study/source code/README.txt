# 1. Data Acquisition

## 1.1 Data Sources

The project utilized publicly available pharmacogenomic datasets from
the Genomics of Drug Sensitivity in Cancer (GDSC) project and the
Cell Model Passports repository.

Three complementary datasets were obtained to investigate the
relationship between TP53 mutation status and drug sensitivity across
cancer cell lines.

| Dataset | Source | File Format | Purpose |
|---|---|---|---|
| GDSC2 Drug Response | GDSC | XLSX | Drug sensitivity measurements |
| Cell Model Metadata | Cell Model Passports | CSV | Tissue and cancer classifications |
| Mutation Summary | Cell Model Passports | Compressed CSV | Genomic mutation information |

### Original Dataset Files

| Dataset | Original Filename |
|---|---|
| Drug Response | `GDSC2_fitted_dose_response_27Oct23.xlsx` |
| Cell Model Metadata | `model_list_20261013.csv` |
| Mutation Summary | `mutations_summary_20260724.zip` |

### Data Repositories

- [Genomics of Drug Sensitivity in Cancer](https://www.cancerrxgene.org/)
- [Cell Model Passports](https://cellmodelpassports.sanger.ac.uk/)

## 1.2 Dataset Descriptions

### GDSC2 Drug Response

The GDSC2 dataset contains experimentally derived drug-response
measurements across cancer cell lines exposed to various compounds.

The following variables were selected for analysis.

| Variable | Description |
|---|---|
| SANGER_MODEL_ID | Unique cell model identifier |
| CELL_LINE_NAME | Name of the cancer cell line |
| DRUG_ID | Numerical compound identifier |
| DRUG_NAME | Name of the tested compound |
| LN_IC50 | Natural logarithm of the half-maximal inhibitory concentration |
| AUC | Area under the fitted dose-response curve |

LN_IC50 was selected as the primary response variable, while AUC was
retained as a secondary measurement for evaluating the consistency of
drug-response findings.

### Cell Model Metadata

The cell model metadata dataset provides biological and classification
information associated with individual cancer cell models.

| Variable | Description |
|---|---|
| model_id | Unique cell model identifier |
| patient_id | Associated patient identifier |
| model_name | Standardized cell model name |
| tissue | Tissue classification |
| cancer_type | General cancer classification |
| cancer_type_detail | Detailed cancer classification |
| model_type | Classification of the experimental model |

Tissue and cancer classifications were retained to investigate
population representation and account for potential confounding
during statistical analysis.

### Mutation Summary

The mutation summary dataset contains genomic alterations associated
with individual cell models.

Variables relevant to the investigation included the following.

| Variable | Description |
|---|---|
| model_id | Unique cell model identifier |
| gene_symbol | Gene associated with the mutation |
| protein_mutation | Recorded protein-level alteration |
| effect | Predicted mutation consequence |
| chromosome | Chromosomal location |
| position | Genomic position |
| reference | Reference allele |
| alternative | Alternative allele |
| vaf | Variant allele frequency |

The complete mutation dataset was initially retained to distinguish
cell lines containing TP53 mutations from those containing mutations
in other genes and those without available mutation records.

## 1.3 Compound Selection

Three compounds were selected to investigate whether the association
between TP53 mutation status and drug sensitivity varied across
different drug mechanisms.

| Compound | Drug ID | General Mechanism |
|---|---:|---|
| Cisplatin | 1005 | DNA crosslinking agent |
| Docetaxel | 1007 | Microtubule-stabilizing agent |
| Nutlin-3a (-) | 1047 | MDM2–p53 interaction inhibitor |

Nutlin-3a was selected due to its direct relationship with the p53
regulatory pathway. Cisplatin and Docetaxel were included as
comparative compounds with distinct mechanisms of action.

The selected compounds provided a basis for investigating whether
the relationship between TP53 mutation status and drug response
was consistent across different pharmacological mechanisms.


# 2. Data Cleaning and Preparation

## 2.1 Initial Data Assessment

An initial data audit was conducted using Python and Pandas to
evaluate the structure, completeness, consistency, and suitability
of the acquired datasets.

The assessment included the following procedures.

- Examination of dataset dimensions and column names
- Identification of variable data types
- Calculation of missing values and missing-value percentages
- Identification of duplicate observations
- Examination of unique identifiers
- Evaluation of drug-response coverage
- Investigation of repeated compound identifiers

The original datasets were preserved separately from processed
datasets to maintain reproducibility and allow subsequent
verification of preprocessing decisions.

## 2.2 Drug-Response Filtering

The GDSC2 dataset was filtered to retain observations associated
with the three selected compounds.

During the initial assessment, two separate drug identifiers were
identified for Docetaxel.

| Compound | Drug ID | Processing Decision |
|---|---:|---|
| Cisplatin | 1005 | Retained |
| Docetaxel | 1007 | Retained |
| Docetaxel | 1819 | Stored separately |
| Nutlin-3a (-) | 1047 | Retained |

The two Docetaxel identifiers were evaluated through an examination
of cell-line coverage, concentration ranges, overlapping observations,
and correlations between LN_IC50 measurements.

Drug ID 1007 was retained for the primary analysis, while Drug ID 1819
was exported separately for potential supplementary analysis.

This decision prevented overlapping Docetaxel measurements from
introducing repeated observations into the primary analytical dataset.

### Filtered Drug-Response Distribution

| Compound | Drug ID | Observations |
|---|---:|---:|
| Cisplatin | 1005 | 760 |
| Docetaxel | 1007 | 967 |
| Nutlin-3a (-) | 1047 | 968 |
| **Total** | | **2,695** |

The filtered drug-response dataset retained six variables relevant
to compound identification, cell-line identification, and drug
sensitivity measurement.

The resulting dataset was exported as `gdsc_filtered.csv`.

## 2.3 Identifier Standardization

The acquired datasets used different column names to represent
cell model identifiers.

| Dataset | Original Identifier | Standardized Identifier |
|---|---|---|
| GDSC2 | SANGER_MODEL_ID | model_id |
| Cell Model Metadata | model_id | model_id |
| Mutation Summary | model_id | model_id |

Cell model identifiers were standardized to facilitate consistent
matching across datasets.

Identifier preparation included removing unnecessary whitespace,
standardizing capitalization, and checking for missing or invalid
identifiers.

The standardized model identifier was subsequently used as the
common integration key.

## 2.4 Mutation Data Preparation

The mutation summary dataset was restricted to cell models represented
within the filtered GDSC2 drug-response dataset.

Mutation records associated with TP53 were extracted using the
gene_symbol variable.

Information concerning the presence of mutations in other genes
was retained separately to support mutation-status classification.

The resulting TP53 dataset contained the following characteristics.

| Measurement | Count |
|---|---:|
| Total TP53 mutation records | 734 |
| Unique TP53-recorded cell lines | 645 |
| Distinct mutation effect categories | 5 |
| Cell lines containing multiple TP53 records | 84 |
| Duplicate genomic variants within individual cell lines | 0 |

The filtered mutation records were exported as `tp53_filtered.csv`.

## 2.5 Missing and Unspecified Values

Missing values were evaluated according to their relevance to the
research objective and the meaning of their absence.

| Variable | Processing Decision |
|---|---|
| LN_IC50 | Verified completeness |
| AUC | Verified completeness |
| model_id | Verified completeness and consistency |
| tissue | Verified availability following integration |
| cancer_type | Verified availability following integration |
| TP53 mutation information | Preserved missing annotations when no TP53 record existed |

Unspecified protein alterations represented by `p.?` were retained
within the mutation dataset.

These records contained useful mutation-effect information despite
the absence of a specified protein-level alteration.

A total of 61 such records were identified across 60 cell lines.
They were subsequently excluded from rankings of specific protein
mutations while remaining available for mutation-effect analysis.

Missing TP53 annotations were not automatically interpreted as
confirmation of wild-type TP53 status.

## 2.6 Processed Dataset Outputs

| Filename | Description |
|---|---|
| `gdsc_filtered.csv` | Selected drug-response observations |
| `docetaxel_alternative.csv` | Alternative Docetaxel measurements associated with Drug ID 1819 |
| `tp53_filtered.csv` | TP53 mutation records associated with eligible cell models |

The processed datasets established the foundation for subsequent
data integration and exploratory analysis.


# 3. Data Integration

## 3.1 Integration Objective

The objective of data integration was to construct a unified
analytical dataset containing drug-response measurements, cancer
cell model characteristics, and TP53 mutation information.

The filtered GDSC2 dataset served as the primary dataset, with
individual drug-response observations representing the unit of
analysis.

The standardized model_id variable was used to establish relationships
between the three datasets.

## 3.2 Mutation Record Aggregation

Initial inspection of the filtered mutation dataset revealed that
individual cell lines could contain multiple TP53 mutation records.

| TP53 Records per Cell Line | Number of Cell Lines |
|---|---:|
| 1 | 561 |
| 2 | 79 |
| 3 | 5 |
| **Total** | **645** |

Directly merging individual mutation records with drug-response
observations could introduce unintended row duplication.

For example, a cell line tested against three compounds and containing
two TP53 mutation records would produce six observations through an
unaggregated merge.

To prevent this issue, TP53 mutation records were aggregated by
model_id before integration.

The aggregation process generated the following variables.

| Variable | Description |
|---|---|
| model_id | Unique cell model identifier |
| TP53_Record_Count | Number of recorded TP53 mutations |
| TP53_Effects | Distinct mutation effect categories |
| TP53_Protein_Mutations | Recorded protein-level alterations |

Aggregation reduced 734 individual mutation records to 645 unique
cell-model summaries while preserving mutation counts and associated
annotations.

## 3.3 Dataset Merging

Data integration was performed through sequential left joins using
model_id as the common identifier.

### Stage 1 — Cell Model Metadata Integration

The filtered GDSC2 dataset was merged with cell model metadata to
incorporate tissue classification, cancer type, patient identifiers,
and experimental model information.

### Stage 2 — TP53 Mutation Integration

The aggregated TP53 mutation dataset was merged with the combined
drug-response and cell model metadata dataset.

### Stage 3 — Mutation Status Classification

Mutation-record availability was evaluated using information from
the complete mutation summary dataset.

A categorical variable named Mutation_Record_Status was created
to distinguish the three mutation-record groups.

### Dataset Dimensions During Integration

| Integration Stage | Rows | Columns |
|---|---:|---:|
| Filtered GDSC2 dataset | 2,695 | 6 |
| Aggregated TP53 dataset | 645 | 4 |
| Following metadata integration | 2,695 | 12 |
| Following TP53 integration | 2,695 | 15 |
| Following mutation-status classification | 2,695 | 16 |

The use of left joins preserved the original drug-response
observations throughout the integration process.

## 3.4 Mutation Status Classification

Cell lines were assigned to one of three mutually exclusive
mutation-record categories.

| Classification | Definition |
|---|---|
| TP53 Recorded | At least one recorded TP53 mutation |
| Other Mutations Only | Recorded mutations in other genes without a recorded TP53 mutation |
| No Mutation Records | No matching mutation records in the available mutation dataset |

This classification distinguished the absence of recorded TP53
mutations from the absence of available mutation information.

### Distribution by Unique Cell Line

| Mutation Status | Cell Lines | Percentage |
|---|---:|---:|
| TP53 Recorded | 645 | 66.63% |
| Other Mutations Only | 305 | 31.51% |
| No Mutation Records | 18 | 1.86% |
| **Total** | **968** | **100.00%** |

### Distribution by Drug-Response Observation

| Mutation Status | Observations |
|---|---:|
| TP53 Recorded | 1,798 |
| Other Mutations Only | 846 |
| No Mutation Records | 51 |
| **Total** | **2,695** |

Cell lines without mutation records were retained within the
integrated dataset for descriptive analysis and subsequently
excluded from the primary statistical comparison.

## 3.5 Integration Validation

Following integration, validation procedures were conducted to
evaluate whether the merging process introduced unintended
duplication, missing information, or inconsistent observations.

| Validation Measurement | Result |
|---|---:|
| Original drug-response observations | 2,695 |
| Integrated observations | 2,695 |
| Observations lost during integration | 0 |
| Unintended additional observations | 0 |
| Unique cell models | 968 |
| Duplicate model–drug combinations | 0 |
| Missing LN_IC50 values | 0 |
| Missing AUC values | 0 |
| Missing tissue classifications | 0 |
| Missing cancer types | 0 |
| Missing patient identifiers | 0 |
| Inconsistent TP53 record counts | 0 |

The original drug-response observation count was preserved throughout
integration.

Mutation record counts were independently compared against the
filtered TP53 dataset to verify the consistency of aggregated
mutation information.

All 734 TP53 mutation records were reconciled across the 645
TP53-recorded cell lines.

## 3.6 Final Integrated Dataset

The completed analytical dataset was exported as
`integrated_dataset.csv`.

| Dataset Characteristic | Count |
|---|---:|
| Total Observations | 2,695 |
| Total Variables | 16 |
| Unique Cell Lines | 968 |
| Unique Patient Identifiers | 968 |
| Tissue Categories | 28 |
| Cancer Types | 42 |
| Detailed Cancer Classifications | 168 |
| Selected Compounds | 3 |

### Final Dataset Schema

| Variable | Description |
|---|---|
| model_id | Unique cell model identifier |
| CELL_LINE_NAME | Original GDSC2 cell-line name |
| DRUG_ID | Compound identifier |
| DRUG_NAME | Compound name |
| LN_IC50 | Natural logarithm of IC50 |
| AUC | Area under the fitted dose-response curve |
| patient_id | Associated patient identifier |
| model_name | Standardized cell model name |
| tissue | Tissue classification |
| cancer_type | General cancer classification |
| cancer_type_detail | Detailed cancer classification |
| model_type | Experimental model classification |
| TP53_Record_Count | Number of recorded TP53 mutations |
| TP53_Effects | Aggregated mutation effects |
| TP53_Protein_Mutations | Aggregated protein alterations |
| Mutation_Record_Status | Mutation-record classification |

## 3.7 Integration Summary

The integration process produced a unified dataset containing
2,695 drug-response observations across 968 unique cancer cell lines.

The resulting dataset preserved the original response measurements,
incorporated relevant biological classifications, and maintained
information concerning mutation frequency and mutation effects.

The completed dataset was subsequently used for exploratory data
analysis, statistical evaluation, and predictive modeling preparation.
