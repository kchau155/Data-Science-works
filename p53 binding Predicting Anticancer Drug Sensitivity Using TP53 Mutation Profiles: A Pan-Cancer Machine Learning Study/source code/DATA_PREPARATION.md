# TP53 and drug response

How does drug response differ between cancer cell lines with a recorded TP53 mutation and those with mutations recorded only in other genes?

We combined drug responses, cell model metadata, and mutation records into `integrated_dataset.csv`. The file contains **2,695 responses from 968 cell lines** across 28 tissues and 42 cancer types. Each row represents one cell line tested against one compound.

[Data acquisition](#1-data-acquisition) · [Data cleaning](#2-data-cleaning) · [Data integration](#3-data-integration) · [Data dictionary](#data-dictionary)

## 1. Data acquisition

The [Genomics of Drug Sensitivity in Cancer (GDSC)](https://www.cancerrxgene.org/) project supplied the fitted drug responses. [Cell Model Passports](https://cellmodelpassports.sanger.ac.uk/) supplied the model descriptions and genomic records. The filenames identify the source snapshots used in this project.

| Source file | Role in the analysis |
|---|---|
| `GDSC2_fitted_dose_response_27Oct23.xlsx` | Identifies each model and drug and provides two fitted response measures |
| `model_list_20261013.csv` | Links each model to its tissue, cancer classification, and patient identifier |
| `mutations_summary_20260724.zip` | Identifies models with mutation records and provides variant annotations across genes |

### Compounds and outcomes

We selected Nutlin-3a (−) for its connection to the MDM2–p53 pathway. Cisplatin and Docetaxel provide comparisons with compounds that act through DNA crosslinking and microtubule stabilization, respectively.

The primary outcome was `LN_IC50`, the natural logarithm of the fitted concentration required for 50% inhibition. We retained `AUC`, the area under the fitted dose–response curve, as a secondary check. We compared mutation groups within each drug.

## 2. Data cleaning

We used Python and pandas to inspect column types, missing values, unique identifiers, duplicate rows, and repeated model–drug pairs. We kept the original files in `datasets/` and wrote derived files to `processed_data/`.

### Select one identifier per compound

The drug-name search returned two Docetaxel IDs. We compared their cell-line coverage, concentration ranges, and response measurements for overlapping lines. The primary analysis used ID 1007. We saved ID 1819 separately in `docetaxel_alternative.csv` so overlapping lines would contribute only once to the primary Docetaxel comparison.

| Compound | GDSC2 drug ID | Responses retained |
|---|---:|---:|
| Cisplatin | 1005 | 760 |
| Docetaxel | 1007 | 967 |
| Nutlin-3a (-) | 1047 | 968 |
| **Total** | | **2,695** |

We exported the drug and cell-line identifiers, their names, and both response measures to `gdsc_filtered.csv`. Drug coverage varied across cell lines. We retained all observed responses, including those from lines tested against fewer than three drugs.

### Standardize identifiers and filter mutations

We mapped `SANGER_MODEL_ID` to `model_id`, trimmed whitespace, standardized capitalization, and treated blank or unknown identifiers as missing. We restricted the mutation data to the models represented in the filtered drug screen.

**The order of filtering matters.** Before selecting TP53 records, we recorded which models appeared anywhere in the mutation file. This allowed us to distinguish a line with mutations in other genes from a line with no matching mutation records.

Filtering `gene_symbol` to `TP53` produced `tp53_filtered.csv` with 734 records across 645 models. No two records shared the same model, chromosome, position, reference allele, and alternative allele.

The protein label `p.?` appeared in 61 records across 60 cell lines. We retained their essential splice annotations and excluded the unspecified label from rankings of individual protein changes.

## 3. Data integration

### Summarize mutations before joining

A cell line can have several mutations and several drug responses. Joining both tables directly would turn three drug responses and two mutation records for one line into six rows. We grouped the TP53 records by `model_id` first, preserving the record count, distinct effects, and protein annotations.

| TP53 records per line | Cell lines | Mutation records |
|---|---:|---:|
| 1 | 561 | 561 |
| 2 | 79 | 158 |
| 3 | 5 | 15 |
| **Total** | **645** | **734** |

### Preserve one row per cell line and drug

We used the filtered responses as the left side of both joins. Each response could match at most one metadata row and one TP53 summary through `model_id`.

| Stage | Rows | Columns |
|---|---:|---:|
| Filtered GDSC2 responses | 2,695 | 6 |
| After joining model metadata | 2,695 | 12 |
| After joining TP53 summaries | 2,695 | 15 |
| After assigning mutation status | 2,695 | 16 |

### Assign mutation status

| Mutation record status | Classification rule | Cell lines | Share of lines | Response rows |
|---|---|---:|---:|---:|
| TP53 Recorded | At least one TP53 record | 645 | 66.63% | 1,798 |
| Other Mutations Only | Records for other genes and none for TP53 | 305 | 31.51% | 846 |
| No Mutation Records | No matching model in the mutation file | 18 | 1.86% | 51 |
| **Total** | | **968** | **100%** | **2,695** |

**Interpretation.** The reference group has no recorded TP53 mutation. These records alone cannot confirm wild-type TP53. We retained the 18 lines without mutation records in the integrated file and excluded them from the primary two-group analysis. This left 950 eligible lines before drug availability and tissue overlap restrictions.

### Validate the final dataset

| Check | Result |
|---|---|
| Response rows before and after both joins | 2,695 at each stage |
| Duplicate `model_id` and `DRUG_ID` pairs | 0 |
| Missing `LN_IC50` or `AUC` values among observed responses | 0 |
| Missing tissue, cancer type, or patient ID | 0 |
| TP53 counts compared with the filtered mutation file | All 734 records reconciled across 645 lines |

### Data dictionary

The 16 columns in `integrated_dataset.csv` describe four parts of each observation.

| Category | Fields | Meaning |
|---|---|---|
| Model | `model_id`, `CELL_LINE_NAME`, `model_name` | Common join key, GDSC2 name, and metadata name |
| Model | `patient_id`, `model_type` | Source patient identifier and model classification |
| Classification | `tissue`, `cancer_type`, `cancer_type_detail` | Tissue of origin, cancer category, and detailed diagnosis |
| Drug response | `DRUG_ID`, `DRUG_NAME` | GDSC2 compound identifier and name |
| Drug response | `LN_IC50`, `AUC` | Primary and secondary fitted response measures |
| Mutations | `TP53_Record_Count`, `TP53_Effects`, `TP53_Protein_Mutations` | Model-level count, consequence labels, and protein annotations |
| Mutations | `Mutation_Record_Status` | Three-group classification based on available records |

For cell-line summaries, count each `model_id` once. For drug-specific comparisons, use the observed rows for that compound.
