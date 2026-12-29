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
