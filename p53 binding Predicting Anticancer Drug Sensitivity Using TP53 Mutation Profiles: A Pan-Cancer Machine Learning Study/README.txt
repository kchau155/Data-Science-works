# Pan-Cancer Analysis of TP53 Mutations and Anticancer Drug Sensitivity

An independent data science project investigating the relationship between
TP53 mutations, molecular characteristics, and anticancer drug sensitivity
across human cancer cell lines.

| Project Information | Description |
|---|---|
| Domain | Bioinformatics, Pharmacogenomics, Precision Oncology |
| Machine Learning | Supervised Learning — Regression |
| Programming Language | Python |
| Primary Data Sources | GDSC2, Cell Model Passports |
| Project Status | In Development — Data Preparation and Integration |

## 1. Project Overview

The TP53 gene encodes the tumor suppressor protein p53, which plays a
critical role in maintaining genomic stability through the regulation
of DNA repair, cell cycle arrest, and apoptosis.

Mutations affecting TP53 are among the most common genetic alterations
observed in human cancers. These mutations can disrupt normal cellular
regulation and influence how cancer cells respond to therapeutic
compounds.

However, cancer cells possessing similar TP53 mutation classifications
can exhibit substantially different drug sensitivities. Differences in
mutation characteristics, gene expression, tissue of origin, and
regulatory activity may contribute to this variation.

This project investigates whether incorporating additional molecular
information improves the prediction of anticancer drug sensitivity
beyond conventional TP53 mutation status.

The analysis combines publicly available pharmacogenomic datasets,
statistical methods, and supervised machine learning to evaluate the
predictive contribution of different biological features.

## 2. Research Question

> How much predictive information does TP53 mutation status provide
> for anticancer drug sensitivity across cancer cell lines, and does
> incorporating mutation characteristics and baseline gene expression
> improve predictive performance across cancer types?

### Research Objectives

- Investigate the relationship between TP53 mutation status and
  anticancer drug sensitivity.
- Determine whether drug sensitivity differs across TP53 mutation
  categories.
- Examine whether the predictive contribution of TP53 varies across
  drugs with different mechanisms of action.
- Evaluate whether additional molecular characteristics improve
  predictive performance.
- Assess model generalization across cancer types excluded from
  training.

## 3. Scientific Background

Previous research has demonstrated that p53 regulation depends on
multiple biological factors, including DNA binding, chromatin
accessibility, gene expression, and cellular context.

TP53 mutations also produce heterogeneous functional consequences,
including loss of function, dominant-negative effects, and potential
gain-of-function properties.

These observations raise questions regarding the effectiveness of
representing TP53 mutation status as a single binary variable.

Furthermore, existing pharmacogenomic research has identified
considerable variation in drug sensitivity among cancer cell lines
possessing wild-type TP53.

This project investigates whether preserving additional biological
information can improve the accuracy and generalizability of drug
sensitivity predictions.

## 4. Datasets

### Genomics of Drug Sensitivity in Cancer (GDSC2)

The GDSC2 dataset provides experimental drug sensitivity measurements
across human cancer cell lines.

Relevant attributes include:

- SANGER_MODEL_ID
- CELL_LINE_NAME
- DRUG_ID
- DRUG_NAME
- LN_IC50
- AUC

**Source:** [Genomics of Drug Sensitivity in Cancer](https://www.cancerrxgene.org/)

**Dataset:** [GDSC2 Fitted Dose Response — Release 8.5](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx)

### Cell Model Passports

Cell Model Passports provides molecular and biological
characterizations of cancer cell models.

Relevant information includes:

- Cell model identifiers
- Tissue of origin
- Cancer classifications
- Gene mutations
- Mutation classifications
- Protein alterations

**Source:** [Cell Model Passports](https://cellmodelpassports.sanger.ac.uk/downloads)

### Additional Molecular Data

Baseline gene expression data may be incorporated during subsequent
modeling experiments, subject to dataset availability and compatibility.

Potential supplementary source:

- [Cancer Dependency Map (DepMap)](https://depmap.org/portal/)

## 5. Drug Selection

Three anticancer compounds were selected to investigate drug
sensitivity across different biological mechanisms.

| Drug | GDSC2 ID | Mechanism of Action |
|---|---:|---|
| Cisplatin | 1005 | DNA crosslinking and DNA damage |
| Docetaxel | 1007 | Microtubule stabilization |
| Nutlin-3a (-) | 1047 | Inhibition of the MDM2-p53 interaction |

The selection allows comparisons between compounds that interact
with different cellular processes.

An additional Docetaxel screening entry, identified by drug ID 1819,
is retained separately for potential sensitivity analysis.

## 6. Target Variable

The primary prediction target is `LN_IC50`, the natural logarithm of
the fitted half-maximal inhibitory concentration.

IC50 represents the concentration of a compound required to produce
50% inhibition of the measured biological activity under the
experimental assay conditions.

Within comparable measurements for the same drug:

- Lower IC50 values indicate greater drug sensitivity.
- Higher IC50 values indicate reduced drug sensitivity.

Drug sensitivity is treated as a continuous regression problem to
preserve quantitative information and avoid introducing arbitrary
classification thresholds.

## 7. Data Preparation

The data preparation process consists of auditing, filtering,
cleaning, and integrating multiple pharmacogenomic datasets.

### Data Auditing

- Examination of dataset dimensions and attribute types.
- Identification of missing and unknown values.
- Detection of duplicate observations.
- Examination of repeated cell-line and drug combinations.
- Verification of drug identifiers.
- Assessment of available cell-line coverage.

### Data Cleaning

- Selection of relevant anticancer compounds.
- Extraction of relevant drug response attributes.
- Separation of alternative drug screening entries.
- Export of filtered datasets for subsequent analysis.

### Data Integration

The integration stage will combine drug sensitivity measurements,
cell model metadata, and TP53 mutation information using compatible
cell model identifiers.

Mutation records will be aggregated as appropriate to prevent
unintended duplication of drug response observations during dataset
integration.

## 8. Proposed Methodology

### Exploratory Data Analysis

The exploratory analysis will investigate:

- Distribution of drug sensitivity measurements.
- Frequency of TP53 mutations.
- Distribution of mutation categories.
- Representation of different cancer types.
- Differences in sensitivity between wild-type and mutated TP53
  populations.
- Relationships between molecular characteristics and drug response.

### Feature Engineering

The project will progressively introduce biological features to
measure their individual and combined predictive contributions.

| Experiment | Feature Set |
|---|---|
| Baseline 0 | Training-set median prediction |
| Baseline 1 | Cancer type |
| Experiment 1 | Cancer type and TP53 mutation status |
| Experiment 2 | Previous features and mutation characteristics |
| Experiment 3 | Previous features and baseline gene expression |

Each compound will initially be evaluated independently.

### Candidate Machine Learning Models

- Dummy Regressor
- Multiple Linear Regression
- Elastic Net Regression
- Random Forest Regression
- XGBoost Regression

Model selection will consider predictive performance,
interpretability, and generalization.

## 9. Model Evaluation

### Evaluation Metrics

| Metric | Purpose |
|---|---|
| Mean Absolute Error (MAE) | Primary measure of prediction error |
| Root Mean Squared Error (RMSE) | Evaluate larger prediction errors |
| R-squared (R²) | Measure explained variation |

### Validation Strategy

Two complementary validation strategies are planned.

**Group-Based Cross-Validation**

Cell-line identifiers will be used to prevent observations from the
same cell line from appearing in both training and evaluation sets.

**Leave-One-Cancer-Type-Out Validation**

Individual cancer types will be excluded from training and used
for evaluation to investigate model generalization across different
biological populations.

### Data Leakage Prevention

Features derived from the drug response experiment will be excluded
from the predictive feature sets.

These include:

- AUC
- Z_SCORE
- Drug response curve fitting errors
- Other target-derived measurements

Data preprocessing, feature selection, and model fitting will be
performed within the appropriate training folds.

## 10. Project Workflow

```mermaid
flowchart TD
    A[Data Acquisition] --> B[Data Quality Audit]
    B --> C[Data Cleaning]
    C --> D[Dataset Integration]
    D --> E[Exploratory Data Analysis]
    E --> F[Feature Engineering]
    F --> G[Baseline Modeling]
    G --> H[Machine Learning Experiments]
    H --> I[Cross-Cancer Validation]
    I --> J[Results and Interpretation]
```

## 11. Data Processing Scripts

| Script | Responsibility |
|---|---|
| DataAudit.py | Dataset inspection and data quality assessment |
| DataCleaning.py | Drug selection, attribute filtering, and dataset export |
| DataIntegration.py | Inspection and preparation of datasets for integration |

### Input Files

- `GDSC2_fitted_dose_response_27Oct23.xlsx`
- `model_list_20261013.csv`
- `mutations_summary_20260724.zip`

### Current Processed Outputs

- `gdsc_filtered.csv`
- `docetaxel_alternative.csv`

## 12. Project Progress

- [x] Research topic selection
- [x] Preliminary literature review
- [x] Research question development
- [x] Initial dataset acquisition
- [x] Drug selection
- [x] Initial data auditing and filtering
- [ ] Dataset integration and verification
- [ ] Exploratory data analysis
- [ ] Statistical hypothesis testing
- [ ] Feature engineering
- [ ] Baseline model development
- [ ] Machine learning experiments
- [ ] Cross-cancer validation
- [ ] Model interpretation
- [ ] Final results and research report

## 13. Limitations

This project uses experimental cancer cell-line data. Its findings
cannot directly establish clinical treatment effectiveness or
individual patient outcomes.

Additional limitations include:

- Unequal representation of cancer types.
- Limited observations for uncommon TP53 mutations.
- Differences in experimental screening conditions.
- Missing molecular measurements.
- Potential variation in mutation annotations.
- Limited generalization from cell-line models to human tumors.

The analysis is intended for computational research and educational
purposes.

## 14. References

1. Hafner et al. (2020).
   [Identification of universal and cell-type specific p53 DNA binding](https://doi.org/10.1186/s12860-020-00251-8).
   BMC Molecular and Cell Biology.

2. Fischer and Sammons (2024).
   [Determinants of p53 DNA binding, gene regulation, and cell fate decisions](https://doi.org/10.1038/s41418-024-01326-1).
   Cell Death & Differentiation.

3. Tornesello (2025).
   [TP53 mutations in cancer: Molecular features and therapeutic opportunities](https://pmc.ncbi.nlm.nih.gov/articles/PMC11554381/).
   International Journal of Molecular Medicine.

4. Szwarc et al. (2023).
   [FAM193A is a positive regulator of p53 activity](https://doi.org/10.1016/j.celrep.2023.112230).
   Cell Reports.

## Author

**Kevin Chau**

University of Houston  
Computer Science — Data Science Focus  
Mathematics Minor

Independent Data Science Research Project
