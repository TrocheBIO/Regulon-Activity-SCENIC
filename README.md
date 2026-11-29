# Regulon-Activity-SCENIC
## Human Single-Cell pySCENIC Multi-Dataset Analysis

A computational framework for identifying transcription factor–target gene regulatory networks and analysing transcription factor regulon activity across multiple human cancer-associated epithelial–mesenchymal transition (EMT) and mesenchymal–epithelial transition (MET) models using **pySCENIC**.

This repository contains Python scripts for data preparation, quality control, gene regulatory network inference, motif enrichment, regulon activity scoring, network analysis, cross-dataset comparison, and visualisation.

---

## 1. Project Overview

The objective of this project is to investigate transcriptional regulatory networks associated with EMT/MET and epithelial plasticity across multiple human single-cell RNA-sequencing datasets.

The analysis uses the **Single-Cell Regulatory Network Inference and Clustering (SCENIC)** workflow to:

- Infer transcription factor (TF)–target gene relationships.
- Identify motif-supported transcription factor regulons.
- Quantify regulon activity at the single-cell level.
- Examine positive and negative TF–target expression associations.
- Screen candidate EMT/MET-associated transcription factors.
- Compare regulatory networks across different experimental models and conditions.
- Visualise transcription factor expression and regulon activity using UMAP embeddings.

The repository provides a unified and reusable workflow for analysing the included datasets.

## 2. Datasets

The analysis includes four human single-cell RNA-sequencing datasets.

| Dataset | GEO Accession | Cell Model | Experimental Condition |
|---|---|---|---|
| A549_TGFB1 | [GSE147405](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147405) | A549 lung adenocarcinoma | TGFB1 time course |
| A549_TNF | [GSE147405](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147405) | A549 lung adenocarcinoma | TNF time course |
| A549_EGF | [GSE147405](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147405) | A549 lung adenocarcinoma | EGF time course |
| MCF10A | [GSE213753](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213753) | MCF10A mammary epithelial cells | GBC dose/concentration-associated conditions |

The three A549 datasets represent separate treatment-specific analyses from GSE147405. The MCF10A dataset is obtained from GSE213753.

Time-course metadata are retained to enable the investigation of transcriptional regulatory changes across experimental time points, including treatment-withdrawal conditions where available.

## 3. Analysis Workflow

The repository implements the following analysis pipeline:

### Step 1. Data Acquisition and Preparation
- Download expression matrices and corresponding metadata from GEO.
- Prepare expression matrices in cells × genes format.
- Align cell identifiers between expression matrices and metadata.

### Step 2. Quality Control
- Calculate the number of detected genes per cell.
- Calculate total transcript counts.
- Calculate mitochondrial gene expression percentages.
- Apply appropriate quality-control filtering.

### Step 3. Gene Regulatory Network Inference
- Infer TF–target gene relationships using **GRNBoost2**.
- Use a human transcription factor list to guide network inference.
- Generate TF–target adjacency tables containing importance scores.

### Step 4. Motif Enrichment and Regulon Identification
- Perform cis-regulatory motif enrichment using **cisTarget**.
- Identify motif-supported TF–target interactions.
- Generate transcription factor regulons.
- Retain positive and negative modules using the `--all_modules` option.

### Step 5. Regulon Activity Calculation
- Convert inferred regulons into GMT format.
- Calculate single-cell regulon activity using **AUCell**.
- Generate cell-by-regulon activity matrices.

### Step 6. TF–Target Correlation Analysis
- Calculate TF–target expression correlations using the pySCENIC `add_cor` command.
- Combine GRNBoost2 importance scores with correlation signs.
- Generate signed TF–target regulatory network tables.

### Step 7. Candidate TF Screening
- Screen candidate EMT/MET-associated transcription factors.
- Evaluate TF expression across cells.
- Identify TFs represented in inferred regulatory networks and AUCell regulon matrices.

### Step 8. Regulon Activity Analysis
- Summarise regulon activity across cells.
- Compare regulon activity across experimental conditions and time points.
- Examine differences in regulon activity across datasets.

### Step 9. Cross-Dataset Regulon Comparison
- Identify shared and dataset-specific regulons.
- Compare TF–target gene sets.
- Calculate Jaccard similarity to quantify regulatory target overlap.

### Step 10. Visualisation
- Plot candidate TF expression on existing UMAP coordinates.
- Plot AUCell regulon activity on existing UMAP coordinates.
- Generate individual and combined multi-panel visualisations.

---

## 4. Repository Structure

The repository uses a flat structure for the Python scripts.

```text
Regulon-Activity-SCENIC/
│
├── README.md
├── requirements.txt
│
├── dataset_sources.py
├── prepare_SCENIC_input.py
├── quality_control.py
│
├── run_GRNBoost2.py
├── run_cisTarget.py
├── convert_regulons_to_GMT.py
├── run_AUCell.py
│
├── add_correlations.py
├── generate_signed_GRN.py
│
├── screen_candidate_TFs.py
├── analyse_regulon_activity.py
├── compare_regulons.py
│
├── plot_TF_expression_UMAP.py
└── plot_regulon_activity_UMAP.py
```

The scripts generate separate data and results directories when executed. Large expression matrices, external databases, and analysis outputs are not included in the GitHub repository.

## 5. Software Requirements

### Python Environment

- Python: **3.10**
- pySCENIC: **0.12.1**

Python 3.10 is recommended for compatibility with the pySCENIC environment used in the analysis.

### Python Dependencies

| Package | Version | Purpose |
|---|---|---|
| pyscenic | 0.12.1 | GRN inference, cisTarget, AUCell and correlation analysis |
| numpy | <2.0 | Numerical computation |
| pandas | <2.0 | Data manipulation and matrix processing |
| scipy | Unpinned | Sparse matrix operations |
| pyarrow | Unpinned | Feather database support |
| requests | Unpinned | GEO data downloading |
| matplotlib | Unpinned | Data visualisation |
| seaborn | Unpinned | Statistical plotting and visualisation |

## 6. Transcription Factor List and cisTarget Databases

### Human Transcription Factor List

The human transcription factor list used for GRN inference is:

```text
allTFs_hg38.txt
```

- Total transcription factors in the list: **1,892**
- Genome reference: hg38
- The number of TFs detected in each expression matrix varies depending on dataset coverage and preprocessing.

The TF list is an external input and should be downloaded separately.

### cisTarget Ranking Database

The human motif-ranking database used in the analysis is:

```text
hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
```

Database characteristics:

- Genome assembly: hg38
- Regulatory search space: 10 kb upstream and 10 kb downstream
- Database version: v10
- Database type: clustered motif-ranking database

### Motif Annotation Database

The motif annotation file used is:

```text
motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl
```

Both cisTarget database files are external resources and must be obtained separately.

## 7. Key Analysis Parameters

| Analysis Component | Method / Parameter |
|---|---|
| GRN inference | GRNBoost2 |
| TF list | allTFs_hg38.txt |
| Number of TFs in list | 1,892 |
| Motif enrichment | cisTarget |
| Ranking database | hg38 v10 clustered, ±10 kb |
| Motif annotation | motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl |
| Regulon selection | Positive and negative modules |
| Regulon activity | AUCell |
| TF–target correlation | pySCENIC add_cor |
| Signed network | GRNBoost2 importance × correlation sign |

### Signed Regulatory Network

The signed regulatory network incorporates the TF–target correlation coefficient into the GRNBoost2 network.

The signed importance is calculated as:

```text
Signed importance = GRNBoost2 importance × sign(correlation)
```

Positive correlation produces a positive signed edge, while negative correlation produces a negative signed edge.

**Important:** Correlation-based signs represent positive or inverse expression associations. They should not be interpreted as definitive evidence of direct transcriptional activation or repression.

## 8. Python Scripts and Their Functions

| Script | Description |
|---|---|
| `dataset_sources.py` | Defines dataset sources and downloads the configured GEO files. |
| `prepare_SCENIC_input.py` | Prepares expression matrices and metadata for SCENIC analysis. |
| `quality_control.py` | Calculates QC metrics and performs cell filtering. |
| `run_GRNBoost2.py` | Infers TF–target gene regulatory networks using GRNBoost2. |
| `run_cisTarget.py` | Performs motif enrichment and identifies regulons. |
| `convert_regulons_to_GMT.py` | Converts regulon output into GMT format. |
| `run_AUCell.py` | Calculates single-cell regulon activity scores. |
| `add_correlations.py` | Calculates TF–target expression correlations. |
| `generate_signed_GRN.py` | Generates signed TF–target regulatory networks. |
| `screen_candidate_TFs.py` | Screens candidate EMT/MET-associated TFs. |
| `analyse_regulon_activity.py` | Summarises regulon activity across cells and conditions. |
| `compare_regulons.py` | Compares regulons and target-gene overlap across datasets. |
| `plot_TF_expression_UMAP.py` | Visualises TF expression on precomputed UMAP coordinates. |
| `plot_regulon_activity_UMAP.py` | Visualises AUCell regulon activity on precomputed UMAP coordinates. |


## 9. UMAP Visualisation

Both UMAP plotting scripts use precomputed coordinates.

### TF Expression UMAP

`plot_TF_expression_UMAP.py`

Visualises the expression of selected transcription factors across cells using the existing UMAP embedding.

### Regulon Activity UMAP

`plot_regulon_activity_UMAP.py`

Visualises AUCell regulon activity scores across cells using the same precomputed UMAP embedding.

Cell identifiers must match between the expression/AUCell matrices and UMAP coordinate files.

The scripts do not recalculate PCA, neighbourhood graphs or UMAP coordinates.

## 10. Recommended Execution Order

The recommended workflow is:

```text
1. dataset_sources.py
          |
          v
2. prepare_SCENIC_input.py
          |
          v
3. quality_control.py
          |
          v
4. run_GRNBoost2.py
          |
          v
5. run_cisTarget.py
          |
          v
6. convert_regulons_to_GMT.py
          |
          v
7. run_AUCell.py
          |
          v
8. add_correlations.py
          |
          v
9. generate_signed_GRN.py
          |
          v
10. screen_candidate_TFs.py
          |
          v
11. analyse_regulon_activity.py
          |
          v
12. compare_regulons.py
          |
          v
13. plot_TF_expression_UMAP.py
          |
          v
14. plot_regulon_activity_UMAP.py
```

Some downstream analyses can be performed independently once their required input files are available.

Refer to the individual Python scripts for command-line arguments and input/output file paths.

## 11. Reproducibility Notes

For consistent analysis across datasets:

1. Use the same human TF list and compatible cisTarget databases.
2. Maintain consistent expression matrix orientation (cells × genes) for GRN inference and AUCell.
3. Verify cell identifiers before combining expression, metadata and UMAP coordinates.
4. Preserve treatment time points and withdrawal conditions in the metadata.
5. Record dataset-specific QC thresholds and filtering decisions.
6. Use matching expression matrices and cell populations across GRN inference, correlation calculation and AUCell.
7. Verify regulon naming conventions before performing cross-dataset comparisons.
8. Use the same precomputed UMAP coordinates when reproducing previous visualisations.

The scripts provide a generalised framework. Dataset-specific input paths, metadata columns, and intermediate file formats should be checked against the actual files before execution.

## 12. Data Sources and References

- **GSE147405:** [NCBI Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147405)
- **GSE213753:** [NCBI Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213753)
- **pySCENIC:** [GitHub repository](https://github.com/aertslab/pySCENIC)
- **SCENIC documentation:** [SCENIC documentation](https://scenic.aertslab.org/)
- **cisTarget resources:** [Aerts lab resources](https://resources.aertslab.org/)

Please cite the original dataset publications, pySCENIC methodology and relevant cisTarget resources when using this workflow in research publications ;)

---

## Acknowledgements

This repository brings together computational workflows for investigating transcriptional regulatory networks and regulon activity associated with EMT/MET and epithelial plasticity across human single-cell RNA seq data.
