# Bioinformatics_project
# Group 10 Bioinformatics Project: Comparative Transcriptomics & Pathway Enrichment in Human Breast Cancer

## Project Overview
This repository contains a reproducible, end-to-end comparative transcriptomic analysis of **primary human breast carcinoma vs. patient-matched adjacent normal breast tissue** using NCBI GEO dataset **`GSE15852`**. The pipeline spans raw data acquisition and probe-to-gene mapping, preprocessing and quality control, exploratory data analysis, paired differential gene expression testing, pathway enrichment, and patient-grouped machine learning tissue classification.

> **Primary Deliverable:** The complete, end-to-end executed pipeline combining all group stages is located in **`notebooks/Integrated_main.ipynb`**.

---

## Authoritative Dataset Summary (`GSE15852`)
* **Source & Platform:** NCBI Gene Expression Omnibus `GSE15852` | Platform `GPL96` (Affymetrix Human Genome U133A Array)
* **Sample Design:** **86 total samples** from **43 breast cancer patients** (43 Primary Breast Tumor biopsies paired with 43 Patient-Matched Adjacent Normal Breast Tissue biopsies)
* **Assay Type:** Normalized continuous microarray expression intensities
* **Core Dataset Files (`data/`):**
  * `data/expression_matrix.csv` — Gene-level expression matrix (`Gene_Symbol` rows × `GSM` sample columns)[cite: 2]
  * `data/metadata.csv` — Sample annotations (`sample_id`, `sample_title`, `patient_id`, `condition`, `label`, `source_tissue`)[cite: 2]
  * `data/dataset_manifest.md` — Detailed dataset provenance, variable definitions, and paired experimental design documentation[cite: 2]

---

## Repository Structure
```text
Bioinformatics_project/
├── data/
│   ├── person2/                     # Preprocessed & QC-filtered outputs (Stage 3)[cite: 2]
│   ├── person3/                     # Exploratory data analysis figures & summaries (Stage 4)[cite: 2]
│   ├── person4/                     # Paired differential expression results (Stage 5)[cite: 2]
│   ├── person5/                     # Pathway enrichment & functional analysis outputs (Stage 6)[cite: 2]
│   ├── dataset_manifest.md          # Dataset provenance, variables & pairing documentation[cite: 2]
│   ├── expression_matrix.csv        # Master gene expression matrix (Genes x 86 Samples)[cite: 2]
│   └── metadata.csv                 # Master sample metadata (86 Samples, 43 Patient Pairs)[cite: 2]
├── notebooks/
│   ├── Integrated_main.ipynb        # ★ MASTER NOTEBOOK: Complete integrated pipeline (Stages 1–8)
│   ├── 01_data_acquisition.ipynb    # Stage 1–2: NCBI GEO download, GPL96 mapping & metadata curation[cite: 3]
│   ├── 02_preprocessing.ipynb       # Stage 3: Preprocessing, filtering & quality control[cite: 3]
│   ├── 03_eda.ipynb                 # Stage 4: Exploratory data analysis & visualization[cite: 3]
│   ├── 05_pathways.ipynb            # Stage 6: Pathway enrichment & biological interpretation[cite: 3]
│   ├── 06_machine_Learning.ipynb    # Stage 7: Machine learning classification & baseline comparison[cite: 3]
│   └── main.ipynb                   # Initial repository skeleton template[cite: 3]
├── scripts/
│   └── run_eda.py                   # Standalone Python script for automated EDA execution[cite: 4]
├── requirements-eda.txt             # Python package dependencies for EDA environment
└── README.md
