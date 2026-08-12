# BaP-Lung Cancer: Network Toxicology + Multi-Layer Evidence Framework

**Identification and Multi-Layer Validation of Molecular Mediators in Benzo[a]pyrene-Associated Lung Cancer**

**First Authors:** Jie Chen, Yuxuan Gou  
**Corresponding:** Jiangdong Wu, Tingting Luo  
**Affiliation:** Xinjiang Second Medical College

## Overview

This repository contains the complete computational pipeline for our study identifying and validating molecular mediators of BaP-associated lung carcinogenesis through a seven-layer evidence convergence framework.

### Pipeline Versions

| Version | Datasets | Samples | Key Features |
|---------|----------|---------|-------------|
| v1 (ETAP submission) | 4 GEO | 227 | 113 ML models, SHAP, docking, CIBERSORT |
| **v8b (Current)** | **8 GEO + TCGA + GTEx** | **2,251** | **7-layer evidence, ssGSEA, TCGA prognosis, drug enrichment, HPA, MR** |

## Repository Structure

```
├── scripts/                     # Original v1 pipeline (ETAP submission)
│   ├── 00_master.R              # Master orchestration script
│   ├── 01_ML_data_prep.R        # GEO download, ComBat merge
│   ├── 02_refer_ML_functions.R  # 12 base algorithm implementations
│   ├── 03_ML_113_models.R       # 113 pairwise-combination models
│   ├── 04_SHAP_analysis.R       # SHAP feature importance
│   ├── 05_volcano_ROC.R         # Volcano plots & ROC curves
│   ├── 06_CIBERSORT_pipeline.R  # Immune infiltration
│   └── 07_PPI_network.R         # STRING PPI network
├── BaP-LC/                      # v8b EXPANDED pipeline
│   ├── README.md                # Expanded pipeline documentation
│   ├── run_baplc_v8b_tcga.R     # Main ML pipeline (DEG+WGCNA+RF+dCor+PC+E-value+Stability+BMA)
│   ├── run_immune_v8b.R         # ssGSEA immune infiltration (22 cell types)
│   ├── run_survival_v8b.R       # TCGA-LUAD prognostic model (KM+Cox+Lasso)
│   ├── run_MR_v2.R              # Gene-locus Mendelian Randomization
│   ├── run_drug_target.R        # Drug enrichment (DSigDB/enrichR)
│   ├── _process_gtex4.R         # GTEx lung normal processing
│   └── data/                    # Analysis summaries and logs
└── paper_v9_upgraded.md         # Upgraded manuscript (9 datasets, 7-layer evidence)
```

## Seven-Layer Evidence Framework (v8b)

| Layer | Method | Package | Result |
|-------|--------|---------|--------|
| 1. DEG | limma + ComBat | limma, sva | 1,446 DEGs (925 up, 521 down) |
| 2. WGCNA | blockwiseModules | WGCNA | ME14, r = -0.265 |
| 3. ML | Random Forest | randomForest | AUC = 0.960 |
| 4. dCor | Distance Correlation | energy | SULF1 r = 0.71 |
| 5. PC | Causal Discovery | pcalg | 51 directed/partial edges |
| 6. E-value | Sensitivity Analysis | EValue | 2.55 (COL11A1, OR = 2.55) |
| 7. Stability | Stability + BMA | stabs, BMA | 31 stable features |

## Additional Analyses

- **Immune**: ssGSEA 22 cell types (n = 2,251), ADH1B-Mast cell r = 0.67
- **Survival**: TCGA-LUAD (n = 500, 183 events), C-index = 0.675, 19-gene Lasso-Cox signature
- **Drug**: DSigDB retinoic acid (FDR = 7.3e-04), estradiol, quercetin
- **HPA**: FHL1↑↑/CAV1↑↑ in lung alveolar cells, 10/30 genes protein-validated
- **MR**: DEGs positioned as transcriptomic biomarkers (not at GWAS loci)

## Top Genes (v8b, n = 2,251)

| Rank | Gene | RF Importance | Role |
|------|------|:---:|------|
| 1 | COL11A1 | 15.04 | ECM/collagen, prognostic |
| 2 | COL10A1 | 13.73 | ECM/collagen, prognostic |
| 3 | MME | 8.60 | CD10/neprilysin, drug target |
| 4 | **ADH1B** | 6.86 | Retinoic acid metabolism, docking -6.6 kcal/mol |
| 5 | FXYD1 | 6.38 | Ion transport regulator |
| 6 | MMP12 | 5.88 | Macrophage elastase |
| 7 | GPC3 | 5.60 | Glypican-3, prognostic |
| 8 | NRN1 | 5.14 | Neuritin, prognostic |

## Data Sources

| Source | Datasets | Samples |
|--------|----------|---------|
| GEO (GPL570) | GSE19188, GSE19804, GSE30219, GSE31210, GSE37745, GSE50081 | 1,126 tumors, 80 normals |
| GEO (GPL96) | GSE10072, GSE68465 | 501 tumors, 68 normals |
| TCGA-LUAD | UCSC Xena, log2 TPM | 300 tumors, 200 normals (subsampled) |
| GTEx v8 | Lung normal | 578 normals (validation) |
| IEU OpenGWAS | ieu-a-966 (ILCCO/TRICL) | 27,209 (11,348 cases) |

## Requirements

- **R >= 4.6.1**
- **Key packages**: limma, sva, WGCNA, randomForest, pROC, energy, stabs, pcalg, EValue, BMA, GSVA, survminer, glmnet, ieugwasr, enrichR, org.Hs.eg.db

## Citation

Manuscript in preparation. If you use this code, please cite:
> Chen J, Gou Y, et al. Identification and Multi-Layer Validation of Molecular Mediators in Benzo[a]pyrene-Associated Lung Cancer through Network Toxicology, Ensemble Machine Learning, and Evidence Convergence. (2026).
