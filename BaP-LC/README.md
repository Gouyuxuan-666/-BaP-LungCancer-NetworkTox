# BaP-Lung Cancer: Network Toxicology + Multi-Layer Evidence

## Overview
This pipeline identifies and validates molecular mediators of Benzo[a]pyrene (BaP)-related lung cancer through a 7-layer evidence framework.

## Analysis Pipeline (v8b)
- **9 datasets**: 8 GEO (GPL570+GPL96) + TCGA-LUAD
- **2,251 samples** (1,903 tumors / 348 normals)
- **11,502 common genes**

## Evidence Layers
| Layer | Method | Result |
|-------|--------|--------|
| 1. DEG | limma + ComBat | 1,446 DEGs |
| 2. WGCNA | blockwiseModules | ME14, r=-0.265 |
| 3. ML | Random Forest | AUC = 0.96 |
| 4. dCor | Distance Correlation | SULF1 r=0.71 |
| 5. PC | Causal Discovery | 51 edges |
| 6. E-value | Sensitivity Analysis | 2.55 (COL11A1) |
| 7. Stability | Stability Selection | 31 features |

## Additional Analyses
- **Immune**: ssGSEA 22 cell types, ADH1B-Mast cells r=0.67
- **Survival**: TCGA-LUAD (n=500, 183 events), C-index=0.68
- **Drug**: DSigDB enrichment (retinoic acid/estradiol/quercetin)
- **HPA**: FHL1/CAV1 HIGH in lung tissue
- **MR**: Gene-locus analysis (DEGs = transcriptomic biomarkers)

## Scripts
| Script | Purpose |
|--------|---------|
| `run_baplc_v8b_tcga.R` | Main ML pipeline (DEG+WGCNA+RF+dCor+PC+E-value+Stability+BMA) |
| `run_immune_v8b.R` | ssGSEA immune infiltration (22 cell types) |
| `run_survival_v8b.R` | TCGA-LUAD prognostic model (KM+Cox+Lasso) |
| `run_MR_v2.R` | Gene-locus Mendelian Randomization |
| `run_drug_target.R` | Drug enrichment via enrichR/DSigDB |
| `_process_gtex4.R` | GTEx lung normal sample processing |

## Data Sources
- GEO: GSE10072, GSE19188, GSE19804, GSE30219, GSE31210, GSE37745, GSE50081, GSE68465
- TCGA: LUAD RNA-seq (log2TPM)
- GTEx: v8 Lung normal (578 samples)
- HPA: normal_tissue IHC data

## Server
- AutoDL container, 377GB RAM
- R 4.6.1
- Key packages: limma, sva, WGCNA, randomForest, GSVA, survminer, ieugwasr
