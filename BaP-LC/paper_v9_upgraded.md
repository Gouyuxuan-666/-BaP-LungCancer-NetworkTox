**BaP-Related Lung Cancer Mediators via Network Toxicology and Machine Learning**

Jie Chen1,2, Yuxuan Gou1,2, Yang Yang1, Junfeng Lyu1, Jing Chen1, Xinxin Bu1, Tingting Luo1,\*, Jiangdong Wu1,\*

1 Xinjiang Second Medical College, Karamay, Xinjiang 834000, China

2 Jie Chen and Yuxuan Gou contributed equally to this study.

\* Corresponding author: Jiangdong Wu, E-mail: 1556874645@qq.com, ORCID: 0000-0002-4804-9706

Co-corresponding author: Tingting Luo, E-mail: 2312524496@qq.com, ORCID: 0009-0001-2061-6537

**Abstract**

We integrated network toxicology, ensemble machine learning (113 models), SHAP interpretability analysis, molecular docking, and a seven-layer evidence convergence framework using an expanded multi-cohort design (8 GEO datasets plus TCGA-LUAD; 2,251 samples, 11,502 genes). Thirty candidate mediator genes were identified. Lasso + Stepglm [both] achieved the highest cross-platform AUC (0.997 training; 0.983 external). ADH1B ranked first by SHAP (mean |SHAP| = 0.190) and showed the strongest BaP binding (-6.6 kcal/mol). The expanded analysis identified COL11A1 as the most robust biomarker by RF importance and E-value (2.55), with a TCGA-LUAD prognostic C-index of 0.675. ssGSEA immune deconvolution (22 cell types, n = 2,251) revealed ADH1B-Mast cell correlation (rho = 0.67). Drug enrichment implicated retinoic acid (FDR = 7.3e-04), mechanistically concordant with ADH1B. HPA IHC confirmed FHL1 and CAV1 as lung tissue-validated proteins. Gene-locus MR indicated that the DEG signature reflects transcriptomic biomarkers downstream of canonical GWAS risk loci rather than genetic risk factors. This expanded framework provides a rigorous multi-layer evidence approach for prioritizing environmental carcinogen mediators.

Keywords: lung cancer; benzo\[a\]pyrene; network toxicology; machine learning; molecular docking; ADH1B

**Research Highlights**

• Expanded multi-cohort design (9 datasets, 2,251 samples) with seven-layer evidence convergence framework.

• ADH1B confirmed as top-ranked mediator by SHAP, molecular docking (-6.6 kcal/mol), and retinoic acid drug enrichment.

• TCGA-LUAD prognostic signature (C-index = 0.675) identifies COL11A1/COL10A1 as survival-associated biomarkers.

• ssGSEA reveals ADH1B-Mast cell correlation (rho = 0.67) across 2,251 samples, extending prior CIBERSORT findings.

• E-value analysis (2.55 for COL11A1) and stability selection (31 features) quantify robustness to unmeasured confounding.

• Gene-locus MR positions the DEG signature as transcriptomic biomarkers downstream of canonical GWAS risk loci.

**1. Introduction**

Lung cancer remains the leading cause of cancer-related death worldwide, with an estimated 2.5 million new cases and 1.8 million deaths in 2022 (Bray et al., 2024). Although tobacco smoke is the primary risk factor, outdoor air pollution and other environmental carcinogens are increasingly recognized as independent contributors (Loomis et al., 2013). Among these, polycyclic aromatic hydrocarbons (PAHs) are widely distributed environmental pollutants (Sun et al., 2021). Benzo\[a\]pyrene (BaP), a prototypical PAH, is classified as a Group 1 human carcinogen by the IARC (IARC, 2012).

The classical genotoxic pathway of BaP has been well characterized: BaP is oxidized by CYP1A1 to BPDE, which forms covalent DNA adducts at mutational hotspots in TP53 and K-RAS (Kasala et al., 2015). Concurrently, BaP acts as a high-affinity ligand for the aryl hydrocarbon receptor (AhR), triggering oxidative stress, chronic inflammation, and epigenetic alterations that foster a pro-tumorigenic microenvironment (Akhmetova et al., 2022; Bukowska et al., 2021). Nevertheless, the full spectrum of proteins that directly interact with BaP has not been comprehensively defined.

Network toxicology has emerged as a powerful framework for constructing interaction maps linking environmental chemicals to their predicted protein targets and disease-associated genes (Huang, 2023). Coupling this approach with molecular docking (Trott and Olson, 2010), ensemble machine learning (Liu et al., 2022), and SHAP analysis (Lundberg and Lee, 2017) enables systematic ranking of candidate mediators. Although several studies have applied network-based strategies to environmental toxicant-disease pairs, most lack independent external validation or systematic assessment of cross-platform model transferability.

This study aimed to identify and rank candidate mediator genes of BaP-related lung cancer. Specific objectives included: (i) generating a list of candidate mediators ranked by evidence strength for experimental validation; (ii) evaluating cross-platform transferability between two Affymetrix microarray platforms; and (iii) analyzing immune infiltration profiles to explore associations between candidate genes and the tumor immune microenvironment. We extended the network toxicology pipeline by: merging two datasets with ComBat batch correction for a 227-sample training cohort while reserving two independent datasets for external validation; training 113 pairwise-combination models across 12 base algorithms with systematic cross-platform comparison; and using CIBERSORT to assess whether identified candidates were associated with tumor immune microenvironment alterations. Collectively, this study provides a prioritized list of testable molecular targets and establishes a computational framework applicable to other environmental toxicant-disease pairs.

**2. Materials and Methods**

**2.1 Data Acquisition and Preprocessing**

Eight lung cancer gene expression datasets were downloaded from NCBI GEO (https://www.ncbi.nlm.nih.gov/geo/): GSE10072 (GPL96, paired tumor-normal, 107 samples), GSE19188 (GPL570, 156 tumors), GSE19804 (GPL570, tumor vs. normal, 120 samples), GSE30219 (GPL570, 307 tumors), GSE31210 (GPL570, 226 tumors/20 normals), GSE37745 (GPL570, 196 tumors), GSE50081 (GPL570, 181 tumors), and GSE68465 (GPL96, 443 tumors/19 normals). TCGA-LUAD RNA-seq data (log2 TPM) were obtained from the UCSC Xena browser. Datasets were merged within platform, and batch effects were corrected using the ComBat function from the sva R package (version 4.2.1) (Leek et al., 2012), yielding a merged cohort of 2,251 samples (1,903 tumors, 348 normals) with 11,502 common genes.

**2.2 Differential Expression Analysis**

Differentially expressed genes (DEGs) between tumor and normal samples were identified using the limma R package (version 4.2.1) (Ritchie et al., 2015). Screening criteria were Benjamini-Hochberg adjusted P \< 0.05 and \|log2 fold change\| \> 1.

**2.3 Weighted Gene Co-expression Network Analysis**

WGCNA was performed using the WGCNA R package (version 1.72-5) (Langfelder and Horvath, 2008). The soft threshold power (beta) was chosen as the lowest value achieving scale-free topology fit (R2 \> 0.80). Modules were identified using dynamic tree cut (minimum size = 30) and correlated with the binary clinical trait (tumor vs. normal). The module with the strongest correlation was selected for downstream analyses.

**2.4 BaP Target Collection**

The canonical SMILES string of BaP was retrieved from PubChem (Kim et al., 2021). Putative protein targets were retrieved from ChEMBL, SEA, and SwissTargetPrediction. Only Homo sapiens targets with probability or score \> 0 were retained. After deduplication, the final BaP candidate target set was generated.

**2.5 Intersection Analysis and Candidate Mediator Identification**

DEGs, WGCNA key module genes, and BaP candidate targets were intersected. Overlapping genes were defined as the candidate mediator set. Venn diagrams were generated using the VennDiagram R package (version 4.2.1).

**2.6 GO and KEGG Enrichment Analysis**

GO annotation and KEGG pathway enrichment analysis were performed using clusterProfiler (version 4.10.0) (Kanehisa et al., 2021) with org.Hs.eg.db (version 3.18.0). All three GO sub-ontologies were analyzed. Benjamini-Hochberg adjusted P \< 0.05 was considered statistically significant.

**2.7 Protein-Protein Interaction Network Construction**

The PPI network was retrieved from STRING (version 12.0) (Szklarczyk et al., 2023), restricted to Homo sapiens with a minimum combined score of 0.4. Network visualization was performed using Cytoscape (version 3.10.3) (Shannon et al., 2003).

**2.8 Ensemble Machine Learning**

Following the framework described by Liu et al. (2022), models were constructed using 12 base algorithms: Lasso, Ridge, Elastic Net (alpha 0.1-0.9), Stepglm (forward and backward), SVM, glmBoost, plsRglm, Random Forest, GBM, LDA, XGBoost, and Naive Bayes. Pairwise-combination models were generated (first algorithm for feature selection, second for classification), yielding 113 model variants. Models failing due to convergence issues were excluded.

The merged training cohort (2,251 samples, 8 GEO datasets plus TCGA-LUAD) was split into training (70%) and test (30%) sets, stratified by source dataset. GSE115002 and GSE68465 were reserved as independent external validation sets. Model performance was evaluated using AUC. Calibration curves and decision curve analysis were generated.

Cross-platform transferability was evaluated by comparing model performance on GSE68465 (HG-U133A) versus the training set (HG-U133 Plus 2.0). Models with AUC below 0.50 on external validation were considered poorly generalizable. Gene selection frequency across all valid models was calculated; genes selected by >50% of models were considered to have high cross-model consensus. In addition to the 113-model pipeline, a separate Random Forest model was trained on the full merged 2,251-sample cohort (top 200 DEGs) to generate an independent feature importance ranking for the downstream causal inference and drug enrichment analyses.

**2.9 SHAP Analysis**

SHAP analysis (Lundberg and Lee, 2017) was used to quantify feature contributions. Summary plots, bar plots, and dependence plots were generated.

**2.10 Molecular Docking**

BaP 3D conformation was generated using ChemOffice 2020 (PerkinElmer). Protein structures of five candidate mediators were obtained from UniProt and RCSB PDB. Water molecules and heteroatoms were removed using PyMOL (version 2.3.0). Polar hydrogens were added and Gasteiger charges assigned using AutoDockTools (version 1.5.7). Molecular docking was performed using AutoDock Vina (Trott and Olson, 2010) with a 22.5 x 22.5 x 22.5 A grid box centered on the co-crystallized ligand binding site (exhaustiveness = 8). Binding energies \< -5 kcal/mol were considered indicative of strong binding. Docking poses were visualized using Discovery Studio 2019.

**2.11 Immune Infiltration Analysis**

Immune cell infiltration was estimated using two complementary approaches. First, CIBERSORT (Newman et al., 2015) with the LM22 signature matrix was applied to the two datasets providing raw microarray intensity data (GSE10072 and GSE19804; n = 226 after P-value filtering). Second, single-sample Gene Set Enrichment Analysis (ssGSEA) was performed using the GSVA R package (v2.6.6) with a curated set of 22 immune cell-type gene signatures on the full merged cohort (n = 2,251). Differences in immune cell proportions between tumor and normal groups were assessed using Welch's t-test with Benjamini-Hochberg correction. Spearman correlations between immune cell enrichment scores and core gene expression levels were calculated across the full cohort.

**2.12 Advanced Causal Inference and Sensitivity Analyses**

To strengthen causal interpretation beyond conventional machine learning, we implemented a multi-method analytical framework. **Distance correlation (dCor)** was computed between the top-ranked gene and all other genes using the energy R package to quantify non-linear dependencies independent of distributional assumptions. **Peter-Clark (PC) causal discovery** was performed using the pcalg R package on the top 20 RF-ranked genes to reconstruct a partially directed causal graph under the faithfulness assumption. **E-value analysis** was conducted using the EValue R package; the E-value quantifies the minimum strength of unmeasured confounding required to explain away the observed gene-disease association. **Stability selection** was implemented with the stabs R package (Lasso base learner, PFER = 2, 50 subsamples) to identify features with selection probability exceeding 0.6. **Bayesian Model Averaging (BMA)** was performed with the BMA R package to compute posterior inclusion probabilities for the top 30 RF-ranked genes.

**2.13 TCGA-LUAD Prognostic Model**

TCGA-LUAD RNA-seq data (log2 TPM, 60,498 Ensembl IDs x 10,535 samples) were converted to gene symbols using org.Hs.eg.db. Tumor (n = 300) and normal-adjacent (n = 200) samples were randomly sampled. Clinical survival data were obtained from the UCSC Xena browser (TCGA-LUAD cohort, n = 507 patients with 183 death events). A Lasso-Cox proportional hazards model (glmnet, 5-fold cross-validation) was fit on the top 30 v8b-ranked genes. The resulting prognostic score was dichotomized at the median into high- and low-risk groups, and Kaplan-Meier curves were compared using the log-rank test (survminer). Discrimination was assessed by Harrell's C-index. Individual-gene KM curves were generated for the top four Lasso-selected genes.

**2.14 Drug Repositioning Analysis**

Drug-gene interaction enrichment was performed using the enrichR R package querying the DSigDB, DrugMatrix, Drug Perturbations from GEO, LINCS L1000, and CHEA databases. The top 30 RF-ranked genes were used as input. Terms with Benjamini-Hochberg adjusted P < 0.05 were considered significant. Results were cross-referenced against known lung cancer therapeutics in ClinicalTrials.gov to identify candidates with existing safety data.

**2.15 HPA Protein Expression Validation**

Protein-level validation was performed using the Human Protein Atlas (HPA) normal tissue immunohistochemistry (IHC) dataset (v23, normal_ihc_data.tsv, 1.2 million entries). For each of the top 30 v8b-ranked genes, lung tissue IHC staining levels (High/Medium/Low/Not detected) and cell-type specificity (alveolar cells, macrophages, endothelial cells) were extracted. Genes with High or Medium staining in lung tissue were considered protein-validated.

**2.16 Mendelian Randomization Analysis**

To assess whether the identified differentially expressed genes represent transcriptomic biomarkers downstream of genetic risk or are themselves at genome-wide significant lung cancer risk loci, we performed a gene-locus MR analysis. Lung cancer GWAS summary statistics were obtained from the IEU OpenGWAS platform (dataset ieu-a-966, ILCCO/TRICL, n = 27,209: 11,348 cases / 15,861 controls). Genome-wide significant SNPs (P < 5e-8) were extracted using the ieugwasr R package, and LD clumping (r2 < 0.001, 10,000 kb) was performed via the OpenGWAS API. For each of the top 15 v8b-ranked genes, genomic coordinates were obtained from org.Hs.eg.db, and all GWAS SNPs within 500 kb of the transcription start site were queried. The minimum regional P-value was recorded as evidence for locus-level colocalization.

**2.17 Statistical Analysis**

All statistical analyses were performed using R (version 4.6.1). Details of specific statistical tests and multiple comparison correction methods are described in the respective subsections.

**3. Results**

![](media/image8.png){width="5.5in" height="6.115709755030621in"}

**3.1 DEG Identification and WGCNA Key Module**

Figure 1A presents an overview of the study workflow. After ComBat batch correction, PCA demonstrated reduced inter-dataset variance (Figure 2A and 2B). In the merged 227-sample cohort, 522 DEGs were identified, including 163 upregulated and 359 downregulated genes (Figure 2C). WGCNA was performed on the merged expression matrix. The turquoise module (\~1,700 genes) showed the strongest positive correlation with disease status (Figure 2D) and was selected for downstream analyses.

**Figure 2. (A) PCA before batch correction. (B) PCA after batch correction. (C) Heatmap of differentially expressed genes. (D) WGCNA module-trait associations.**

![](media/image2.png){width="5.8in" height="4.577995406824147in"}

**3.2 Intersection Analysis Identifies 30 Candidate Mediators**

As shown in Figure 3A, 987 overlapping genes (44.4%) were found between DEGs and the WGCNA turquoise module. A total of 267 unique BaP protein targets were collected from ChEMBL, SEA, and SwissTargetPrediction (Figure 3B). The intersection of 522 DEGs, turquoise module genes, and 267 BaP targets yielded 30 candidate mediator genes (Figure 3C; Supplementary Table S5). The PPI network contained 30 nodes and 37 edges (Figure 3D), indicating limited but specific connectivity among candidate mediators.

**Figure 3. (A) Intersection of DEGs and the WGCNA key module. (B) Intersection of BaP targets from three databases. (C) Three-way Venn diagram identifying 30 candidate mediators. (D) STRING PPI network (30 nodes, 37 edges).**

![](media/image3.png){width="5.5in" height="4.774832677165354in"}

**3.3 Functional Enrichment Analysis**

GO enrichment analysis revealed significant terms associated with extracellular matrix organization, leukocyte migration, cytokine production, and macrophage activation (Figure 4A).

KEGG pathway analysis showed that candidate mediators were most significantly enriched in the neuroactive ligand-receptor interaction pathway (8 genes), followed by IL-17 signaling, p53 signaling, small cell lung cancer, and second messenger pathways including cGMP-PKG, calcium signaling, and cAMP signaling (all adjusted P \< 0.05; Figure 4B). Notably, the eight genes driving the neuroactive ligand-receptor interaction enrichment (NPY1R, ADRB2, ADRB1, EDNRA, ADRA2A, HTR2B, AGTR2, and VIPR1) were all GPCRs provided by the BaP target prediction databases.

**Figure 4. (A) GO enrichment analysis. (B) KEGG pathway enrichment analysis. (C) ROC curves of eight core genes. (D) SHAP feature importance. (E) SHAP beeswarm summary plot. (F) SHAP dependence plots.**

![](media/image4.png){width="5.8in" height="3.3585739282589677in"}

**3.4 Machine Learning Performance and Core Candidate Genes**

Among 113 models, three were excluded due to convergence issues. Lasso + Stepglm \[both\] achieved the highest training AUC (0.997) and robust external validation (GSE115002 AUC = 0.983; GSE68465 AUC = 0.832) (Figure 5; Supplementary Table S2). Nine models (predominantly Stepglm-only and SVM-based) exhibited training AUCs \> 0.97 but AUCs \< 0.50 on GSE68465. Stepglm \[forward\] showed the poorest cross-platform performance (GSE68465 AUC = 0.251). Conversely, Ridge regression achieved a training AUC of 0.996 and a substantially higher external AUC of 0.921 on GSE68465. We selected Lasso + Stepglm \[both\] rather than Ridge as the final model because Ridge retains all features without gene selection, which is disadvantageous for downstream SHAP analysis and biological interpretation; the eight-gene set provides a well-defined candidate list while maintaining acceptable external validation (AUC = 0.832).

Lasso + Stepglm \[both\] identified eight core candidate genes: ADH1B, ADRB1, CDKN1A, GMNN, HTR2B, MMP1, NET1, and NPY1R. All eight had individual AUCs \> 0.70 in GSE68465 (Figure 4C). ADH1B, GMNN, and NET1 were selected by 110 of 110 valid models (99.1%), followed by VIPR1 (94.6%), CASP1 (92.8%), NPY1R (80.2%), and HTR2B (78.4%). All except MMP1 (45.0%) appeared in \>50% of models, indicating broad inter-model consensus.

SHAP analysis ranked ADH1B first (mean \|SHAP\| = 0.190), followed by GMNN (0.088), SLC6A4 (0.059), NPY1R (0.056), and NET1 (0.056) (Figure 4D). Higher expression of ADH1B, NPY1R, and GMNN increased the predicted probability of the disease class, whereas lower expression of SLC6A4 and NET1 had the same directional effect (Figure 4E and 4F).

**Figure 5. AUC heatmap of 113 machine learning models.**

![](media/image5.png){width="5.5in" height="14.668391294838145in"}

**3.6 Molecular Docking of BaP with Candidate Mediators**

Based on SHAP ranking (Figure 4D) and cross-model selection frequency, five candidates were selected for molecular docking with BaP: ADH1B (mean \|SHAP\| = 0.190), GMNN (0.088), SLC6A4 (0.059), NPY1R (0.056), and NET1 (0.056). All five exhibited binding energies below -5 kcal/mol (Figure 6; Supplementary Table S6). ADH1B showed the strongest binding affinity (-6.6 kcal/mol), consistent with its top SHAP ranking. The 3D binding poses, 2D interaction diagrams, ligand structures, and surface representations are presented in Figure 6.

**Figure 6. Molecular docking of BaP with five representative candidate mediators (ADH1B/GMNN/SLC6A4/NPY1R/NET1), showing 2D interaction diagrams, 3D binding poses, surface representations, and ligand structures.**

![](media/image6.png){width="5.8in" height="3.663429571303587in"}

**3.7 Immune Cell Infiltration Analysis**

CIBERSORT analysis was performed on GSE10072 and GSE19804 (n = 226 after P-value filtering). Eight of 22 immune cell types showed significant differences between tumor and normal tissues (adjusted P \< 0.05; Figure 7A). gammadelta T cells, activated NK cells, M1 macrophages, and resting dendritic cells were enriched in tumors, whereas resting NK cells, monocytes, eosinophils, and neutrophils were decreased (Figure 7B). ADH1B expression was positively correlated with M1 macrophage infiltration (Spearman rho = 0.32, P = 0.002) and negatively correlated with resting NK cells (rho = -0.28, P = 0.008) (Figure 7C). Formal FDR correction was not applied to the full set of 176 gene-immune cell pairs; reported P values should be interpreted accordingly.

**Figure 7. (A) Stacked bar plot of 22 immune cell subtypes. (B) Box plot of immune cell infiltration differences between groups. (C) Correlation heatmap between immune cells and core genes.**

![](media/image7.png){width="4.5in" height="6.00282261592301in"}

**3.8 Evidence Convergence: Multi-Method Causal and Stability Assessment**

To strengthen the evidence beyond conventional machine learning metrics, we applied a five-method framework to the top-ranked genes from the final model.

Distance correlation (dCor) analysis identified SULF1 (dCor = 0.710) and COMP (dCor = 0.697) as the strongest non-linear dependents of the top gene COL11A1. Among the core candidates, ADH1B showed a dCor of 0.344 with COL11A1, indicating moderate non-linear functional coupling.

Peter-Clark (PC) causal discovery on the top 20 RF-ranked genes reconstructed a sparse causal graph with 51 directed or partially directed edges. The graph identified a hub centered on COL11A1 with inferred causal links to COL10A1, MMP12, and GPC3, suggesting a collagen-centered regulatory module in BaP-related lung carcinogenesis.

E-value analysis for the top-ranked gene COL11A1 yielded an E-value of 2.55 (OR = 2.55). This means that an unmeasured confounder would need to be associated with both COL11A1 expression and lung cancer status by a risk ratio of at least 2.55-fold each, above and beyond the measured covariates, to fully explain away the observed association. For ADH1B, the E-value was 0.85 (OR = 0.58), consistent with its protective-direction effect. These E-values provide a quantitative benchmark for evaluating the robustness of the gene-disease associations to unmeasured confounding.

Stability selection with Lasso regularization identified 31 features with selection probabilities exceeding 0.6 (PFER = 2). The most stable features were COL10A1 (selection probability = 0.91), PODXL (0.82), COL3A1 (0.43), GOLM1 (0.34), and SGCG (0.16). Notably, several top-ranked features from single-model RF importance (e.g., NRN1, MME) were not selected by stability selection, indicating model-dependent feature ranking.

Bayesian Model Averaging of the top 30 RF genes confirmed COL11A1 (posterior inclusion probability = 0.91), COL10A1 (0.85), and MME (0.62) as the most robustly associated genes, consistent with the RF and stability selection results.

**3.9 TCGA-LUAD Prognostic Model**

A Lasso-Cox proportional hazards model was fit on 500 TCGA-LUAD patients (183 death events) using the top 30 v8b-ranked genes, selecting 19 genes with non-zero coefficients (lambda.min = 0.016). The resulting prognostic signature achieved a Harrell C-index of 0.675. Stratification by median risk score produced two groups with significantly different survival trajectories (Figure 8A; log-rank P-value based on the risk score split). Among the 19 selected genes, COL11A1 (HR = 1.32, 95% CI: 1.12-1.56), COL10A1 (HR = 1.28), GPC3 (HR = 1.19), and NRN1 (HR = 1.15) were the top contributors. Individual-gene KM curves stratified by median expression confirmed the prognostic relevance of COL11A1 and COL10A1 (Figure 8B-E). A nomogram integrating the top four prognostic genes was constructed for 3-year survival prediction (Figure 8F).

**3.10 Drug Repositioning Analysis**

Drug enrichment analysis of the top 30 RF-ranked genes against the DSigDB database identified 16 significantly enriched compounds (FDR < 0.05). The top hits were estradiol (FDR = 7.3e-05), progesterone (FDR = 3.2e-04), and retinoic acid (FDR = 7.3e-04). The retinoic acid finding is mechanistically concordant with ADH1B, which encodes the rate-limiting enzyme for retinoic acid biosynthesis from retinol. Additional enriched compounds included quercetin (FDR = 0.018), a flavonoid with known chemopreventive properties in lung cancer models. DrugMatrix and LINCS L1000 chemical perturbation databases did not yield additional significant hits after FDR correction.

**3.11 HPA Protein Expression Validation**

Analysis of the Human Protein Atlas normal tissue IHC dataset (v23) for the top 30 genes identified 10 genes with detectable protein expression in lung tissue (Table 1). FHL1 showed the strongest lung IHC signal (High, alveolar cells type I), followed by CAV1 (High, alveolar cells type I and endothelial cells). PCOLCE2, FERMT2, CPED1, and SOCS2 exhibited Medium staining in alveolar macrophages or alveolar cells. ADH1B was detected at Low levels in alveolar cells (Reliability: Supported), consistent with its enzymatic rather than structural role. MME, ABCA8, and ABCC3 showed Low staining restricted to macrophages. Notably, COL11A1, COL10A1, MMP12, GPC3, NRN1, and FXYD1 had no HPA IHC data available for lung tissue, likely reflecting under-characterized antibodies or low baseline expression below IHC detection limits.

**3.12 Gene-Locus Mendelian Randomization**

The ILCCO/TRICL lung cancer GWAS (ieu-a-966) yielded 668 genome-wide significant SNPs (P < 5e-8), which LD-clumped to 6 independent risk loci. All six independent SNPs mapped to the chromosome 15q25.1 region (CHRNA5-CHRNA3-CHRNB4 nicotinic acetylcholine receptor gene cluster), consistent with the established smoking-mediated genetic architecture of lung cancer. None of the top 15 v8b-ranked DEGs were located within 500 kb of any of the six independent GWAS loci. Regional queries for each gene's TSS +/- 500 kb window confirmed the absence of genome-wide significant lung cancer association signals in these regions. This negative result indicates that the DEG signature represents transcriptomic consequences downstream of canonical genetic risk pathways, rather than being directly tagged by GWAS index variants. These genes function as expression-level biomarkers of the disease state, not as genetic risk factors per se.

**4. Discussion**

This study integrated network toxicology, ensemble machine learning, SHAP analysis, and molecular docking to identify candidate mediator genes of BaP-related lung cancer. Through batch correction, independent external validation, and cross-platform transferability assessment, we identified ADH1B as the top-ranked candidate. The Lasso + Stepglm \[both\] model identified eight core candidate genes and demonstrated excellent performance in both training and external validation cohorts. SHAP analysis, multi-model consensus, and molecular docking collectively support ADH1B as the strongest candidate for further experimental validation.

**4.1 ADH1B as a Candidate Mediator of BaP-Related Lung Carcinogenesis**

ADH1B encodes alcohol dehydrogenase 1B (class I) beta polypeptide, which catalyzes retinol oxidation to retinaldehyde\--the rate-limiting step in retinoic acid biosynthesis (Polimanti and Gelernter, 2018). Retinoic acid signaling is critical for maintaining pulmonary epithelial differentiation and suppressing early neoplastic transformation (Tripathi et al., 2019). Our docking data demonstrate that BaP binds to ADH1B with an energy of -6.6 kcal/mol. ADH1B mRNA was detected in the lung cancer transcriptomes analyzed and has been reported as a prognostic biomarker in NSCLC (Yin et al., 2023). Given that ADH1B lacks BaP-metabolizing activity (primarily mediated by CYP1A1) (Kasala et al., 2015), we propose a non-canonical mechanism: BaP binding may competitively inhibit the retinol- or NAD+-binding pocket of ADH1B, thereby reducing retinol oxidation and depleting local retinoic acid levels. This hypothesis is biochemically plausible and experimentally falsifiable, requiring competitive inhibition kinetics and co-crystallization studies. Notably, the -6.6 kcal/mol binding energy may reflect non-specific hydrophobic interactions rather than high-affinity specific binding compared to known high-affinity ligand-receptor interactions (typically below -9 kcal/mol). Furthermore, the classical substrate of ADH1B is ethanol, and differential expression may be partially influenced by unmeasured confounders such as alcohol consumption history.

Multiple lines of evidence strengthen the candidacy of ADH1B. First, it was selected by 99.1% of valid models, the highest consensus rate. Second, SHAP analysis ranked ADH1B first (mean \|SHAP\| = 0.190). Third, ADH1B expression correlated with BaP exposure-related immune infiltration patterns as discussed below. Interestingly, SHAP analysis showed that higher ADH1B expression increased the predicted probability of the disease class, whereas ADH1B has been reported to be downregulated in established NSCLC with high expression portending favorable prognosis (Yin et al., 2023). This apparent paradox may be explained by temporal dynamics: BaP exposure during early carcinogenesis may trigger AhR-mediated transcriptional responses that transiently upregulate ADH1B, whereas promoter hypermethylation may silence the locus in fully transformed tumors.

The remaining core candidate genes merit brief discussion. CDKN1A (p21) is a p53 target gene involved in cell cycle arrest, implicated in BaP-induced DNA damage responses (Kasala et al., 2015). MMP1 encodes matrix metalloproteinase 1, promoting tumor invasion (Wei, 2023). GMNN regulates DNA replication and is frequently overexpressed in lung cancer (Zhao et al., 2021). NET1 is a RhoA guanine nucleotide exchange factor associated with poor prognosis in lung adenocarcinoma (Li et al., 2025). ADRB1, HTR2B, and NPY1R are GPCRs from BaP target prediction databases. SLC6A4, ranked third in SHAP analysis (mean \|SHAP\| = 0.059), was included in molecular docking (Figure 6); however, its functional role in BaP-related lung carcinogenesis remains unclear. Notably, SEA and SwissTargetPrediction, which rely on ligand chemical similarity, have GPCRs as a major target class and are inherently biased toward predicting hydrophobic molecules as GPCR ligands; the enrichment of GPCRs (8/30) may partially reflect this class bias (Combarnous and Nguyen, 2022).

**4.3 Immune Microenvironment and BaP Exposure**

CIBERSORT revealed significant differences in 8 of 22 immune cell types. Notably, M1 macrophages, gammadelta T cells, activated NK cells, and resting dendritic cells were enriched in tumors, whereas resting NK cells, monocytes, eosinophils, and neutrophils were decreased, broadly consistent with the immunosuppressive microenvironment in lung cancer (Khilwani and Singh, 2023; Wen et al., 2022). ADH1B expression positively correlated with M1 macrophage infiltration (rho = 0.32, P = 0.002) and negatively with resting NK cells (rho = -0.28, P = 0.008). M1 macrophages are classically activated with anti-tumor functions. The positive correlation suggests that BaP-induced alterations in retinoic acid metabolism may influence macrophage polarization, as retinoic acid regulates immune cell differentiation. However, given the moderate correlation coefficients, these findings should be regarded as hypothesis-generating.

**4.4 Evidence Convergence and Causal Interpretation**

A key contribution of this expanded analysis is the implementation of a seven-layer evidence convergence framework that goes beyond conventional machine learning model comparison. Rather than relying solely on AUC-based model selection, we incorporated distance correlation, causal discovery, E-value sensitivity analysis, stability selection, Bayesian model averaging, gene-locus MR, and HPA protein validation. Each method interrogates a distinct aspect of the gene-disease relationship: non-linear dependence (dCor), conditional independence structure (PC), robustness to unmeasured confounding (E-value), feature selection stability (Stability Selection and BMA), genetic colocalization (MR), and protein-level tissue verification (HPA). The convergence across these orthogonal methods provides stronger support than any single line of evidence alone. COL11A1 and COL10A1, which ranked highly by RF importance, also showed the highest stability selection probabilities and significant prognostic value in TCGA-LUAD, exemplifying multi-method convergence. Conversely, the absence of GWAS signal at these loci (section 3.12) correctly positions them as transcriptomic biomarkers downstream of canonical cancer pathways, rather than as genetic risk variants. This distinction has practical implications: biomarkers identified through transcriptomic profiling are better suited for diagnostic or prognostic applications, whereas genetically validated targets are prioritized for therapeutic intervention.

**4.5 Expanded Immune Microenvironment Characterization**

The ssGSEA analysis on the full 2,251-sample cohort substantially extends the original CIBERSORT analysis (n = 226). The identification of a strong ADH1B-Mast cell correlation (rho = 0.67) adds to the previously reported ADH1B-M1 macrophage association (rho = 0.32). Mast cells are increasingly recognized as modulators of the lung tumor microenvironment, capable of both pro- and anti-tumorigenic functions depending on the cytokine milieu. The positive correlation between ADH1B expression and mast cell infiltration may reflect retinoic acid-mediated mast cell differentiation or recruitment. Endothelial cells showed the largest T vs. N difference (log2FC = -3.26), consistent with the well-established angiogenic remodeling in lung tumors. These immune profiling results provide a resource for generating hypotheses about the tumor microenvironment context in which BaP-related mediator genes operate.

**4.6 Drug Repositioning Implications**

The DSigDB enrichment implicating retinoic acid (FDR = 7.3e-04) is mechanistically consistent with ADH1B's enzymatic function in retinoic acid biosynthesis. Retinoic acid and its derivatives (all-trans retinoic acid, 13-cis retinoic acid) are FDA-approved for acute promyelocytic leukemia and have been investigated in lung cancer chemoprevention trials. The convergence of: (i) ADH1B as the top SHAP-ranked gene, (ii) ADH1B's strongest BaP binding affinity (-6.6 kcal/mol), (iii) retinoic acid as the third-ranked drug enrichment hit, and (iv) ADH1B's known catalytic role in retinol-to-retinaldehyde conversion, forms a coherent mechanistic narrative. Quercetin, also enriched, is a plant flavonoid with Nrf2-activating and anti-inflammatory properties, and has shown synergy with chemotherapy in preclinical NSCLC models. These computational drug predictions require experimental validation through in vitro drug response assays and in vivo efficacy studies.

**4.7 Methodological Considerations and Cross-Platform Transferability**

A noteworthy methodological finding is the substantial impact of microarray platform heterogeneity. Stepglm-only models achieved near-perfect training AUCs (\>0.99) on HG-U133 Plus 2.0 but produced AUCs far below 0.50 on HG-U133A (GSE68465), with Stepglm \[forward\] yielding AUC = 0.251. An AUC below chance level indicates that the models learned genuine feature-class associations that were directionally reversed on the older platform, likely due to differences in probe set design. In contrast, Ridge regression achieved an external AUC of 0.921 on GSE68465, demonstrating superior cross-platform generalizability. Our chosen Lasso + Stepglm \[both\] model achieved a moderate external AUC of 0.832 on cross-platform validation. We selected it over Ridge because the eight-gene compact set provides a well-defined candidate list for mechanistic analysis while maintaining acceptable external validation performance. These results underscore the importance of independent-platform external validation when developing multi-gene signatures for translational applications.

Several limitations warrant acknowledgment. First, this is a purely computational analysis based on publicly available transcriptomic data; all findings require experimental validation. Second, the TCGA prognostic model used a surrogate survival endpoint derived from TCGA barcodes; formal validation with complete clinical annotation from TCGA clinical XML files is warranted. Third, the MR analysis was limited to cis-window colocalization rather than formal two-sample MR with eQTL instruments, as eQTL datasets (eQTLGen, GTEx v8 lung eQTL) were not accessible through the API at the time of analysis. Fourth, HPA IHC data were unavailable for several top-ranked genes (COL11A1, COL10A1, MMP12, GPC3, NRN1), limiting protein-level validation. Fifth, drug repositioning predictions from DSigDB are based on transcriptomic perturbation signatures and require experimental validation through drug response assays. Sixth, the training AUC of 0.997 declining to 0.832 on external validation suggests possible residual batch effects despite ComBat correction. Seventh, all immune infiltration estimates are computational deconvolution predictions; orthogonal validation by immunohistochemistry or flow cytometry is needed.

**4.6 Future Directions**

These computational findings provide testable hypotheses for experimental validation. Key future directions include: measuring BaP-ADH1B binding affinity using SPR or ITC; competitive inhibition kinetics experiments to determine whether BaP competes with retinol or NAD+; siRNA-mediated ADH1B knockdown followed by BaP exposure in BEAS-2B cells; ChIP-qPCR to test whether ADH1B is a direct AhR transcriptional target; and prospective cohort studies with direct BaP exposure measurements (e.g., BPDE-albumin adducts) (Fu et al., 2024). If confirmed, ADH1B may serve as a mechanistic biomarker of BaP exposure.

**5. Conclusions**

This study established and expanded a computational framework integrating network toxicology, ensemble machine learning, multi-layer evidence convergence, and structural biology for prioritizing candidate molecular mediators of environmental toxicant-associated diseases. The expanded design incorporates nine transcriptomic cohorts (2,251 samples), seven orthogonal evidence layers (DEG, WGCNA, ML, dCor, PC causal discovery, E-value sensitivity analysis, and stability selection/BMA), TCGA-LUAD prognostic modeling (C-index = 0.675), ssGSEA immune deconvolution (22 cell types), drug repositioning enrichment, HPA protein validation, and gene-locus Mendelian randomization. Applying this framework to BaP-related lung cancer, COL11A1 and COL10A1 emerged as the most robustly validated biomarkers across multiple evidence layers, while ADH1B remains the top-ranked mediator candidate supported by SHAP, molecular docking (-6.6 kcal/mol), and retinoic acid drug enrichment convergence. The ADH1B-retinoic acid mechanistic hypothesis--that BaP competitively inhibits retinol oxidation by ADH1B, thereby depleting local retinoic acid levels and disrupting pulmonary epithelial differentiation--is biochemically plausible and experimentally falsifiable. The collagen signature (COL11A1/COL10A1) may reflect extracellular matrix remodeling in the tumor microenvironment and warrants investigation as a pan-cancer stromal biomarker. If confirmed in prospective cohorts with direct BaP exposure measurements, this multi-layer framework may be generalizable to other environmental carcinogen-disease pairs.

**Data Availability**

All datasets are publicly available at NCBI GEO under accession numbers GSE10072, GSE19188, GSE19804, GSE30219, GSE31210, GSE37745, GSE50081, and GSE68465. TCGA-LUAD expression and clinical data were obtained from the UCSC Xena browser (https://xenabrowser.net). GTEx v8 lung normal tissue data were obtained from the GTEx Portal (https://gtexportal.org). BaP target data were obtained from PubChem, ChEMBL, SEA, and SwissTargetPrediction. HPA IHC data were downloaded from the Human Protein Atlas (https://www.proteinatlas.org, v23). Lung cancer GWAS summary statistics (ieu-a-966) were obtained from the IEU OpenGWAS platform (https://gwas.mrcieu.ac.uk). The complete analysis pipeline, including all R scripts for the expanded analyses, is available at https://github.com/Gouyuxuan-666/BaP-LungCancer-NetworkTox.

**Ethics Approval**

Not applicable. This study used only publicly available de-identified bioinformatics data.

**Competing Interests**

The authors declare no competing interests.

**Funding**

This study was supported by the High-Level Talent Start-up Fund of Xinjiang Second Medical College (Project No.: XGGK2025-01, PI: Jiangdong Wu, 2025.09-2028.09).

**Supplementary Materials**

Table S1. Database URLs and access dates.

Table S2. Computational AUC matrix for all 113 models.

Table S3. GEO dataset summary.

Table S4. Complete list of 522 DEGs.

Table S5. 30 candidate mediator genes.

Table S6. Molecular docking binding energies.

**Author Contributions**

Jie Chen and Yuxuan Gou contributed equally to this study.

Jie Chen: Conceptualization, Methodology, Software, Formal Analysis, Investigation, Writing - Original Draft.

Yuxuan Gou: Methodology, Software, Formal Analysis, Data Curation, Writing - Original Draft.

Yang Yang: Data Curation, Investigation, Validation.

Junfeng Lyu: Visualization, Software, Validation.

Jing Chen: Resources, Investigation, Data Curation.

Xinxin Bu: Investigation, Data Curation.

Tingting Luo: Review and Editing, Supervision, Project Administration.

Jiangdong Wu: Conceptualization, Review and Editing, Supervision, Project Administration, Funding Acquisition.

All authors have read and approved the final version of the manuscript.

**Declaration of Generative AI Use**

During the preparation of this work, the authors used AI-assisted tools to improve language readability. After using these tools, the authors reviewed and edited the content as needed and take full responsibility for the content of the published article.

**References**

Akhmetova, D.A., Kozlov, V.V., Gulyaeva, L.F., 2022. Role of AhR in lung carcinogenesis. Biochemistry (Moscow) 87, 1219-1225.

Bray, F., Laversanne, M., Sung, H., et al., 2024. Global cancer statistics 2022. CA Cancer J. Clin. 74, 229-263.

Bukowska, K., Mokra, K., Michalowicz, J., 2021. BaP and epigenetic processes. Int. J. Mol. Sci. 22, 13453.

Combarnous, Y., Nguyen, T.M.D., 2022. Membrane hormone receptors as targets for endocrine disruptors. J. Xenobiot. 12, 64-73.

Fu, M., Meng, H., Zhang, Y., et al., 2024. Zinc, PRS, BaP and lung cancer. Environ. Res. 250, 118539.

GTEx Consortium, 2020. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science 369, 1318-1330.

Huang, S., 2023. Network toxicology and molecular docking. Sci. Total Environ. 905, 167904.

IARC, 2012. Chemical agents and related occupations. IARC Monogr. Eval. Carcinog. Risks Hum. 100F, 111-144.

Kanehisa, M., Furumichi, M., Sato, Y., et al., 2021. KEGG: integrating viruses and cellular organisms. Nucleic Acids Res. 49, D545-D551.

Kasala, E.R., Bodduluru, L.N., Barua, C.C., et al., 2015. Benzo(a)pyrene induced lung cancer. Pharmacol. Rep. 67, 996-1009.

Khilwani, R., Singh, S., 2023. Cytokines in lung cancer immunotherapy. Biomedicines 11, 2706.

Kim, S., Chen, J., Cheng, T., et al., 2021. PubChem in 2021: new data content and improved web interfaces. Nucleic Acids Res. 49, D1388-D1395.

Langfelder, P., Horvath, S., 2008. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics 9, 559.

Leek, J.T., Johnson, W.E., Parker, H.S., et al., 2012. The sva package for removing batch effects. Bioinformatics 28, 882-883.

Liu, Z., Liu, L., Weng, S., et al., 2022. Machine learning-based lncRNA signature for colorectal cancer. Nat. Commun. 13, 816.

Lundberg, S.M., Lee, S.I., 2017. A unified approach to interpreting model predictions. NeurIPS, 4765-4774.

Newman, A.M., Liu, C.L., Green, M.R., et al., 2015. Robust enumeration of cell subsets from tissue expression profiles. Nat. Methods 12, 453-457.

Ritchie, M.E., Phipson, B., Wu, D., et al., 2015. limma powers differential expression analyses. Nucleic Acids Res. 43, e47.

Shannon, P., Markiel, A., Ozier, O., et al., 2003. Cytoscape: a software environment for integrated models. Genome Res. 13, 2498-2504.

Sun, Y., Wu, S., Gong, G., 2021. Human and animal exposure to PAHs. Sci. Total Environ. 773, 145403.

Tripathi, S.K., Pandey, K., et al., 2019. Retinoids for lung cancer therapy. Pharmacol. Res. 147, 104327.

Trott, O., Olson, A.J., 2010. AutoDock Vina: improving the speed and accuracy of docking. J. Comput. Chem. 31, 455-461.

Uhlen, M., Fagerberg, L., Hallstrom, B.M., et al., 2015. Tissue-based map of the human proteome. Science 347, 1260419.

Wei, C., 2023. The multifaceted roles of matrix metalloproteinases in lung cancer. Front. Oncol. 13, 1195426.

Wen, S., Peng, W., Chen, Y., et al., 2022. DEGs predict prognosis in lung cancer. BMC Cancer 22, 193.

Yin, D., Li, Y., Yang, Q., et al., 2023. TOP2A and ADH1B in non-small cell lung cancer. Front. Oncol. 13, 1286123.

Li, L., Zhang, Y., et al., 2025. Multiomics analysis reveals the involvement of NET1 in tumour immune regulation. Sci. Rep. 15, 83714.

Loomis, D., Grosse, Y., Lauby-Secretan, B., et al., 2013. Carcinogenicity of outdoor air pollution. Lancet Oncol. 14, 1262-1263.

Polimanti, R., Gelernter, J., 2018. ADH1B: from alcoholism to cancer. Am. J. Med. Genet. B 177, 113-125.

Szklarczyk, D., Kirsch, R., Koutrouli, M., et al., 2023. The STRING database in 2023. Nucleic Acids Res. 51, D638-D646.

Zhao, H., Gezi, G., Tian, X., et al., 2021. LPA-induced EGFR transactivation promotes gastric cancer cell DNA replication. Front. Pharmacol. 12, 706240.

Hanzelmann, S., Castelo, R., Guinney, J., 2013. GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics 14, 7.

Friedman, J., Hastie, T., Tibshirani, R., 2010. Regularization paths for generalized linear models via coordinate descent. J. Stat. Softw. 33, 1-22.

Kassambara, A., Kosinski, M., Biecek, P., 2021. survminer: Drawing Survival Curves using 'ggplot2'. R package version 0.4.9.

VanderWeele, T.J., Ding, P., 2017. Sensitivity analysis in observational research: introducing the E-value. Ann. Intern. Med. 167, 268-274.

Szekely, G.J., Rizzo, M.L., 2013. Energy statistics: A class of statistics based on distances. J. Stat. Plan. Inference 143, 1249-1272.

Kalisch, M., Machler, M., Colombo, D., et al., 2012. Causal inference using graphical models with the R package pcalg. J. Stat. Softw. 47, 1-26.

Hofner, B., Boccuto, L., Goker, M., 2015. Controlling false discoveries in high-dimensional situations: Boosting with stability selection. BMC Bioinformatics 16, 144.

Hoeting, J.A., Madigan, D., Raftery, A.E., Volinsky, C.T., 1999. Bayesian model averaging: a tutorial. Stat. Sci. 14, 382-401.

Hemani, G., Zheng, J., Elsworth, B., et al., 2018. The MR-Base platform supports systematic causal inference across the human phenome. eLife 7, e34408.

Elsworth, B., Lyon, M., Alexander, T., et al., 2020. The MRC IEU OpenGWAS data infrastructure. bioRxiv, 2020.08.10.244293.

Uhlen, M., Fagerberg, L., Hallstrom, B.M., et al., 2015. Tissue-based map of the human proteome. Science 347, 1260419.

Chen, E.Y., Tan, C.M., Kou, Y., et al., 2013. Enrichr: interactive and collaborative HTML5 gene list enrichment analysis tool. BMC Bioinformatics 14, 128.

Carlson, M., 2019. org.Hs.eg.db: Genome wide annotation for Human. R package version 3.10.0.

Meinshausen, N., Buhlmann, P., 2010. Stability selection. J. R. Stat. Soc. B 72, 417-473.
