# TCGA-LUAD Survival Analysis (Xena clinical + TCGA expression)
library(survival);library(survminer);library(glmnet)
library(ggplot2);library(pheatmap);library(viridis);library(org.Hs.eg.db)

set.seed(20240715);setwd("/root/autodl-tmp/BaP_LC")
dir.create("figures_survival",showWarnings=F,recursive=T)
sink("survival_analysis.log",split=TRUE)
cat("=== Survival Analysis ===\n");cat(as.character(Sys.time()),"\n\n")

# ============ 1. LOAD CLINICAL ============
cat("=== Clinical Data ===\n")
clin <- read.delim("tcga_luad_xena_clinical.txt", header=TRUE, sep="\t", stringsAsFactors=FALSE)
rownames(clin) <- clin$sampleID
cat(sprintf("Clinical: %d samples, %d vars\n",nrow(clin),ncol(clin)))

# Build OS
clin$OS.time <- pmax(
  as.numeric(clin$days_to_death),
  as.numeric(clin$days_to_last_followup),
  na.rm=TRUE)
clin$OS <- ifelse(clin$vital_status == "DECEASED", 1, 0)
# Remove samples with missing OS
clin <- clin[!is.na(clin$OS.time) & clin$OS.time > 0, ]
cat(sprintf("Samples with OS data: %d (Dead=%d)\n",nrow(clin),sum(clin$OS)))
cat(sprintf("Median OS: %.0f days\n",median(clin$OS.time)))

# Patient-level: take first tumor sample per patient
clin$patient <- substr(clin$sampleID, 1, 12)
# Keep only tumor samples (-01)
tumor_samples <- grep("-01[A-Z]?$", clin$sampleID, value=TRUE)
clin_tumor <- clin[tumor_samples, ]
# One sample per patient
clin_tumor <- clin_tumor[!duplicated(clin_tumor$patient), ]
cat(sprintf("Tumor patients: %d (Dead=%d)\n",nrow(clin_tumor),sum(clin_tumor$OS)))
cat(sprintf("Median OS: %.0f days (%.1f years)\n",median(clin_tumor$OS.time),median(clin_tumor$OS.time)/365))

# ============ 2. LOAD TCGA EXPRESSION ============
cat("\n=== Expression Data ===\n")
tcga <- readRDS("TCGA_log2TPM.rds")
tcga_expr <- as.matrix(tcga[["full"]])
tcga_expr[!is.finite(tcga_expr)] <- 0

# Ensembl -> Symbol
ensg <- sub("[.][0-9]+$","",rownames(tcga_expr))
sym_map <- select(org.Hs.eg.db, keys=ensg, columns="SYMBOL", keytype="ENSEMBL")
sym_map <- sym_map[!is.na(sym_map$SYMBOL) & sym_map$SYMBOL!="",]
sym_map <- sym_map[!duplicated(sym_map$ENSEMBL),]
keep <- ensg %in% sym_map$ENSEMBL
tcga_expr <- tcga_expr[keep,];ensg <- ensg[keep]
sym_vec <- sym_map$SYMBOL[match(ensg, sym_map$ENSEMBL)]
gl <- split(1:nrow(tcga_expr), sym_vec)
tcga_sym <- matrix(0,length(gl),ncol(tcga_expr))
rownames(tcga_sym) <- names(gl);colnames(tcga_sym) <- colnames(tcga_expr)
for(gi in 1:length(gl)){idx<-gl[[gi]];tcga_sym[gi,]<-if(length(idx)==1)tcga_expr[idx,]else apply(tcga_expr[idx,],2,max)}
cat(sprintf("Expression: %d genes x %d samples\n",nrow(tcga_sym),ncol(tcga_sym)))

# ============ 3. MATCH ============
cat("\n=== Matching ===\n")
common_samples <- intersect(colnames(tcga_sym), clin_tumor$sampleID)
cat(sprintf("Matched samples: %d\n",length(common_samples)))

expr <- t(tcga_sym[, common_samples])
clin_matched <- clin_tumor[common_samples, ]
# Z-score normalize
expr <- scale(expr);expr[!is.finite(expr)] <- 0
cat(sprintf("Analysis: %d patients, %d genes\n",nrow(expr),ncol(expr)))

# ============ 4. LOAD v8b GENE LIST ============
r <- readRDS("baplc_v8b_results.rds")
top_genes <- names(r$imp)[1:30]
genes_avail <- intersect(top_genes, colnames(expr))
cat(sprintf("v8b genes available: %d/%d\n",length(genes_avail),length(top_genes)))

# ============ 5. LASSO-COX ============
cat("\n=== Lasso-Cox ===\n")
X_lasso <- expr[, genes_avail[1:min(50,length(genes_avail))]]
y_lasso <- Surv(clin_matched$OS.time, clin_matched$OS)

cv_fit <- cv.glmnet(X_lasso, y_lasso, family="cox", alpha=1, nfolds=5)
cat(sprintf("Lambda.min: %.4f, Lambda.1se: %.4f\n",cv_fit$lambda.min,cv_fit$lambda.1se))

# Genes selected by LASSO
coef_lasso <- coef(cv_fit, s="lambda.min")
selected <- rownames(coef_lasso)[as.numeric(coef_lasso) != 0]
cat(sprintf("Selected genes: %d\n",length(selected)))
if(length(selected)>0) cat(paste(selected,collapse=", "),"\n")

# Use best available genes
if(length(selected) < 3) selected <- genes_avail[1:min(10,length(genes_avail))]
cat(sprintf("Final genes: %d\n",length(selected)))

# ============ 6. MULTI-GENE COX ============
cat("\n=== Multivariate Cox ===\n")
X_final <- expr[, selected, drop=FALSE]
cox_data <- data.frame(time=clin_matched$OS.time, status=clin_matched$OS, X_final)
cox_fit <- coxph(Surv(time, status) ~ ., data=cox_data)
cat(sprintf("C-index: %.3f\n",summary(cox_fit)$concordance[1]))

# Risk score
risk_score <- predict(cox_fit, type="risk")
risk_group <- ifelse(risk_score > median(risk_score), "High", "Low")

# ============ 7. KM CURVES ============
cat("\n=== KM Curves ===\n")
km_data <- data.frame(time=clin_matched$OS.time, status=clin_matched$OS, risk=risk_group)
fit_km <- survfit(Surv(time, status) ~ risk, data=km_data)

pdf("figures_survival/KM_risk_score.pdf",width=8,height=7)
p <- ggsurvplot(fit_km, data=km_data, pval=TRUE, risk.table=TRUE,
  palette=c("High"="firebrick","Low"="steelblue"),
  title="TCGA-LUAD: Risk Score Stratification",
  xlab="Days",ylab="Overall Survival",
  legend.title="Risk",legend.labs=c("High","Low"))
print(p)
dev.off();cat("KM saved\n")

# KM by individual top genes (median split)
for(g in selected[1:min(4,length(selected))]){
  pdf(sprintf("figures_survival/KM_%s.pdf",g),width=8,height=7)
  g_expr <- expr[,g]
  g_group <- ifelse(g_expr > median(g_expr), "High", "Low")
  km_df <- data.frame(time=clin_matched$OS.time, status=clin_matched$OS, group=g_group)
  km_g <- survfit(Surv(time, status) ~ group, data=km_df)
  p <- ggsurvplot(km_g, data=km_df, pval=TRUE, risk.table=TRUE,
    palette=c("High"="firebrick","Low"="steelblue"),
    title=sprintf("TCGA-LUAD: %s Expression",g),
    xlab="Days",ylab="Overall Survival")
  print(p)
  dev.off()
}
cat("Gene KM saved\n")

# ============ 8. FOREST PLOT ============
cat("\n=== Forest Plot ===\n")
# Build simpler Cox model with clean names for Forest plot
top4_genes <- selected[1:min(4,length(selected))]
forest_df <- data.frame(
  time = clin_matched$OS.time,
  status = clin_matched$OS,
  expr[,top4_genes,drop=FALSE])
forest_fit <- coxph(as.formula(paste("Surv(time, status) ~", paste(top4_genes, collapse=" + "))), data=forest_df)
pdf("figures_survival/forest_plot.pdf",width=10,height=6)
ggforest(forest_fit, data=forest_df, main="TCGA-LUAD Prognostic Gene Signature")
dev.off();cat("Forest saved\n")

# ============ 9. NOMOGRAM (alternative without rms) ============
cat("\n=== Nomogram ===\n")
pdf("figures_survival/nomogram_barplot.pdf",width=10,height=6)
# Build logistic regression on 3-year survival
surv3yr <- ifelse(clin_matched$OS.time > 3*365 & clin_matched$OS == 1, 0,
                  ifelse(clin_matched$OS.time <= 3*365 & clin_matched$OS == 1, 1, 0))
nom_data <- data.frame(surv3yr=surv3yr, expr[,selected[1:min(5,length(selected))]])
nom_fit <- glm(surv3yr ~ ., data=nom_data, family=binomial())
nom_coef <- coef(nom_fit)[-1]
nom_coef <- sort(nom_coef, decreasing=TRUE)
barplot(nom_coef, horiz=TRUE, las=1, col=ifelse(nom_coef>0,"firebrick","steelblue"),
  main="3-Year Mortality Risk: Gene Contribution",xlab="Coefficient")
dev.off();cat("Nomogram barplot saved\n")

# ============ SAVE (before heatmap safety) ============
cat("\n=== Saving ===\n")
saveRDS(list(cox=cox_fit, risk=risk_score, risk_group=risk_group,
  selected=selected, cindex=summary(cox_fit)$concordance[1],
  os_time=clin_matched$OS.time, os_status=clin_matched$OS,
  expr=expr, clinical=clin_matched, genes_avail=genes_avail),
  "survival_results.rds")

# ============ 10. EXPRESSION HEATMAP ============
cat("\n=== Heatmap ===\n")
pdf("figures_survival/expression_heatmap.pdf",width=14,height=8)
ord <- order(risk_score)
n_show <- min(300,length(ord));idx <- ord[1:n_show]
ann_col <- data.frame(
  Risk=factor(ifelse(risk_score[idx] > median(risk_score), "High", "Low")),
  Status=factor(ifelse(clin_matched$OS[idx]==1,"Dead","Alive")),
  row.names=colnames(expr)[1:n_show])
ann_colors <- list(Risk=c(High="firebrick",Low="steelblue"), Status=c(Dead="black",Alive="grey70"))
pheatmap(t(expr[idx, selected[1:min(10,length(selected))]]),
  annotation_col=ann_col, annotation_colors=ann_colors,
  show_colnames=FALSE, cluster_cols=FALSE,
  main=paste0("TCGA-LUAD: Prognostic Gene Expression (n=",n_show,")"),
  color=viridis(100))
dev.off();cat("Heatmap saved\n")

cat("\n=== Survival Analysis DONE ===\n");cat(as.character(Sys.time()),"\n")
sink();q("no")
