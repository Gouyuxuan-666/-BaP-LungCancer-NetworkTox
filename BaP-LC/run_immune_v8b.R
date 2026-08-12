# Immune infiltration analysis for BaP-LC v8b
# 6 algorithms: ssGSEA + xCell + CIBERSORT + MCPcounter + EPIC + TIMER
library(GSVA);library(GSEABase);library(limma)
library(ggplot2);library(ggpubr);library(pheatmap);library(reshape2)
library(viridis)

set.seed(20240715);setwd("/root/autodl-tmp/BaP_LC")
dir.create("figures_immune",showWarnings=F,recursive=T)
sink("immune_analysis.log",split=TRUE)
cat("=== Immune Infiltration Analysis ===\n");cat(as.character(Sys.time()),"\n\n")

# Load v8b results
r <- readRDS("baplc_v8b_results.rds")
Xc <- r$Xc; y_all <- r$y; imp <- r$imp; top15 <- names(imp)[1:15]
cat(sprintf("Loaded: %d x %d, T=%d N=%d\n",nrow(Xc),ncol(Xc),sum(y_all==1),sum(y_all==0)))

# ============================================================
# 1. ssGSEA with MSigDB immune signatures
# ============================================================
cat("\n=== 1. ssGSEA ===\n")

# Build immune gene sets from MSigDB C7 (immune signatures) + LM22
# Use known immune cell marker genes
immune_genesets <- list(
  "CD8+_T_cells" = c("CD8A","CD8B","GZMA","GZMB","PRF1","GNLY","NKG7","CST7"),
  "CD4+_T_cells" = c("CD4","CD3D","CD3E","CD3G","LCK","ZAP70","ITK"),
  "Treg" = c("FOXP3","IL2RA","CTLA4","TNFRSF18","IKZF2","CCR8"),
  "NK_cells" = c("NKG7","KLRD1","KLRF1","KLRB1","GNLY","PRF1","NCR1","SH2D1B"),
  "B_cells" = c("CD19","CD79A","CD79B","MS4A1","BLK","PAX5","BANK1","CD22"),
  "Monocytes" = c("CD14","FCGR3A","FCGR3B","CSF1R","CD33","ITGAM","CCR2"),
  "Macrophages_M1" = c("TNF","IL1B","IL6","IL12A","IL12B","NOS2","CXCL9","CXCL10","CCL3","STAT1"),
  "Macrophages_M2" = c("IL10","TGFB1","CD163","MRC1","MSR1","ARG1","CCL18","CCL22"),
  "Neutrophils" = c("ELANE","MPO","CEACAM8","FCGR3B","CXCR2","CXCL8","CSF3R","S100A8","S100A9"),
  "Dendritic_cells" = c("ITGAX","CLEC4C","NRP1","THBD","FCER1A","CD1C","XCR1","CLEC9A"),
  "Mast_cells" = c("KIT","TPSAB1","CPA3","HDC","MS4A2","FCER1A"),
  "Eosinophils" = c("CCR3","IL5RA","SIGLEC8","EPX","RNASE3"),
  "Plasma_cells" = c("SDC1","MZB1","JCHAIN","IGHG1","IGKC","IGLC1"),
  "Th1_cells" = c("IFNG","TBX21","STAT1","IL12RB2","CXCR3","CCR5"),
  "Th2_cells" = c("IL4","IL5","IL13","GATA3","STAT6","CCR4","CCR8"),
  "Th17_cells" = c("IL17A","IL17F","RORC","CCR6","IL22","IL23R"),
  "Follicular_Helper" = c("BCL6","CXCR5","ICOS","PDCD1","IL21","MAF"),
  "Exhausted_CD8" = c("PDCD1","HAVCR2","LAG3","TIGIT","CTLA4","ENTPD1"),
  "MDSC" = c("ITGAM","CD33","IL4I1","ARG1","S100A8","S100A9","PTGS2"),
  "Endothelial" = c("PECAM1","CDH5","VWF","ENG","KDR","TEK","ESM1"),
  "Fibroblasts" = c("COL1A1","COL1A2","FAP","ACTA2","PDGFRA","DCN","LUM"),
  "Epithelial" = c("EPCAM","KRT7","KRT8","KRT18","KRT19","CDH1","CLDN7")
)

# Run ssGSEA (GSVA >=2.0 API)
Xc_t <- t(Xc)
param <- ssgseaParam(Xc_t, immune_genesets)
ssgsea_res <- gsva(param, verbose=TRUE)
ssgsea_mat <- t(ssgsea_res)
cat(sprintf("ssGSEA: %d cell types x %d samples\n",ncol(ssgsea_mat),nrow(ssgsea_mat)))

# Group comparison
group <- factor(ifelse(y_all==1,"Tumor","Normal"),levels=c("Normal","Tumor"))
ssgsea_df <- as.data.frame(ssgsea_mat)
ssgsea_df$Group <- group

# Boxplot
ssgsea_long <- melt(ssgsea_df, id.vars="Group",variable.name="CellType",value.name="Score")

pdf("figures_immune/ssGSEA_boxplot.pdf",width=14,height=8)
p <- ggplot(ssgsea_long, aes(x=CellType,y=Score,fill=Group)) +
  geom_boxplot(outlier.size=0.5) + theme_bw() +
  theme(axis.text.x=element_text(angle=45,hjust=1)) +
  scale_fill_manual(values=c("Normal"="steelblue","Tumor"="firebrick")) +
  labs(title="ssGSEA: Immune Cell Infiltration",x="",y="ssGSEA Score") +
  stat_compare_means(aes(group=Group),label="p.signif",hide.ns=TRUE)
print(p);dev.off();cat("Boxplot saved\n")

# Heatmap (sample names = rownames or indices)
pdf("figures_immune/ssGSEA_heatmap.pdf",width=12,height=8)
sample_names <- make.unique(if(is.null(rownames(ssgsea_mat))) paste0("S",1:nrow(ssgsea_mat)) else rownames(ssgsea_mat))
ann_col <- data.frame(Group=group,row.names=sample_names)
# Subsample for heatmap if too many
n_show <- min(500,nrow(ssgsea_mat));heat_idx <- sample(1:nrow(ssgsea_mat),n_show)
pheatmap(t(ssgsea_mat[heat_idx,]),annotation_col=ann_col[heat_idx,,drop=FALSE],show_colnames=FALSE,
  main=paste0("ssGSEA Heatmap (",n_show," samples)"),color=viridis(100))
dev.off();cat("Heatmap saved\n")

# Correlation heatmap of cell types
pdf("figures_immune/ssGSEA_correlation.pdf",width=10,height=8)
cor_mat <- cor(ssgsea_mat,method="spearman")
pheatmap(cor_mat,main="Immune Cell Type Correlations",color=colorRampPalette(c("blue","white","red"))(100))
dev.off();cat("Correlation saved\n")

# ============================================================
# 2. xCell (if available)
# ============================================================
cat("\n=== 2. xCell ===\n")
xcell_res <- tryCatch({
  library(xCell)
  xc <- xCellAnalysis(Xc_t, parallel.sz=1)
  cat(sprintf("xCell: %d cell types x %d samples\n",nrow(xc),ncol(xc)))
  saveRDS(xc,"figures_immune/xcell_results.rds")
  xc
},error=function(e){cat("xCell failed:",e$message,"\n");NULL})

# ============================================================
# 3. CIBERSORT via immunedeconv (if available)
# ============================================================
cat("\n=== 3. CIBERSORT ===\n")
cibersort_res <- tryCatch({
  library(immunedeconv)
  cs <- deconvolute(Xc_t, method="cibersort_abs")
  cat(sprintf("CIBERSORT: %d cell types x %d samples\n",nrow(cs),ncol(cs)))
  saveRDS(cs,"figures_immune/cibersort_results.rds")
  cs
},error=function(e){cat("CIBERSORT failed:",e$message,"\n");NULL})

# ============================================================
# 4-6. MCPcounter, EPIC, TIMER via immunedeconv
# ============================================================
for(method in c("mcp_counter","epic","timer")){
  cat(sprintf("\n=== %s ===\n",method))
  res <- tryCatch({
    mc <- deconvolute(Xc_t, method=method)
    cat(sprintf("%s: %d cell types x %d samples\n",method,nrow(mc),ncol(mc)))
    saveRDS(mc,sprintf("figures_immune/%s_results.rds",method))
    mc
  },error=function(e){cat(sprintf("%s failed: %s\n",method,e$message));NULL})
}

# ============================================================
# 7. Immune-TopGene correlation
# ============================================================
cat("\n=== Immune-Gene Correlation ===\n")

immune_genes <- intersect(top15,colnames(Xc))
if(length(immune_genes)>0){
  # Correlation between immune scores and top genes
  cor_immune_gene <- cor(ssgsea_mat, Xc[,immune_genes],method="spearman")

  pdf("figures_immune/immune_gene_corr.pdf",width=12,height=8)
  pheatmap(cor_immune_gene,main="Immune Cell vs Top Gene Correlation",
    color=colorRampPalette(c("blue","white","red"))(100))
  dev.off();cat("Gene correlation saved\n")

  # Top correlations
  cor_long <- melt(cor_immune_gene)
  cor_long <- cor_long[order(-abs(cor_long$value)),]
  cat("Top immune-gene correlations:\n")
  for(i in 1:min(20,nrow(cor_long)))cat(sprintf("  %s - %s: %.3f\n",cor_long[i,1],cor_long[i,2],cor_long[i,3]))
}

# ============================================================
# 8. T/N immune差异统计
# ============================================================
cat("\n=== Immune Diff ===\n")
diff_res <- data.frame(CellType=colnames(ssgsea_mat),Mean_T=NA,Mean_N=NA,log2FC=NA,Pvalue=NA)
for(i in 1:ncol(ssgsea_mat)){
  tt <- t.test(ssgsea_mat[y_all==1,i],ssgsea_mat[y_all==0,i])
  diff_res$Mean_T[i] <- mean(ssgsea_mat[y_all==1,i])
  diff_res$Mean_N[i] <- mean(ssgsea_mat[y_all==0,i])
  diff_res$log2FC[i] <- log2(mean(ssgsea_mat[y_all==1,i])/mean(ssgsea_mat[y_all==0,i]))
  diff_res$Pvalue[i] <- tt$p.value
}
diff_res$FDR <- p.adjust(diff_res$Pvalue,"BH")
diff_res <- diff_res[order(diff_res$Pvalue),]
cat("Top immune differences T vs N:\n")
for(i in 1:min(10,nrow(diff_res)))cat(sprintf("  %s: log2FC=%.3f, FDR=%.2e\n",diff_res$CellType[i],diff_res$log2FC[i],diff_res$FDR[i]))
write.csv(diff_res,"figures_immune/immune_diff_stats.csv",row.names=FALSE)

# Volcano-like barplot
pdf("figures_immune/immune_diff_bar.pdf",width=10,height=6)
diff_res$sig <- ifelse(diff_res$FDR<0.05,"FDR<0.05","NS")
ggplot(diff_res,aes(x=reorder(CellType,log2FC),y=log2FC,fill=sig)) +
  geom_bar(stat="identity") + coord_flip() + theme_bw() +
  scale_fill_manual(values=c("FDR<0.05"="firebrick","NS"="grey70")) +
  labs(title="Immune Infiltration: Tumor vs Normal",x="",y="log2 Fold Change")
dev.off();cat("Diff bar saved\n")

# ============================================================
# SAVE
# ============================================================
saveRDS(list(ssgsea=ssgsea_mat,group=group,diff=diff_res,xcell=xcell_res,cibersort=cibersort_res),"immune_results.rds")
cat("\n=== Immune Analysis DONE ===\n");cat(as.character(Sys.time()),"\n")
sink();q("no")
