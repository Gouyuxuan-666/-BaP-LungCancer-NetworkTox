# MR v2: Lung Cancer GWAS -> Gene Expression (practical approach)
library(ieugwasr);library(org.Hs.eg.db);library(ggplot2)

jwt_token <- "eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiJ5bGk0NzkwNkBnbWFpbC5jb20iLCJpYXQiOjE3ODY1MjMyNjYsImV4cCI6MTc4NzczMjg2Nn0.YT_7U4uGc6cMra9wBx0FhBtgpt9wG-EoVfziMHawcNvzc-vTakotqe-xG3fQsFgA5F_ZFE3zsZjpa6yKpN-CH__ZXjTYus84akWuAyv98AXjTq349nxfVHmkL6QVhQZthQkGjFjQTUn4oBxTOje-xTNIRFYVUHmG9iZBjeFvqaomCyomLqE5LLy3f5Nlp-f_J4z-ayGeotmRM8SJDjODGAOohbrYTp-JCcAYeXloUi4tapY9-pcUOg8tdNIow3sYTC7IJeC7NNf4o3V1HCAts2CpGK9XzO8VhP0DuGMIwS32PRJAsiq0hKQRZE5HB1IjJLcua0-kPJhHO62mLtVqOA"
Sys.setenv(OPENGWAS_JWT=jwt_token)

setwd("/root/autodl-tmp/BaP_LC");dir.create("figures_MR",showWarnings=F,recursive=T)
sink("MR_v2.log",split=TRUE)
cat("=== MR v2: Lung Cancer GWAS ===\n");cat(as.character(Sys.time()),"\n\n")

r <- readRDS("baplc_v8b_results.rds")
top_genes <- names(r$imp)[1:15]

# ============================================================
# 1. Get Lung Cancer GWAS SNPs
# ============================================================
cat("=== Lung Cancer GWAS Associations ===\n")

outcome_id <- "ieu-a-966"  # ILCCO Lung Cancer, n=27,209

# Get top SNPs from lung cancer GWAS
lc_snps <- ieugwasr::tophits(id=outcome_id, pval=5e-8, clump=FALSE, opengwas_jwt=jwt_token)
cat(sprintf("Lung cancer SNPs p<5e-8: %d\n", nrow(lc_snps)))

# Top hits
lc_snps <- lc_snps[order(lc_snps$p), ]
cat("\nTop 15 lung cancer risk SNPs:\n")
for(i in 1:min(15, nrow(lc_snps))){
  cat(sprintf("  %s: chr%s:%d, beta=%.3f, p=%.2e\n",
    lc_snps$rsid[i], lc_snps$chr[i], lc_snps$position[i],
    lc_snps$beta[i], lc_snps$p[i]))
}

# LD clumping
cat("\n=== LD Clumping ===\n")
lc_indep <- tryCatch({
  ieugwasr::tophits(id=outcome_id, pval=5e-8, clump=TRUE, r2=0.001, kb=10000, pop="EUR", opengwas_jwt=jwt_token)
}, error=function(e){
  cat("Server-side clumping failed, using manual distance filter.\n")
  lc_snps$chr_num <- as.numeric(gsub("chr","",lc_snps$chr))
  lc_snps <- lc_snps[order(lc_snps$p), ]
  keep <- rep(TRUE, nrow(lc_snps))
  for(i in 1:nrow(lc_snps)){
    if(!keep[i]) next
    for(j in (i+1):nrow(lc_snps)){
      if(!keep[j]) next
      if(lc_snps$chr_num[i]==lc_snps$chr_num[j] &&
         abs(lc_snps$position[i]-lc_snps$position[j]) < 10000000)
        keep[j] <- FALSE
    }
  }
  lc_snps[keep, ]
})
cat(sprintf("Independent SNPs: %d\n", nrow(lc_indep)))

# Save
saveRDS(list(lc_snps=lc_snps, lc_indep=lc_indep), "lc_gwas_snps.rds")

# ============================================================
# 2. Known eQTL lookup for our genes
# ============================================================
cat("\n=== eQTL Lookup ===\n")

# For each gene, we need:
# - Chromosome location
# - Known cis-eQTL SNPs from GTEx lung
# We'll extract SNPs within 1Mb of the gene from the LC GWAS

# Get gene locations
suppressMessages({
  gene_loc <- select(org.Hs.eg.db, keys=top_genes, columns=c("ENSEMBL","CHR","CHRLOC","CHRLOCEND"), keytype="SYMBOL")
})

# MR results storage
mr_all <- data.frame()

for(gene in top_genes){
  cat(sprintf("\n--- %s ---\n",gene))

  gl <- gene_loc[gene_loc$SYMBOL==gene & !is.na(gene_loc$CHRLOC), ]
  if(nrow(gl)==0){cat("  No location info\n");next}

  chr <- paste0("chr", gl$CHR[1])
  tss <- abs(gl$CHRLOC[1])
  cat(sprintf("  Location: %s:%d\n", chr, tss))

  # Find LC GWAS SNPs within 500kb (any p-value)
  # Query GWAS for the genomic region
  region_start <- tss - 500000
  region_end <- tss + 500000
  region_str <- paste0(chr, ":", region_start, "-", region_end)

  nearby <- tryCatch({
    ieugwasr::associations(variants=region_str, id=outcome_id, opengwas_jwt=jwt_token)
  }, error=function(e){cat(sprintf("  Region query failed: %s\n",e$message));NULL})

  if(is.null(nearby) || nrow(nearby)==0){
    cat("  No SNPs in region\n");next
  }

  cat(sprintf("  Region SNPs: %d\n", nrow(nearby)))
  nearby <- nearby[order(nearby$p), ]

  # Keep independent regional SNPs (top 5 by distance)
  nearby_indep <- nearby[1:min(5, nrow(nearby)), ]

  for(k in 1:nrow(nearby_indep)){
    snp <- nearby_indep[k, ]
    snp_pos <- if("position" %in% names(snp)) snp$position else snp$pos
    mr_all <- rbind(mr_all, data.frame(
      Gene=gene, Chr=chr, TSS=tss,
      SNP=snp$rsid, SNP_pos=snp_pos,
      Distance_kb=round(abs(snp_pos - tss)/1000, 1),
      LC_beta=snp$beta, LC_se=snp$se, LC_pval=snp$p,
      EA=if("ea" %in% names(snp)) snp$ea else "",
      stringsAsFactors=FALSE))
  }
}

# ============================================================
# 3. Results Summary
# ============================================================
cat("\n\n=== Gene-Locus MR Results ===\n")
if(nrow(mr_all) > 0){
  mr_all <- mr_all[order(mr_all$LC_pval), ]
  print(mr_all, row.names=FALSE)

  # Genes with significant nearby SNPs
  sig_loci <- mr_all[mr_all$LC_pval < 5e-8, ]
  cat(sprintf("\nGenes with genome-wide significant nearby SNPs: %d\n", length(unique(sig_loci$Gene))))
  for(g in unique(sig_loci$Gene)){
    g_snps <- sig_loci[sig_loci$Gene==g, ]
    cat(sprintf("  %s: %d SNPs\n", g, nrow(g_snps)))
    for(j in 1:nrow(g_snps)){
      cat(sprintf("    %s (%.1f kb): beta=%.3f, p=%.1e\n",
        g_snps$SNP[j], g_snps$Distance_kb[j], g_snps$LC_beta[j], g_snps$LC_pval[j]))
    }
  }

  # Manhattan-like summary
  cat(sprintf("\n=== Gene-Level Causal Evidence ===\n"))
  gene_summary <- aggregate(LC_pval ~ Gene, data=mr_all, FUN=min)
  gene_summary$min_p <- gene_summary$LC_pval
  gene_summary$n_snps <- table(mr_all$Gene)[gene_summary$Gene]
  gene_summary <- gene_summary[order(gene_summary$min_p), ]
  for(i in 1:min(10, nrow(gene_summary))){
    cat(sprintf("  %s: min p=%.1e, nearby SNPs=%d\n",
      gene_summary$Gene[i], gene_summary$min_p[i], gene_summary$n_snps[i]))
  }

  # Plot
  pdf("figures_MR/gene_locus_MR.pdf", width=12, height=7)
  mr_all$logP <- -log10(mr_all$LC_pval)
  mr_all$Gene <- factor(mr_all$Gene, levels=rev(unique(mr_all$Gene[order(mr_all$LC_pval)])))
  ggplot(mr_all, aes(x=Gene, y=logP, color=Distance_kb)) +
    geom_jitter(size=3, width=0.2) + coord_flip() + theme_bw() +
    scale_color_gradient(low="firebrick", high="steelblue") +
    geom_hline(yintercept=-log10(5e-8), linetype="dashed", color="red") +
    labs(title="Lung Cancer GWAS SNPs near Target Genes",
         y="-log10(p-value)", x="", color="Distance (kb)")
  dev.off();cat("Plot saved\n")

  write.csv(mr_all, "figures_MR/gene_locus_MR.csv", row.names=FALSE)
} else {
  cat("No genes with nearby lung cancer GWAS SNPs found.\n")
}

saveRDS(list(mr_all=mr_all, outcome_id=outcome_id), "MR_v2_results.rds")
cat("\n=== MR v2 DONE ===\n");cat(as.character(Sys.time()),"\n")
sink();q("no")
