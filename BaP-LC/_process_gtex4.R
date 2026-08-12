# GTEx v4 - fix NA handling
setwd("/root/autodl-tmp/BaP_LC")
cat("=== GTEx v4 ===
")

annot <- read.delim("gtex_sample_annot.txt", header=TRUE, sep="	", stringsAsFactors=FALSE)
lung_ids <- annot$SAMPID[annot$SMTSD == "Lung"]
cat(sprintf("Lung IDs: %d
", length(lung_ids)))

con <- gzfile("gtex_tpm.gz", "r"); readLines(con, 2); hdr <- readLines(con, 1); close(con)
all_samples <- strsplit(hdr, "	")[[1]][-c(1,2)]
lung_cols <- which(all_samples %in% lung_ids)
cat(sprintf("Matched: %d
", length(lung_cols)))

lines <- readLines(gzfile("gtex_tpm.gz")); lines <- lines[-c(1,2)]
symbols <- character(length(lines)); expr_list <- list()
for(i in seq_along(lines)){
  fld <- strsplit(lines[i], "	")[[1]]
  symbols[i] <- fld[2]
  vals <- suppressWarnings(as.numeric(fld[lung_cols + 2]))
  vals[is.na(vals)] <- 0
  expr_list[[i]] <- vals
  if(i %% 10000 == 0) cat(sprintf("  %d/%d
", i, length(lines)))
}
expr_mat <- do.call(rbind, expr_list)
rownames(expr_mat) <- symbols; colnames(expr_mat) <- all_samples[lung_cols]
cat(sprintf("Matrix: %d x %d
", nrow(expr_mat), ncol(expr_mat)))

keep <- symbols != "" & !is.na(symbols) & symbols != "Description"
expr_mat <- expr_mat[keep, ]; symbols <- symbols[keep]

uniq_sym <- unique(symbols)
expr_agg <- matrix(0, length(uniq_sym), ncol(expr_mat))
rownames(expr_agg) <- uniq_sym; colnames(expr_agg) <- colnames(expr_mat)
for(j in seq_along(uniq_sym)){
  idx <- which(symbols == uniq_sym[j])
  expr_agg[j,] <- if(length(idx)==1) expr_mat[idx,] else apply(expr_mat[idx,,drop=FALSE], 2, max)
}
cat(sprintf("Aggregated: %d x %d
", nrow(expr_agg), ncol(expr_agg)))

expr_agg[!is.finite(expr_agg)] <- 0
if(max(expr_agg, na.rm=TRUE) > 100) expr_agg <- log2(expr_agg + 1)
expr_z <- t(scale(t(expr_agg)))
expr_z[!is.finite(expr_z)] <- 0

saveRDS(list(expr=expr_z, label=rep(0, ncol(expr_z))), "gtex_lung.rds")
cat(sprintf("SAVED: %d genes x %d lung normals
", nrow(expr_z), ncol(expr_z)))
