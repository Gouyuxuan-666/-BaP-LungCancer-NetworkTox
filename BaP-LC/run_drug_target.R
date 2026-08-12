# Drug repositioning: DGIdb API + enrichR
library(RCurl);library(jsonlite);library(enrichR);library(DOSE)

setwd("/root/autodl-tmp/BaP_LC")
dir.create("figures_drug",showWarnings=F,recursive=T)
sink("drug_analysis.log",split=TRUE)
cat("=== Drug Repositioning ===\n");cat(as.character(Sys.time()),"\n\n")

# Load v8b gene list
r <- readRDS("baplc_v8b_results.rds")
top30 <- names(r$imp)[1:30]
cat(sprintf("Top 30 genes: %s\n",paste(top30,collapse=", ")))

# ============================================================
# 1. DGIdb API query
# ============================================================
cat("\n=== DGIdb Query ===\n")

# Query DGIdb in batches of 10
batch_size <- 10
all_results <- list()

for(i in seq(1, length(top30), by=batch_size)){
  batch <- top30[i:min(i+batch_size-1, length(top30))]
  genes_str <- paste(batch, collapse=",")

  # DGIdb API v4
  url <- paste0("https://dgidb.org/api/v2/interactions.json?genes=", genes_str)

  resp <- tryCatch({
    raw <- getURL(url, .encoding="UTF-8")
    fromJSON(raw)
  }, error=function(e){cat("API failed:",e$message,"\n");NULL})

  if(!is.null(resp)){
    all_results[[length(all_results)+1]] <- resp
    cat(sprintf("Batch %d: OK\n",i))
  }
  Sys.sleep(0.5)
}

# Parse results
drug_gene_pairs <- data.frame(Gene=character(), Drug=character(), InteractionType=character(),
                              DrugClaimName=character(), Source=character(), stringsAsFactors=FALSE)

for(rr in all_results){
  if(is.null(rr$matchedTerms) || length(rr$matchedTerms)==0) next
  for(mt in rr$matchedTerms){
    gene <- mt$geneName
    if(is.null(gene)) gene <- mt$searchTerm
    for(inter in mt$interactions){
      drug_name <- inter$drugName
      if(is.null(drug_name)) drug_name <- inter$drugClaimName
      drug_claim <- inter$drugClaimName
      if(is.null(drug_claim)) drug_claim <- drug_name
      itype <- paste(unique(inter$interactionTypes), collapse="; ")
      src <- paste(unique(unlist(inter$sources)), collapse="; ")
      drug_gene_pairs <- rbind(drug_gene_pairs,
        data.frame(Gene=gene, Drug=drug_name, DrugClaimName=drug_claim,
                   InteractionType=itype, Source=src, stringsAsFactors=FALSE))
    }
  }
}

cat(sprintf("\nDGIdb: %d drug-gene interactions found\n",nrow(drug_gene_pairs)))

if(nrow(drug_gene_pairs) > 0){
  # Count drugs targeting multiple genes
  drug_counts <- sort(table(drug_gene_pairs$Drug), decreasing=TRUE)
  cat("\nTop multi-target drugs:\n")
  for(i in 1:min(15,length(drug_counts))){
    cat(sprintf("  %s: %d genes\n",names(drug_counts)[i],drug_counts[i]))
  }

  # Count genes with most drugs
  gene_counts <- sort(table(drug_gene_pairs$Gene), decreasing=TRUE)
  cat("\nMost druggable genes:\n")
  for(i in 1:min(15,length(gene_counts))){
    cat(sprintf("  %s: %d drugs\n",names(gene_counts)[i],gene_counts[i]))
  }

  write.csv(drug_gene_pairs, "figures_drug/drug_gene_interactions.csv", row.names=FALSE)
}

# ============================================================
# 2. enrichR - Drug/disease databases
# ============================================================
cat("\n=== enrichR: Drug Perturbations ===\n")

# List available drug-related databases
dbs <- c("DrugMatrix", "DSigDB", "Drug_Perturbations_from_GEO_2014",
         "CHEA_2016", "LINCS_L1000_Chem_Pert_up", "LINCS_L1000_Chem_Pert_down")

# Also try KEGG drug, PharmGKB
dbs2 <- c("KEGG_2021_Human", "WikiPathways_2023_Human", "MSigDB_Hallmark_2020")

tryCatch({
  enriched <- enrichr(top30, dbs)
  for(db_name in names(enriched)){
    db_result <- enriched[[db_name]]
    if(nrow(db_result) > 0 && any(db_result$Adjusted.P.value < 0.05)){
      cat(sprintf("\n--- %s ---\n", db_name))
      sig <- db_result[db_result$Adjusted.P.value < 0.05, ]
      sig <- sig[order(sig$Adjusted.P.value), ]
      for(j in 1:min(10,nrow(sig))){
        cat(sprintf("  %s (p=%.2e, genes=%s)\n",
          substr(sig$Term[j],1,80), sig$Adjusted.P.value[j], sig$Genes[j]))
      }
    }
  }
}, error=function(e){cat("enrichR failed:",e$message,"\n")})

# ============================================================
# 3. Drug-Gene Network Summary
# ============================================================
cat("\n=== Summary Table ===\n")

# Priority genes for drug targeting
priority_genes <- intersect(c("ADH1B","MME","COL11A1","COL10A1","FXYD1","MMP12","CAV1","NRN1"), top30)
cat(sprintf("Priority genes: %s\n",paste(priority_genes,collapse=", ")))

if(nrow(drug_gene_pairs) > 0){
  # Filter for high-confidence interactions (multiple sources)
  # and drugs targeting priority genes
  priority_drugs <- drug_gene_pairs[drug_gene_pairs$Gene %in% priority_genes, ]

  if(nrow(priority_drugs) > 0){
    cat("\nDrugs targeting priority genes:\n")
    pd_sorted <- priority_drugs[order(priority_drugs$Gene), ]
    for(j in 1:nrow(pd_sorted)){
      cat(sprintf("  %s -> %s (%s)\n",
        pd_sorted$Gene[j], pd_sorted$Drug[j], pd_sorted$InteractionType[j]))
    }
  }
}

# Save
saveRDS(list(drug_gene_pairs=drug_gene_pairs, top30=top30, priority_genes=priority_genes, enriched=enriched),
  "drug_results.rds")

cat("\n=== Drug Analysis DONE ===\n");cat(as.character(Sys.time()),"\n")
sink();q("no")
