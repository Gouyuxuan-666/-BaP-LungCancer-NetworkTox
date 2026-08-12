# BaP-LC Balanced: Add GSE10072 normals + TCGA normals
library(GEOquery);library(data.table);library(limma);library(sva);library(WGCNA)
library(randomForest);library(pROC);library(energy);library(stabs)
library(viridis);library(showtext);library(pcalg);library(EValue)

font_add("dejavu","/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf")
showtext_auto();set.seed(20240715)
setwd("/root/autodl-tmp/BaP_LC")
dir.create("figures",showWarnings=F,recursive=T)

# ============ LOAD PLATFORM ANNOTATIONS ============
cat("=== Annotations ===\n")
plat_map <- list()
for(pid in c("GPL570","GPL96")){
  fpath <- paste0(pid,".rds")
  annot <- readRDS(fpath)
  p2g <- setNames(annot$`Gene Symbol`, annot$ID)
  p2g <- p2g[p2g!="" & !is.na(p2g)]
  plat_map[[pid]] <- p2g
  cat(sprintf("  %s: %d probes\n",pid,length(p2g)))
}

# ============ LOAD ALL DATA ============
cat("\n=== Loading ===\n")
# GPL570 tumors
gse570 <- c("GSE19188.rds","GSE19804.rds","GSE30219.rds","GSE37745.rds")
# GPL96 (GSE10072 - has 49 normals)
gse96 <- "GSE10072.rds"

all_gene_expr <- list();all_labels <- list()

# Load GSE10072 first (has normals)
g <- readRDS(gse96);e <- exprs(g[[1]]);pd <- pData(g[[1]])
titles <- tolower(pd[,1])
is_t <- grepl("tumor|tumour|cancer|carcinoma|adeno",titles) & !grepl("normal|control|healthy|adjacent",titles)
is_n <- grepl("normal|control|healthy|adjacent",titles)
# GSE10072: get T and N samples
p2g96 <- plat_map[["GPL96"]]
cp96 <- intersect(rownames(e),names(p2g96))
e96 <- e[cp96,];gn96 <- p2g96[cp96]
gl96 <- split(1:nrow(e96),gn96)
eg96 <- matrix(0,length(gl96),ncol(e96));rownames(eg96) <- names(gl96)
for(gi in 1:length(gl96)){idx<-gl96[[gi]];eg96[gi,]<-if(length(idx)==1)e96[idx,]else apply(e96[idx,],2,max)}
if(max(eg96)>100) eg96 <- log2(eg96+1)

# Use both T and N from GSE10072
label96 <- rep(NA,ncol(e));label96[is_t] <- 1;label96[is_n] <- 0
keep96 <- !is.na(label96)
all_gene_expr[["GSE10072"]] <- t(scale(t(eg96[,keep96])))
all_labels[["GSE10072"]] <- label96[keep96]
cat(sprintf("  GSE10072: T=%d N=%d\n",sum(label96[keep96]==1),sum(label96[keep96]==0)))

# Load GPL570 datasets
p2g570 <- plat_map[["GPL570"]]
for(f in gse570){
  g <- readRDS(f);e <- exprs(g[[1]]);pd <- pData(g[[1]]);gid <- sub("\\.rds","",f)
  titles <- tolower(pd[,1])
  is_t <- grepl("tumor|tumour|cancer|carcinoma|adeno",titles) & !grepl("normal|control|healthy|adjacent",titles)
  is_n <- grepl("normal|control|healthy|adjacent",titles)

  cp <- intersect(rownames(e),names(p2g570))
  e <- e[cp,];gn <- p2g570[cp]
  gl <- split(1:nrow(e),gn)
  eg <- matrix(0,length(gl),ncol(e));rownames(eg) <- names(gl)
  for(gi in 1:length(gl)){idx<-gl[[gi]];eg[gi,]<-if(length(idx)==1)e[idx,]else apply(e[idx,],2,max)}
  if(max(eg)>100) eg <- log2(eg+1)

  label <- rep(NA,ncol(e));label[is_t] <- 1;label[is_n] <- 0
  keep <- !is.na(label)
  if(sum(keep)>20 && sum(label[keep]==1)>3 && sum(label[keep]==0)>3){
    all_gene_expr[[gid]] <- t(scale(t(eg[,keep])))
    all_labels[[gid]] <- label[keep]
    cat(sprintf("  %s: T=%d N=%d\n",gid,sum(label[keep]==1),sum(label[keep]==0)))
  } else {
    all_gene_expr[[gid]] <- t(scale(t(eg)))
    all_labels[[gid]] <- rep(1,ncol(eg))
    cat(sprintf("  %s: %d tumors\n",gid,ncol(eg)))
  }
}

# ============ ALSO LOAD TCGA-LUAD NORMALS ============
cat("\n=== TCGA normals ===\n")
if(file.exists("TCGA_log2TPM.rds")){
  tcga <- readRDS("TCGA_log2TPM.rds")
  # Find normal-adjacent samples (TCGA barcode: sample type code 11 = solid tissue normal)
  if(is.list(tcga)){
    # Use the 'full' matrix
    tcga_expr <- tcga$full
  } else {
    tcga_expr <- tcga
  }
  tcga_samples <- colnames(tcga_expr)
  # Filter for normal samples (barcode 11) and tumor (01)
  normal_idx <- grep("-11[AB]?-",tcga_samples)
  tumor_idx <- grep("-01[AB]?-",tcga_samples)
  if(length(normal_idx)>10 && length(tumor_idx)>50){
    # Sample subset for speed
    set.seed(42)
    n_norm <- min(100,length(normal_idx))
    n_tum <- min(200,length(tumor_idx))
    tcga_norm <- tcga_expr[,sample(normal_idx,n_norm)]
    tcga_tumor <- tcga_expr[,sample(tumor_idx,n_tum)]
    # Already log2(TPM+0.001), just z-score
    tcga_combined <- cbind(tcga_tumor,tcga_norm)
    tcga_combined <- t(scale(t(tcga_combined)))
    tcga_combined[!is.finite(tcga_combined)] <- 0
    all_gene_expr[["TCGA"]] <- tcga_combined
    all_labels[["TCGA"]] <- c(rep(1,ncol(tcga_tumor)),rep(0,ncol(tcga_norm)))
    cat(sprintf("  TCGA: T=%d N=%d\n",ncol(tcga_tumor),ncol(tcga_norm)))
  } else {
    cat(sprintf("  TCGA: normals=%d, tumors=%d - SKIP\n",length(normal_idx),length(tumor_idx)))
  }
}

# ============ MERGE ============
cat("\n=== Merge ===\n")
cg <- Reduce(intersect, lapply(all_gene_expr,rownames))
cat(sprintf("Common genes: %d\n",length(cg)))

Xl <- list();y_all <- c();b_all <- c()
for(dn in names(all_gene_expr)){
  e <- all_gene_expr[[dn]][cg,];Xl[[dn]] <- e
  y_all <- c(y_all,all_labels[[dn]]);b_all <- c(b_all,rep(dn,ncol(e)))
}
Xm <- t(do.call(cbind,Xl));Xm[!is.finite(Xm)] <- 0
Xc <- t(ComBat(dat=t(Xm),batch=b_all))
cat(sprintf("Merged: %d x %d (T=%d,N=%d)\n",nrow(Xc),ncol(Xc),sum(y_all==1),sum(y_all==0)))

# ============ DEG ============
cat("\n=== DEG ===\n")
design <- model.matrix(~y_all+b_all)
fit <- lmFit(t(Xc),design);fit2 <- eBayes(fit)
deg_res <- topTable(fit2,coef=2,number=ncol(Xc))
deg_sig <- deg_res[deg_res$adj.P.Val<0.05 & abs(deg_res$logFC)>log2(1.5),]
cat(sprintf("DEGs: %d (up=%d,down=%d)\n",nrow(deg_sig),sum(deg_sig$logFC>0),sum(deg_sig$logFC<0)))

# ============ WGCNA (reduced genes for speed) ============
cat("\n=== WGCNA ===\n")
nwg <- min(3000,ncol(Xc))
wg <- names(sort(apply(Xc,2,var),decreasing=TRUE)[1:nwg])
Xw <- Xc[,wg]
sft <- pickSoftThreshold(Xw,powerVector=c(1:10,seq(12,30,2)),verbose=0)
bp <- sft$powerEstimate;if(is.na(bp)) bp <- 6
cat(sprintf("Power: %d\n",bp))
net <- blockwiseModules(Xw,power=bp,TOMType="unsigned",minModuleSize=30,
  reassignThreshold=0,mergeCutHeight=0.25,numericLabels=TRUE,verbose=0)
mt <- cor(net$MEs,y_all);best_mod <- which.max(abs(mt[,1]))
cat(sprintf("ME%d r=%.3f\n",best_mod,mt[best_mod,1]))

# ============ ML ============
cat("\n=== ML ===\n")
# DEG-only
mlf_deg <- rownames(deg_sig)[1:min(200,nrow(deg_sig))]
mlf_deg <- intersect(mlf_deg,colnames(Xc))
X_deg <- Xc[,mlf_deg]
n <- nrow(X_deg);tri <- sample(1:n,floor(0.7*n))
rf_deg <- randomForest(X_deg[tri,],as.factor(y_all[tri]),ntree=500,maxnodes=30)
pp_deg <- predict(rf_deg,X_deg[-tri,],type="prob")[,2]
auc_deg <- as.numeric(auc(roc(y_all[-tri],pp_deg)))
cat(sprintf("RF DEG: AUC=%.4f\n",auc_deg))

# WGCNA+DEG
wg_genes <- names(net$colors)[net$colors==best_mod]
mlf_wg <- intersect(rownames(deg_sig),wg_genes)
cat(sprintf("DEG+WGCNA: %d genes\n",length(mlf_wg)))
if(length(mlf_wg)>=20){
  X_wg <- Xc[,mlf_wg[1:min(200,length(mlf_wg))]]
  rf_wg <- randomForest(X_wg[tri,],as.factor(y_all[tri]),ntree=500,maxnodes=30)
  pp_wg <- predict(rf_wg,X_wg[-tri,],type="prob")[,2]
  auc_wg <- as.numeric(auc(roc(y_all[-tri],pp_wg)))
  cat(sprintf("RF WGCNA+DEG: AUC=%.4f\n",auc_wg))
} else {auc_wg <- NA}

# Feature importance (DEG model)
imp <- importance(rf_deg)[,1];names(imp) <- mlf_deg
imp_sorted <- sort(imp,decreasing=TRUE)
top_gene <- names(imp_sorted)[1];top_gi <- which(colnames(Xc)==top_gene)
cat(sprintf("Top: %s (%.3f)\n",top_gene,imp_sorted[1]))
for(i in 1:15)cat(sprintf("  %s: %.3f\n",names(imp_sorted)[i],imp_sorted[i]))

# ============ dCor ============
cat("\n=== dCor ===\n")
nsc <- min(1000,ncol(Xc));sci <- sample(setdiff(1:ncol(Xc),top_gi),nsc)
dc <- numeric(nsc)
for(i in 1:nsc)dc[i]<-dcor(Xc[,top_gi],Xc[,sci[i]])
names(dc)<-colnames(Xc)[sci];dc_top<-head(sort(dc,decreasing=T),8)
cat(sprintf("dCor top: %s (%.4f)\n",names(dc_top)[1],dc_top[1]))

# ============ PC ============
cat("\n=== PC ===\n")
cg_genes <- names(imp_sorted)[1:min(20,length(imp_sorted))]
ci <- match(intersect(cg_genes,colnames(Xc)),colnames(Xc))
Xcaus <- Xc[,ci[1:min(20,length(ci))]];cn<-colnames(Xcaus)
suff<-list(C=cor(Xcaus),n=nrow(Xcaus))
pcf<-pc(suffStat=suff,indepTest=gaussCItest,alpha=0.05,labels=cn,verbose=FALSE)
adj_pc<-wgtMatrix(pcf@graph)
ed<-c()
for(i in 1:length(cn))for(j in 1:length(cn)){
  if(i<j&&adj_pc[i,j]==1&&adj_pc[j,i]==0)ed<-c(ed,paste(cn[i],"->",cn[j]))
  else if(i<j&&adj_pc[i,j]==0&&adj_pc[j,i]==1)ed<-c(ed,paste(cn[j],"->",cn[i]))
  else if(i<j&&adj_pc[i,j]==1&&adj_pc[j,i]==1)ed<-c(ed,paste(cn[i],"--",cn[j]))
}
cat(sprintf("PC: %d edges\n",length(ed)))

# ============ E-value ============
cat("\n=== E-value ===\n")
tglm<-glm(y_all~Xc[,top_gi],family=binomial())
tor<-exp(coef(tglm)[2]);tev<-evalues.RR(tor,rare=FALSE)
cat(sprintf("%s OR=%.2f E-value=%.2f\n",top_gene,tor,tev[1,1]))

# ============ Stability ============
cat("\n=== Stability ===\n")
Xss<-as.data.frame(X_deg[,1:min(50,ncol(X_deg))])
colnames(Xss)<-colnames(X_deg)[1:min(50,ncol(X_deg))]
ss<-stabsel(x=Xss,y=as.factor(y_all),fitfun=glmnet.lasso,cutoff=0.6,PFER=2,sampling.type="SS",B=50)
sss<-sort(ss$max[ss$max>0],decreasing=T)
cat(sprintf("Stable: %d\n",length(sss)))
if(length(sss)>0)for(i in 1:min(10,length(sss)))cat(sprintf("  %s: %.3f\n",names(sss)[i],sss[i]))

# ============ SAVE ============
sink("analysis_summary_balanced.txt")
cat("=== BaP-LC Balanced ===\n\n")
cat(sprintf("Samples: %d (T=%d,N=%d), Genes: %d\n",nrow(Xc),sum(y_all==1),sum(y_all==0),ncol(Xc)))
cat(sprintf("DEGs: %d\n",nrow(deg_sig)))
cat(sprintf("WGCNA: power=%d, ME%d r=%.3f\n",bp,best_mod,mt[best_mod,1]))
cat(sprintf("RF DEG AUC: %.4f\n",auc_deg))
if(!is.na(auc_wg))cat(sprintf("RF WGCNA+DEG AUC: %.4f\n",auc_wg))
cat(sprintf("Top gene: %s (RF=%.3f, dCor=%.3f, E-value=%.1f)\n",top_gene,imp_sorted[1],dc_top[1],tev[1,1]))
cat(sprintf("Top 15: %s\n",paste(names(imp_sorted)[1:15],collapse=", ")))
cat(sprintf("PC edges: %d, Stable: %d\n",length(ed),length(sss)))
sink()
save.image("baplc_balanced.RData")
cat("\n=== DONE ===\n");q("no")
