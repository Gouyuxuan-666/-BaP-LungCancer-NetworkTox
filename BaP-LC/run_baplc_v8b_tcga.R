# BaP-LC v8b: 8 GEO + TCGA (Ensembl->Symbol conversion)
library(GEOquery);library(limma);library(sva)
library(randomForest);library(pROC);library(energy);library(stabs)
library(viridis);library(pcalg);library(EValue);library(org.Hs.eg.db)
library(WGCNA)  # Load LAST to avoid cor() conflict

set.seed(20240715);setwd("/root/autodl-tmp/BaP_LC")
dir.create("figures_v8",showWarnings=F,recursive=T)
sink("baplc_v8b.log",split=TRUE)
cat("=== BaP-LC v8b: 8 GEO + TCGA ===\n")
cat(as.character(Sys.time()),"\n\n")

# ============ ANNOTATIONS ============
cat("=== Annotations ===\n")
annot570 <- readRDS("GPL570.rds")
p2g570 <- setNames(annot570[["Gene Symbol"]], annot570[["ID"]])
p2g570 <- p2g570[p2g570!="" & !is.na(p2g570)]
annot96 <- readRDS("GPL96.rds")
p2g96 <- setNames(annot96[["Gene Symbol"]], annot96[["ID"]])
p2g96 <- p2g96[p2g96!="" & !is.na(p2g96)]
cat(sprintf("GPL570: %d, GPL96: %d\n",length(p2g570),length(p2g96)))

# ============ PROBE->GENE ============
p2g_mat <- function(e, p2g, do_log=TRUE){
  cp <- intersect(rownames(e),names(p2g));e <- e[cp,];gn <- p2g[cp]
  gl <- split(1:nrow(e),gn)
  eg <- matrix(0,length(gl),ncol(e));rownames(eg) <- names(gl)
  for(gi in 1:length(gl)){idx<-gl[[gi]];eg[gi,]<-if(length(idx)==1)e[idx,]else apply(e[idx,],2,max)}
  if(do_log && max(eg,na.rm=TRUE)>100) eg <- log2(eg+1)
  eg
}

# ============ TCGA (Ensembl->Symbol) ============
cat("\n=== TCGA conversion ===\n")
tcga <- readRDS("TCGA_log2TPM.rds")
tcga_expr <- tcga[["full"]]
# Convert to matrix
tcga_expr <- as.matrix(tcga_expr);tcga_expr[!is.finite(tcga_expr)] <- 0
# Strip Ensembl version numbers
ensg <- sub("[.][0-9]+$","",rownames(tcga_expr))
# Map to gene symbols
sym_map <- select(org.Hs.eg.db, keys=ensg, columns="SYMBOL", keytype="ENSEMBL")
# Take first symbol for each Ensembl ID (handles 1:many)
sym_map <- sym_map[!is.na(sym_map$SYMBOL) & sym_map$SYMBOL!="",]
sym_map <- sym_map[!duplicated(sym_map$ENSEMBL),]
# Align
keep <- ensg %in% sym_map$ENSEMBL
tcga_expr <- tcga_expr[keep,]
ensg <- ensg[keep]
sym_vec <- sym_map$SYMBOL[match(ensg, sym_map$ENSEMBL)]
cat(sprintf("Mapped: %d/%d Ensembl IDs to %d symbols\n",length(sym_vec),length(keep),length(unique(sym_vec))))
# Aggregate duplicate symbols (max)
gl <- split(1:nrow(tcga_expr), sym_vec)
tcga_sym <- matrix(0,length(gl),ncol(tcga_expr))
rownames(tcga_sym) <- names(gl);colnames(tcga_sym) <- colnames(tcga_expr)
for(gi in 1:length(gl)){idx<-gl[[gi]];tcga_sym[gi,]<-if(length(idx)==1)tcga_expr[idx,]else apply(tcga_expr[idx,],2,max)}
cat(sprintf("After aggregate: %d genes x %d samples\n",nrow(tcga_sym),ncol(tcga_sym)))

# Select T/N samples
samples <- colnames(tcga_sym)
nm_idx <- grep("-11",samples);tm_idx <- grep("-01",samples)
cat(sprintf("TCGA: %d normals, %d tumors\n",length(nm_idx),length(tm_idx)))
set.seed(42)
n_nm <- min(200,length(nm_idx));n_tm <- min(300,length(tm_idx))
tcga_nm <- tcga_sym[,sample(nm_idx,n_nm)]
tcga_tm <- tcga_sym[,sample(tm_idx,n_tm)]
tcga_cmb <- cbind(tcga_tm,tcga_nm)
tcga_cmb <- t(scale(t(tcga_cmb)));tcga_cmb[!is.finite(tcga_cmb)] <- 0

# ============ LOAD GEO DATA ============
all_expr <- list();all_labels <- list()

cat("\n=== GPL570 ===\n")
for(fn in c("GSE19188.rds","GSE19804.rds","GSE30219.rds","GSE31210.rds","GSE37745.rds","GSE50081.rds")){
  g <- readRDS(fn);e <- exprs(g[[1]]);pd <- pData(g[[1]]);gid <- sub("[.]rds$","",fn)
  if(gid=="GSE31210"){
    txt <- tolower(pd[,"characteristics_ch1"]);is_t <- grepl("primary lung tumor",txt,fixed=TRUE);is_n <- grepl("normal lung",txt,fixed=TRUE)
  } else if(gid=="GSE50081"){
    is_t <- rep(TRUE,ncol(e));is_n <- rep(FALSE,ncol(e))
  } else {
    txt <- tolower(pd[,1]);is_t <- grepl("tumor|tumour|cancer|carcinoma|adeno|nsclc|squamous|malignant",txt) & !grepl("normal|control|healthy|adjacent",txt);is_n <- grepl("normal|control|healthy|adjacent",txt)
  }
  label <- rep(NA,ncol(e));label[is_t] <- 1;label[is_n] <- 0
  eg <- p2g_mat(e,p2g570);eg <- t(scale(t(eg)));eg[!is.finite(eg)] <- 0
  keep <- !is.na(label)
  if(sum(keep)>0){all_expr[[gid]] <- eg[,keep,drop=FALSE];all_labels[[gid]] <- label[keep];cat(sprintf("  %s: T=%d N=%d OK\n",gid,sum(label==1,na.rm=TRUE),sum(label==0,na.rm=TRUE)))}else{cat(sprintf("  %s: SKIP\n",gid))}
}

cat("\n=== GPL96 ===\n")
for(fn in c("GSE10072.rds","GSE68465.rds")){
  g <- readRDS(fn);e <- exprs(g[[1]]);pd <- pData(g[[1]]);gid <- sub("[.]rds$","",fn)
  if(gid=="GSE68465"){
    txt <- tolower(pd[,"characteristics_ch1"]);is_t <- grepl("lung adenocarcinoma",txt,fixed=TRUE);is_n <- grepl("disease_state: normal",txt,fixed=TRUE)
  } else {
    txt <- tolower(pd[,1]);is_t <- grepl("tumor|tumour|cancer|carcinoma|adeno",txt) & !grepl("normal|control|healthy|adjacent",txt);is_n <- grepl("normal|control|healthy|adjacent",txt)
  }
  label <- rep(NA,ncol(e));label[is_t] <- 1;label[is_n] <- 0
  eg <- p2g_mat(e,p2g96);eg <- t(scale(t(eg)));eg[!is.finite(eg)] <- 0
  keep <- !is.na(label)
  if(sum(keep)>0){all_expr[[gid]] <- eg[,keep,drop=FALSE];all_labels[[gid]] <- label[keep];cat(sprintf("  %s: T=%d N=%d OK\n",gid,sum(label==1,na.rm=TRUE),sum(label==0,na.rm=TRUE)))}else{cat(sprintf("  %s: SKIP\n",gid))}
}

# Add TCGA
all_expr[["TCGA"]] <- tcga_cmb
all_labels[["TCGA"]] <- c(rep(1,ncol(tcga_tm)),rep(0,ncol(tcga_nm)))
cat(sprintf("  TCGA: T=%d N=%d OK\n",ncol(tcga_tm),ncol(tcga_nm)))

# ============ MERGE ============
cat("\n=== Merge ===\n")
cg <- Reduce(intersect, lapply(all_expr,rownames))
cat(sprintf("Common genes: %d\n",length(cg)))

y_all <- c();b_all <- c();Xl <- list()
for(dn in names(all_expr)){
  e <- all_expr[[dn]][cg,,drop=FALSE];Xl[[dn]] <- e
  y_all <- c(y_all,all_labels[[dn]]);b_all <- c(b_all,rep(dn,ncol(e)))
}
na_idx <- is.na(y_all) | is.na(b_all)
if(any(na_idx)){cat(sprintf("Removing %d NA\n",sum(na_idx)));y_all<-y_all[!na_idx];b_all<-b_all[!na_idx]}

Xm <- t(do.call(cbind,Xl));Xm[!is.finite(Xm)] <- 0
Xc <- t(ComBat(dat=t(Xm),batch=b_all))
cat(sprintf("Merged: %d x %d (T=%d,N=%d)\n",nrow(Xc),ncol(Xc),sum(y_all==1),sum(y_all==0)))

# ============ DEG ============
cat("\n=== DEG ===\n")
design <- model.matrix(~y_all+b_all)
fit <- lmFit(t(Xc),design);fit2 <- eBayes(fit)
deg_res <- topTable(fit2,coef=2,number=ncol(Xc))
deg_sig <- deg_res[deg_res$adj.P.Val<0.05 & abs(deg_res$logFC)>log2(1.5),]
cat(sprintf("DEGs: %d (up=%d, down=%d)\n",nrow(deg_sig),sum(deg_sig$logFC>0),sum(deg_sig$logFC<0)))

# ============ WGCNA ============
cat("\n=== WGCNA ===\n")
nwg <- min(5000,ncol(Xc))
wg <- names(sort(apply(Xc,2,var),decreasing=TRUE)[1:nwg])
Xw <- Xc[,wg]
sft <- pickSoftThreshold(Xw,powerVector=c(1:10,seq(12,30,2)),verbose=0)
bp <- sft$powerEstimate;if(is.na(bp)) bp <- 6
cat(sprintf("Power: %d\n",bp))
net <- blockwiseModules(Xw,power=bp,TOMType="unsigned",minModuleSize=30,reassignThreshold=0,mergeCutHeight=0.25,numericLabels=TRUE,verbose=0)
mt <- cor(net$MEs,y_all);best_mod <- which.max(abs(mt[,1]))
cat(sprintf("Best ME: %d, r=%.3f\n",best_mod,mt[best_mod,1]))

# ============ ML ============
cat("\n=== ML ===\n")
mlf_deg <- rownames(deg_sig)[1:min(200,nrow(deg_sig))]
mlf_deg <- intersect(mlf_deg,colnames(Xc))
X_deg <- Xc[,mlf_deg]
n_all <- nrow(X_deg);tri <- sample(1:n_all,floor(0.7*n_all))
rf_deg <- randomForest(X_deg[tri,],as.factor(y_all[tri]),ntree=500,maxnodes=30)
pp_deg <- predict(rf_deg,X_deg[-tri,],type="prob")[,2]
auc_deg <- as.numeric(auc(roc(y_all[-tri],pp_deg)))
cat(sprintf("RF DEG AUC: %.4f\n",auc_deg))

wg_genes <- names(net$colors)[net$colors==best_mod]
mlf_wg <- intersect(rownames(deg_sig),wg_genes)
cat(sprintf("DEG+WGCNA: %d genes\n",length(mlf_wg)))
auc_wg <- NA
if(length(mlf_wg)>=20){
  X_wg <- Xc[,mlf_wg[1:min(200,length(mlf_wg))]]
  rf_wg <- randomForest(X_wg[tri,],as.factor(y_all[tri]),ntree=500,maxnodes=30)
  pp_wg <- predict(rf_wg,X_wg[-tri,],type="prob")[,2]
  auc_wg <- as.numeric(auc(roc(y_all[-tri],pp_wg)))
  cat(sprintf("RF WGCNA+DEG: AUC=%.4f\n",auc_wg))
}

imp <- importance(rf_deg)[,1];names(imp) <- mlf_deg
imp_sorted <- sort(imp,decreasing=TRUE)
top_gene <- names(imp_sorted)[1];top_gi <- which(colnames(Xc)==top_gene)
cat(sprintf("\nTop: %s (%.3f)\n",top_gene,imp_sorted[1]))
for(i in 1:15)cat(sprintf("  %2d. %s: %.3f\n",i,names(imp_sorted)[i],imp_sorted[i]))

# Early save before fragile steps
saveRDS(list(Xc=Xc,y=y_all,deg_sig=deg_sig,rf=rf_deg,auc_deg=auc_deg,imp=imp_sorted,top_gene=top_gene),"baplc_v8b_core.rds")

# ============ dCor ============
cat("\n=== dCor ===\n")
nsc <- min(1000,ncol(Xc));sci <- sample(setdiff(1:ncol(Xc),top_gi),nsc)
dc <- numeric(nsc)
for(i in 1:nsc)dc[i]<-dcor(Xc[,top_gi],Xc[,sci[i]])
names(dc)<-colnames(Xc)[sci];dc_top<-head(sort(dc,decreasing=T),8)
cat(sprintf("dCor top: %s (%.4f)\n",names(dc_top)[1],dc_top[1]))

# ============ PC ============
cat("\n=== PC ===\n")
pc_ok <- FALSE
tryCatch({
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
cat(sprintf("PC edges: %d\n",length(ed)))
pc_ok <- TRUE
}, error=function(e){cat("PC failed:",e$message,"\n");ed<<-c();pc_ok<<-FALSE})

# ============ E-value ============
cat("\n=== E-value ===\n")
tglm<-glm(y_all~Xc[,top_gi],family=binomial())
tor<-exp(coef(tglm)[2]);tev<-evalues.RR(tor,rare=FALSE)
cat(sprintf("%s OR=%.2f E-value=%.2f\n",top_gene,tor,tev[1,1]))

# ============ Stability ============
cat("\n=== Stability ===\n")
sss <- NULL
if(ncol(X_deg)>=2){
  Xss<-as.data.frame(X_deg[,1:min(50,ncol(X_deg))])
  colnames(Xss)<-colnames(X_deg)[1:min(50,ncol(X_deg))]
  ss<-stabsel(x=Xss,y=as.factor(y_all),fitfun=glmnet.lasso,cutoff=0.6,PFER=2,sampling.type="SS",B=50)
  sss<-sort(ss$max[ss$max>0],decreasing=T)
  cat(sprintf("Stable: %d\n",length(sss)))
  if(length(sss)>0)for(i in 1:min(10,length(sss)))cat(sprintf("  %s: %.3f\n",names(sss)[i],sss[i]))
}

# ============ BMA ============
cat("\n=== BMA ===\n")
bma_result <- tryCatch({
  library(BMA)
  bma_genes <- names(imp_sorted)[1:min(30,length(imp_sorted))]
  bma_idx <- match(intersect(bma_genes,colnames(Xc)),colnames(Xc))
  bma_idx <- bma_idx[!is.na(bma_idx)]
  Xbma <- as.data.frame(Xc[,bma_idx[1:min(30,length(bma_idx))]])
  bma_fit <- bic.glm(Xbma[tri,],y_all[tri],glm.family="binomial")
  bma_probs <- bma_fit$probne0;names(bma_probs) <- colnames(Xbma)
  bma_top <- sort(bma_probs,decreasing=TRUE)
  cat(sprintf("BMA top: %s (%.3f)\n",names(bma_top)[1],bma_top[1]))
  bma_probs
}, error=function(e){cat("BMA failed:",e$message,"\n");NULL})

# ============ SAVE ============
cat("\n=== Saving ===\n")
saveRDS(list(
  datasets=names(all_expr),n_samples=nrow(Xc),n_genes=ncol(Xc),
  n_T=sum(y_all==1),n_N=sum(y_all==0),
  Xc=Xc,y=y_all,deg=deg_res,deg_sig=deg_sig,
  rf=rf_deg,auc_deg=auc_deg,auc_wg=auc_wg,
  imp=imp_sorted,top_gene=top_gene,dc_top=dc_top,
  pc_edges=ed,ev=tev,stable=sss,bma=bma_result,
  wgcna_me=mt,wgcna_best=best_mod,wgcna_power=bp,train_idx=tri
),"baplc_v8b_results.rds")

sink("analysis_summary_v8b.txt")
cat("=== BaP-LC v8b: 8 GEO + TCGA ===\n\n")
cat(sprintf("Datasets: %s\n",paste(names(all_expr),collapse=", ")))
cat(sprintf("Samples: %d (T=%d,N=%d), Genes: %d\n",nrow(Xc),sum(y_all==1),sum(y_all==0),ncol(Xc)))
cat(sprintf("DEGs: %d (up=%d, down=%d)\n",nrow(deg_sig),sum(deg_sig$logFC>0),sum(deg_sig$logFC<0)))
cat(sprintf("WGCNA: power=%d, ME%d r=%.3f\n",bp,best_mod,mt[best_mod,1]))
cat(sprintf("RF DEG AUC: %.4f\n",auc_deg))
if(!is.na(auc_wg))cat(sprintf("RF WGCNA+DEG AUC: %.4f\n",auc_wg))
cat(sprintf("Top gene: %s (RF=%.3f)\n",top_gene,imp_sorted[1]))
cat(sprintf("dCor top: %s (%.4f)\n",names(dc_top)[1],dc_top[1]))
cat(sprintf("E-value: %.2f (OR=%.2f)\n",tev[1,1],tor))
cat(sprintf("Top 15: %s\n",paste(names(imp_sorted)[1:min(15,length(imp_sorted))],collapse=", ")))
cat(sprintf("PC edges: %d, Stable: %d\n",length(ed),if(!is.null(sss))length(sss)else 0))
sink()

cat("\n=== DONE v8b ===\n");cat(as.character(Sys.time()),"\n")
sink();q("no")
