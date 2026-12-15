library(DESeq2)
library(pheatmap)
# Load DESeq object
dds <- readRDS("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/deseq/dds.rds")


# pull out each comaprison of interest, sort by padj, and make a list of DEGs for each
res_LSvsRS_C <- results(dds, contrast = c("treatment", "LS_Saline", "RS_Saline"), alpha=0.05)
res_LSvsRS_C <- res_LSvsRS_C[order(res_LSvsRS_C$padj),]
degs_LSvsRS_C  <- row.names(res_LSvsRS_C[which(res_LSvsRS_C$padj < 0.05),])

res_SSvsRS_C <- results(dds, contrast = c("treatment", "SS_Saline", "RS_Saline"), alpha=0.05)
res_SSvsRS_C <- res_SSvsRS_C[order(res_SSvsRS_C$padj),]
degs_SSvsRS_C  <- row.names(res_SSvsRS_C[which(res_SSvsRS_C$padj < 0.05),])

res_LSvsRS_LPS <- results(dds, contrast = c("treatment", "LS_LPS", "RS_LPS"), alpha=0.05)
res_LSvsRS_LPS <- res_LSvsRS_LPS[order(res_LSvsRS_LPS$padj),]
degs_LSvsRS_LPS  <- row.names(res_LSvsRS_LPS[which(res_LSvsRS_LPS$padj < 0.05),])

res_SSvsRS_LPS <- results(dds, contrast = c("treatment", "SS_LPS", "RS_LPS"), alpha=0.05)
res_SSvsRS_LPS <- res_SSvsRS_LPS[order(res_SSvsRS_LPS$padj),]
degs_SSvsRS_LPS  <- row.names(res_SSvsRS_LPS[which(res_SSvsRS_LPS$padj < 0.05),])

res_LS_LPSvsC <- results(dds, contrast = c("treatment", "LS_LPS", "LS_Saline"), alpha=0.05)
res_LS_LPSvsC <- res_LS_LPSvsC[order(res_LS_LPSvsC$padj),]
degs_LS_LPSvsC  <- row.names(res_LS_LPSvsC[which(res_LS_LPSvsC$padj < 0.05),])

res_RS_LPSvsC <- results(dds, contrast = c("treatment", "RS_LPS", "RS_Saline"), alpha=0.05)
res_RS_LPSvsC <- res_RS_LPSvsC[order(res_RS_LPSvsC$padj),]
degs_RS_LPSvsC  <- row.names(res_RS_LPSvsC[which(res_RS_LPSvsC$padj < 0.05),])

res_SS_LPSvsC <- results(dds, contrast = c("treatment", "SS_LPS", "SS_Saline"), alpha=0.05)
res_SS_LPSvsC <- res_SS_LPSvsC[order(res_SS_LPSvsC$padj),]
degs_SS_LPSvsC  <- row.names(res_SS_LPSvsC[which(res_SS_LPSvsC$padj < 0.05),])

#view summaries for each comaprison
summary(res_LSvsRS_C)
summary(res_SSvsRS_C)
summary(res_LSvsRS_LPS)
summary(res_SSvsRS_LPS)
summary(res_LS_LPSvsC)
summary(res_RS_LPSvsC)
summary(res_SS_LPSvsC)

#make upset plot

install.packages("UpSetR")
library(UpSetR)
outdir <- "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/upset_plots"

all_genes <- unique(c(
  degs_LSvsRS_C,
  degs_SSvsRS_C,
  degs_LSvsRS_LPS,
  degs_SSvsRS_LPS,
  degs_SS_LPSvsC,
  degs_LS_LPSvsC,
  degs_RS_LPSvsC
))

upset_df <- data.frame(
  gene = all_genes,
  LSvsRS_Saline  = as.integer(all_genes %in% degs_LSvsRS_C),
  SSvsRS_Saline  = as.integer(all_genes %in% degs_SSvsRS_C),
  LSvsRS_LPS     = as.integer(all_genes %in% degs_LSvsRS_LPS),
  SSvsRS_LPS     = as.integer(all_genes %in% degs_SSvsRS_LPS),
  LS_LPSvsSaline = as.integer(all_genes %in% degs_LS_LPSvsC),
  RS_LPSvsSaline = as.integer(all_genes %in% degs_RS_LPSvsC),
  SS_LPSvsSaline = as.integer(all_genes %in% degs_SS_LPSvsC)
)

head(upset_df)

deg.list_genotype <- list(
  LSvsRS_Saline = degs_LSvsRS_C,
  SSvsRS_Saline = degs_SSvsRS_C,
  LSvsRS_LPS    = degs_LSvsRS_LPS,
  SSvsRS_LPS    = degs_SSvsRS_LPS
)

png(paste0(outdir, "upset_genotype.png"), width = 2400, height = 1500, res = 300)
print(upset(
  fromList(deg.list_genotype),
  order.by = "freq",
  mainbar.y.label = "Number of DEGs",
  sets.x.label = "Total DEGs"
))
dev.off()

deg.list_treatment <- list(
  LS_LPSvsSaline = degs_LS_LPSvsC,
  RS_LPSvsSaline = degs_RS_LPSvsC,
  SS_LPSvsSaline = degs_SS_LPSvsC
  
)

png(paste0(outdir, "upset_treatment.png"), width = 2400, height = 1500, res = 300)
print(upset(
  fromList(deg.list_treatment),
  order.by = "freq",
  mainbar.y.label = "Number of DEGs",
  sets.x.label = "Total DEGs"
))
dev.off()
####################### A bit prettier




data.
upset(
  fromList(deg.list),
  order.by = "freq",
  main.bar.color = "grey30",
  sets.bar.color = c("#00A08A", "#CC3333", "#F2AD00"), # had to manually adjust the order
  mainbar.y.label = "Number of DEGs",
  sets.x.label = "Total DEGs"
)