#Visualize data
library(EnhancedVolcano)
library(DESeq2)



# Load deseq object
dds <- readRDS("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/deseq/dds.rds")

# pull out each comaprison of interest
res_LSvsRS_C <- results(dds, contrast = c("treatment", "LS_Saline", "RS_Saline"))
res_SSvsRS_C <- results(dds, contrast = c("treatment", "SS_Saline", "RS_Saline"))
res_LSvsRS_LPS <- results(dds, contrast = c("treatment", "LS_LPS", "RS_LPS"))
res_SSvsRS_LPS <- results(dds, contrast = c("treatment", "SS_LPS", "RS_LPS"))
res_LS_LPSvsC <- results(dds, contrast = c("treatment", "LS_LPS", "LS_Saline"))
res_RS_LPSvsC <- results(dds, contrast = c("treatment", "RS_LPS", "RS_Saline"))
res_SS_LPSvsC <- results(dds, contrast = c("treatment", "SS_LPS", "SS_Saline"))


p1 <- EnhancedVolcano((res_LSvsRS_C), lab=rownames(res_LSvsRS_C), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_LSvsRS_C.png", plot = p1, width = 8, height = 6, dpi = 300)

p2 <- EnhancedVolcano((res_SSvsRS_C), lab=rownames(res_SSvsRS_C), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_SSvsRS_C.png", plot = p2, width = 8, height = 6, dpi = 300)

p3 <- EnhancedVolcano((res_LSvsRS_LPS), lab=rownames(res_LSvsRS_LPS), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_LSvsRS_LPS.png", plot = p3, width = 8, height = 6, dpi = 300)

p4 <- EnhancedVolcano((res_SSvsRS_LPS), lab=rownames(res_SSvsRS_LPS), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_SSvsRS_LPS.png", plot = p4, width = 8, height = 6, dpi = 300)

p5 <- EnhancedVolcano((res_LS_LPSvsC), lab=rownames(res_LS_LPSvsC), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_LS_LPSvsC.png", plot = p5, width = 8, height = 6, dpi = 300)

p6 <- EnhancedVolcano((res_RS_LPSvsC), lab=rownames(res_RS_LPSvsC), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_RS_LPSvsC.png", plot = p6, width = 8, height = 6, dpi = 300)

p7 <- EnhancedVolcano((res_SS_LPSvsC), lab=rownames(res_SS_LPSvsC), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_SS_LPSvsC.png", plot = p7, width = 8, height = 6, dpi = 300)

