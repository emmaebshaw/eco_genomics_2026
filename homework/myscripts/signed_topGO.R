# Install TopGO package 
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("topGO")

# Install genome wide annotation for zebrafish
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("org.Dr.eg.db")

# Load packages
library(tidyverse)
library(topGO)
library(org.Dr.eg.db)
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

# write csvs for each of these results
res_list <- list(
  LSvsRS_C = res_LSvsRS_C,
  SSvsRS_C = res_SSvsRS_C,
  LSvsRS_LPS = res_LSvsRS_LPS,
  SSvsRS_LPS = res_SSvsRS_LPS,
  LS_LPSvsC = res_LS_LPSvsC,
  RS_LPSvsC = res_RS_LPSvsC,
  SS_LPSvsC = res_SS_LPSvsC
)

for (nm in names(res_list)) {
  df <- as.data.frame(res_list[[nm]])
  df$shortID <- rownames(df)
  df <- df[, c("shortID", setdiff(colnames(df), "shortID"))]
  write.csv(df, file.path("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/deseq", 
            paste0(nm, "_deseq.csv")),
            row.names = FALSE)
}

# make reusable signed topGO function
run_topGO_contrast <- function(
    infile,
    outfile,
    direction = c("up", "down"),
    ontology = "BP",
    padj.cutoff = 0.05){
  
  direction <- match.arg(direction)
  
  deseq <- read.csv(
    infile,
    stringsAsFactors = FALSE
  )
  
  deseq <- subset(
    deseq,
    !is.na(padj) & !is.na(log2FoldChange)
  )
  
  right_sign <- if (direction == "up") {
    deseq$log2FoldChange > 1
  } else {
    deseq$log2FoldChange < -1
  }
  
  is_sig <- deseq$padj <= padj.cutoff & right_sign
  
  geneList <- factor(
    as.integer(is_sig), levels = c(0,1)
  )
  
  names(geneList) <- deseq$shortID
  
  cat("\nDirection:",
      direction)
  
  cat("\nGenes tested:",
      length(geneList))
  
  cat("\nSignificant genes:",
      sum(geneList == 1),
      "\n")
  
  GOdata <- new(
    "topGOdata",
    ontology = ontology,
    allGenes = geneList,
    geneSelectionFun = function(x) x == 1,
    mapping = "org.Dr.eg.db",
    annot = annFUN.org,
    ID = "symbol"
  )
  
  resultWeight <- runTest(
    GOdata,
    algorithm = "weight01",
    statistic = "fisher"
  )
  
  GOresults <- GenTable(
    GOdata,
    weightFisher = resultWeight,
    orderBy = "weightFisher",
    topNodes = 100,
    numChar = 1000
  )
  
  GOresults$direction <- direction  
  
  write.csv(
    GOresults,
    outfile,
    row.names = FALSE
  )
  
  return(GOresults)
}

## Run topGO function on each comparison for up and down
setwd("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/deseq")
# Define OUT_DIR
OUT_DIR <- "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/signed_topGO"

# for LSvsRS_C
GO_LSvsRS_C_up <- run_topGO_contrast(
  infile = "LSvsRS_C_deseq.csv",
  outfile = paste0(OUT_DIR, "/LSvsRS_C_GO_up.csv"),
  direction = "up"
)

GO_LSvsRS_C_down <- run_topGO_contrast(
  infile = "LSvsRS_C_deseq.csv",
  outfile = paste0(OUT_DIR, "/LSvsRS_C_GO_down.csv"),
  direction = "down"
)

# for SSvsRS_C
GO_SSvsRS_C_up <- run_topGO_contrast(
  infile = "SSvsRS_C_deseq.csv",
  outfile = paste0(OUT_DIR, "/SSvsRS_C_GO_up.csv"),
  direction = "up"
)

GO_SSvsRS_C_down <- run_topGO_contrast(
  infile = "SSvsRS_C_deseq.csv",
  outfile = paste0(OUT_DIR, "/SSvsRS_C_GO_down.csv"),
  direction = "down"
)
# for LSvsRS_LPS
GO_LSvsRS_LPS_up <- run_topGO_contrast(
  infile = "LSvsRS_LPS_deseq.csv",
  outfile = paste0(OUT_DIR, "/LSvsRS_LPS_GO_up.csv"),
  direction = "up"
)

GO_LSvsRS_LPS_down <- run_topGO_contrast(
  infile = "LSvsRS_LPS_deseq.csv",
  outfile = paste0(OUT_DIR, "/LSvsRS_LPS_GO_down.csv"),
  direction = "down"
)
# for SSvsRS_LPS
GO_SSvsRS_LPS_up <- run_topGO_contrast(
  infile = "SSvsRS_LPS_deseq.csv",
  outfile = paste0(OUT_DIR, "/SSvsRS_LPS_GO_up.csv"),
  direction = "up"
)

GO_SSvsRS_LPS_down <- run_topGO_contrast(
  infile = "SSvsRS_LPS_deseq.csv",
  outfile = paste0(OUT_DIR, "/SSvsRS_LPS_GO_down.csv"),
  direction = "down"
)

# for LS_LPSvsC up
GO_LS_LPSvsC_up <- run_topGO_contrast(
  infile = "LS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/LS_LPSvsC_GO_up.csv"),
  direction = "up"
)

GO_LS_LPSvsC_down <- run_topGO_contrast(
  infile = "LS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/LS_LPSvsC_GO_down.csv"),
  direction = "down"
)
# for RS_LPSvsC
GO_RS_LPSvsC_up <- run_topGO_contrast(
  infile = "RS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/RS_LPSvsC_GO_up.csv"),
  direction = "up"
)

GO_RS_LPSvsC_down <- run_topGO_contrast(
  infile = "RS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/RS_LPSvsC_GO_down.csv"),
  direction = "down"
)
# for SS_LPSvsC
GO_SS_LPSvsC_up <- run_topGO_contrast(
  infile = "SS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/SS_LPSvsC_GO_up.csv"),
  direction = "up"
)

GO_SS_LPSvsC_down <- run_topGO_contrast(
  infile = "SS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/SS_LPSvsC_GO_down.csv"),
  direction = "down"
)

# Visualize it 
library(dplyr)
setwd("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/signed_topGO")

# for LSvsRS_C up
go <- read.csv(
  "LSvsRS_C_GO_up.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Upregulated LS vs RS Saline ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("LSvsRS_C_up_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)

# for LSvsRS_C_down
go <- read.csv(
  "LSvsRS_C_GO_down.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Downregulated LS vs RS Saline ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("LSvsRS_C_down_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)

# for SSvsRS_C_up
go <- read.csv(
  "SSvsRS_C_GO_up.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Upregulated SS vs RS Saline ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("SSvsRS_C_up_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)

# for SSvsRS_C_down
go <- read.csv(
  "SSvsRS_C_GO_down.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Downregulated SS vs RS Saline ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("SSvsRS_C_down_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)

# for LSvsRS_LPS_up
go <- read.csv(
  "LSvsRS_LPS_GO_up.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Upregulated LS vs RS LPS ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("LSvsRS_LPS_up_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)
# for LSvsRS_LPS_down
go <- read.csv(
  "LSvsRS_LPS_GO_down.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Downregulated LS vs RS LPS ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("LSvsRS_LPS_down_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)


# for SSvsRS_LPS_up
go <- read.csv(
  "SSvsRS_LPS_GO_up.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Upregulated SS vs RS LPS ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("SSvsRS_LPS_up_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)
# for LSvsRS_LPS_down
go <- read.csv(
  "SSvsRS_LPS_GO_down.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Downregulated SS vs RS LPS ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("SSvsRS_LPS_down_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)


# for LS_LPSvsC_up
go <- read.csv(
  "LS_LPSvsC_GO_up.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Upregulated LS LPS vs Saline ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("LS_LPSvsC_up_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)
# for LS_LPSvsC_down
go <- read.csv(
  "LS_LPSvsC_GO_down.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Downregulated LS LPS vs C ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("LS_LPSvsC_down_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)


# for RS_LPSvsC_up
go <- read.csv(
  "RS_LPSvsC_GO_up.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Upregulated RS LPS vs Saline ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("RS_LPSvsC_up_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)
# for RS_LPSvsC_down
go <- read.csv(
  "RS_LPSvsC_GO_down.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Downregulated RS LPS vs C ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("RS_LPSvsC_down_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)

#######SS_LPSvsC
# for SS_LPSvsC_up
go <- read.csv(
  "SS_LPSvsC_GO_up.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Upregulated SS LPS vs Saline ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("SS_LPSvsC_up_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)
# for SS_LPSvsC_down
go <- read.csv(
  "SS_LPSvsC_GO_down.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weightFisher <- gsub("^<\\s*", "", go$weightFisher)

go$weightFisher <- as.numeric(go$weightFisher)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weightFisher)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weightFisher) %>%
  dplyr::slice(1:10)

# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Downregulated SS LPS vs C ",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("SS_LPSvsC_down_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)

