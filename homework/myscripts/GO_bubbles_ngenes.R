library(dplyr)
library(ggplot2)
setwd("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/signed_topGO")

comparisons <- c("LSvsRS_C", "SSvsRS_C", "LSvsRS_LPS", "SSvsRS_LPS",
                 "LS_LPSvsC", "RS_LPSvsC", "SS_LPSvsC")

# Edit these to match your design (one per comparison)
labels <- c(LSvsRS_C = "LS vs RS Saline", SSvsRS_C = "SS vs RS Saline",
            LSvsRS_LPS = "LS vs RS LPS", SSvsRS_LPS = "SS vs RS LPS",
            LS_LPSvsC = "LS LPS vs C", RS_LPSvsC = "RS LPS vs C",
            SS_LPSvsC = "SS LPS vs C")

for (comp in comparisons) {
  for (dir in c("up", "down")) {
    go <- read.csv(paste0(comp, "_GO_", dir, ".csv"), stringsAsFactors = FALSE)

    go$weightFisher <- as.numeric(gsub("^<\\s*", "", go$weightFisher))
    go$Significant  <- as.numeric(go$Significant)
    go$minusLogP    <- -log10(go$weightFisher)

    go_top10 <- go %>% arrange(weightFisher) %>% dplyr::slice_head(n = 10)
    go_top10$Term <- factor(go_top10$Term, levels = rev(go_top10$Term))

    p <- ggplot(go_top10, aes(x = minusLogP, y = Term)) +
      geom_point(aes(size = Significant, color = minusLogP)) +
      scale_color_viridis_c() +
      theme_bw(base_size = 14) +
      labs(title = paste0("Top GO Terms: ",
                          ifelse(dir == "up", "Upregulated ", "Downregulated "),
                          labels[comp]),
           x = expression(-logp), y = "GO Term",
           color = expression(-logp), size = "Significant\nGenes")

    ggsave(paste0(comp, "_", dir, "_bubble2.png"), plot = p,
           width = 12, height = 6, units = "in", dpi = 300)
  }
}