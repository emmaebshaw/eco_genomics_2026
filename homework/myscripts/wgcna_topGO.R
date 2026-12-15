# Load libraries
library(tidyverse)
library(topGO)
library(org.Dr.eg.db)


pink <- read.csv("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/wgcna/pink_module_genes.csv")
tan <- read.csv("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/wgcna/tan_module_genes.csv")
midnightblue<- read.csv("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/wgcna/midnightblue_module_genes.csv")
lightyellow <- read.csv("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/wgcna/lightyellow_module_genes.csv")
lightgreen <- read.csv("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/wgcna/lightgreen_module_genes.csv")

bwnet <- readRDS("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/rds/bwnet.rds")

universe   <- unique(as.character(names(bwnet$colors)))

pink_genes <- unique(as.character(pink$shortID))   
tan_genes <- unique(as.character(tan$shortID))
midnightblue_genes <- unique(as.character(midnightblue$shortID))
lightyellow_genes <-unique(as.character(lightyellow$shortID))
lightgreen_genes <-unique(as.character(lightgreen$shortID))

#pink
geneList <- factor(as.integer(universe %in% pink_genes), levels = c(0, 1))
names(geneList) <- universe
table(geneList)                               

GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              geneSel  = function(x) x == 1,
              annot    = annFUN.org,
              mapping  = "org.Dr.eg.db",
              ID       = "symbol",              
              nodeSize = 10)
GOdata

result_pink <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
result_pink

res_pink <- GenTable(GOdata, weight01 = result_pink, orderBy = "weight01",
                topNodes = 50, numChar = 1000)

write.csv(res_pink,
          "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/wgna_GO/pink_topGO_BP.csv",
          row.names = FALSE)
         
         
#tan
geneList <- factor(as.integer(universe %in% tan_genes), levels = c(0, 1))
names(geneList) <- universe
table(geneList)                               

GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              geneSel  = function(x) x == 1,
              annot    = annFUN.org,
              mapping  = "org.Dr.eg.db",
              ID       = "symbol",              
              nodeSize = 10)
GOdata

result_tan <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
result_tan

res_tan <- GenTable(GOdata, weight01 = result_tan, orderBy = "weight01",
                topNodes = 50, numChar = 1000)

write.csv(res_tan,
          "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/wgna_GO/tan_topGO_BP.csv",
          row.names = FALSE)
          
#midnightblue
geneList <- factor(as.integer(universe %in% midnightblue_genes), levels = c(0, 1))
names(geneList) <- universe
table(geneList)                               

GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              geneSel  = function(x) x == 1,
              annot    = annFUN.org,
              mapping  = "org.Dr.eg.db",
              ID       = "symbol",              
              nodeSize = 10)
GOdata

result_midnightblue <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
result_midnightblue

res_midnightblue <- GenTable(GOdata, weight01 = result_midnightblue, orderBy = "weight01",
                topNodes = 50, numChar = 1000)

write.csv(res_midnightblue,
          "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/wgna_GO/midnightblue_topGO_BP.csv",
          row.names = FALSE)
          
#lightyellow
geneList <- factor(as.integer(universe %in% lightyellow_genes), levels = c(0, 1))
names(geneList) <- universe
table(geneList)                               

GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              geneSel  = function(x) x == 1,
              annot    = annFUN.org,
              mapping  = "org.Dr.eg.db",
              ID       = "symbol",              
              nodeSize = 10)
GOdata

result_lightyellow <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
result_lightyellow

res_lightyellow <- GenTable(GOdata, weight01 = result_lightyellow, orderBy = "weight01",
                topNodes = 50, numChar = 1000)

write.csv(res_lightyellow,
          "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/wgna_GO/lightyellow_topGO_BP.csv",
          row.names = FALSE)
          
#lightgreen
geneList <- factor(as.integer(universe %in% lightgreen_genes), levels = c(0, 1))
names(geneList) <- universe
table(geneList)                               

GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              geneSel  = function(x) x == 1,
              annot    = annFUN.org,
              mapping  = "org.Dr.eg.db",
              ID       = "symbol",              
              nodeSize = 10)
GOdata

result_lightgreen <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
result_lightgreen

res_lightgreen <- GenTable(GOdata, weight01 = result_lightgreen, orderBy = "weight01",
                topNodes = 50, numChar = 1000)

write.csv(res_lightgreen,
          "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/wgna_GO/lightgreen_topGO_BP.csv",
          row.names = FALSE)