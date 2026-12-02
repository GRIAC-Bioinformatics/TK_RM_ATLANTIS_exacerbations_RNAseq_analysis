# This code will run pathway analysis for the exacerbation-related gene set 
#Pathway analysis for the exacebation associated genes 

library(topGO)
library(clusterProfiler)
library(ReactomePA)
library(dplyr)
library(here)

source(here("config.R"))
knitr::opts_knit$set(root.dir = ROOT_DIR)

de.results.exac <- read.csv(OUTPUTS$de_results)

# create rank for GSEA
de.results.exac <- de.results.exac %>%
  mutate(`-10logPval` = ifelse(logFC>0, 1,-1)*-log10(PValue)) %>%
  arrange(desc (`-10logPval`))

ranks <- de.results.exac$`-10logPval`
names(ranks) <- de.results.exac$Gene

## 1. GSEA - Gene ontology 
gsea_GO <- clusterProfiler::gseGO(ranks,
                                  ont = "ALL",
                                  keyType = "ENSEMBL",
                                  OrgDb = 'org.Hs.eg.db',
                                  pvalueCutoff = 0.05,
                                  minGSSize = 10,
                                  maxGSSize = 10000)

gsea_GO_simp <- clusterProfiler::simplify(gsea_GO, cutoff=0.7, by="p.adjust", select_fun=min)
gsea_GO_df <- gsea_GO_simp@result %>%
  arrange(p.adjust) %>%
  dplyr::mutate_at(c("enrichmentScore", "NES", "pvalue", "p.adjust", "qvalue"), ~signif(., 3))
write.csv(gsea_GO_df, OUTPUTS$gsea_pathways)

## ORA GO
ora_GO <- enrichGO(gene = de.results.exac[de.results.exac$FDR < 0.05,"Gene"],
                   OrgDb = 'org.Hs.eg.db',
                   keyType = "ENSEMBL",
                   ont = "ALL",
                   pvalueCutoff = 0.05,
                   pAdjustMethod = "BH",
                   minGSSize = 10,
                   universe = de.results.exac$Gene)
ora_GO@result
ora_GO_simp <- clusterProfiler::simplify(ora_GO, cutoff=0.7, by="p.adjust", select_fun=min)

