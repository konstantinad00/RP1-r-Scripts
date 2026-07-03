library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(ggplot2)
#Read reference regions mapped to gene names for asthma status 
asthma_named <- read.csv(
  "asthma_ref_regions_with_gene_names.csv",
  stringsAsFactors = FALSE
)
#Extract unique gene symbols
asthma_genes <- asthma_named$gene_name %>%
  strsplit(";") %>%
  unlist() %>%
  unique()
#Remove white spaces
asthma_genes <- trimws(asthma_genes)
#Remove empty and missing gene symbols
asthma_genes <- asthma_genes[
  asthma_genes != "" &
    !is.na(asthma_genes)]
#Convert gene symbols to Entrez IDs
asthma_entrez <- bitr(
  asthma_genes,
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db
)
#Perform BO Biological Process Enrichment
ego_asthma <- enrichGO(
  gene          = asthma_entrez$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",          
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  readable      = TRUE
)
#Visualize enriched terms
dotplot(ego_asthma, showCategory = 20) +
  ggtitle("GO Biological Processes enriched in asthma-associated regions")
#Save results
write.csv(
  as.data.frame(ego_asthma),
  "GO_enrichment_asthma_BP.csv",
  row.names = FALSE)

#Read reference regions mapped to gene names for age 
age_named <- read.csv(
  "age_ref_regions_with_gene_names.csv",
  stringsAsFactors = FALSE)

age_genes <- age_named$gene_name %>%
  strsplit(";") %>%
  unlist() %>%
  unique()

age_genes <- trimws(age_genes)

age_genes <- age_genes[age_genes != ""]

age_entrez <- bitr(
  age_genes,
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db)

ego_age <- enrichGO(
  gene          = age_entrez$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",          
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  readable      = TRUE)

dotplot(ego_age, showCategory = 20) +
  ggtitle("GO Biological Processes enriched in age-associated regions")

write.csv(
  as.data.frame(ego_age),
  "GO_enrichment_age_BP.csv",
  row.names = FALSE)


#Read alternative regions mapped to gene names for age 
age_alt_named <- read.csv(
  "age_alt_regions_to_ref_genes_with_symbols.csv",
  stringsAsFactors = FALSE)

age_alt_genes <- age_alt_named$gene_name %>%
  strsplit(";") %>%
  unlist() %>%
  unique()

age_alt_genes <- trimws(age_alt_genes)

age_alt_genes <- age_alt_genes[age_alt_genes != ""]

age_alt_entrez <- bitr(
  age_alt_genes,
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db)

ego_alt_age <- enrichGO(
  gene          = age_alt_entrez$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",          
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  readable      = TRUE)

dotplot(ego_alt_age, showCategory = 20) +
  ggtitle("GO Biological Processes enriched in age-associated alt regions")

write.csv(
  as.data.frame(ego_alt_age),
  "GO_enrichment_age_alt_BP.csv",
  row.names = FALSE)

#Read pangenome regions mapped to gene names for age 
age_pan_named <- read.csv(
  "age_pan_regions_to_ref_genes_with_symbols.csv",
  stringsAsFactors = FALSE)

age_pan_genes <- age_pan_named$gene_name %>%
  strsplit(";") %>%
  unlist() %>%
  unique() 

age_pan_genes <- trimws(age_pan_genes)

age_pan_genes <- age_pan_genes[age_pan_genes != ""]

age_pan_entrez <- bitr(
  age_pan_genes,
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db)

ego_pan_age <- enrichGO(
  gene          = age_pan_entrez$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",          
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  readable      = TRUE)

dotplot(ego_pan_age, showCategory = 20) +
  ggtitle("GO Biological Processes enriched in age-associated pan regions")

write.csv(
  as.data.frame(ego_pan_age),
  "GO_enrichment_age_pan_BP.csv",
  row.names = FALSE)
