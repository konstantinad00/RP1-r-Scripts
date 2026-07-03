#Load Libraries
library(dplyr)
library(tidyr)
#Read GWAS Catalog
gwas <- read.delim(
  "gwas.tsv",
  stringsAsFactors = FALSE)
#Extract reported GWAS genes
gwas_genes <- as.character(gwas$REPORTED.GENE.S.) %>%
  strsplit(",|;| - ") %>%
  unlist() %>%
  trimws() %>%
  unique()
#Remove empty or invalid gene symbols
gwas_genes <- gwas_genes[
  !is.na(gwas_genes) &
    gwas_genes != "" &
    grepl("^[A-Za-z0-9-]+$", gwas_genes)]
#Expand GWAS reported genes
gwas_reported_df <- gwas %>%
  filter(!is.na(REPORTED.GENE.S.)) %>%
  mutate(gene_symbol = REPORTED.GENE.S.) %>%
  separate_rows(gene_symbol, sep = ",|;| - ") %>%
  mutate(gene_symbol = trimws(gene_symbol)) %>%
  filter(
    gene_symbol != "",
    grepl("^[A-Za-z0-9-]+$", gene_symbol))

#Read alternative asthma regions
alt_df <- read.csv(
  "alt_asthma_regions_with_gene_names.csv",
  stringsAsFactors = FALSE
)
#Extract ALT gene symbols
alt_genes <- alt_df$gene_symbol %>%
  strsplit("[;:,]") %>%
  unlist() %>%
  trimws() %>%
  unique()
#Remove empty or invalid symbols
alt_genes <- alt_genes[
  !is.na(alt_genes) &
    alt_genes != "" &
    grepl("^[A-Za-z0-9-]+$", alt_genes)]
#Number of overlapping genes
overlap_alt <- intersect(
  gwas_genes,
  alt_genes)
#Expand ALT gene symbols
alt_long <- alt_df %>%
  filter(!is.na(gene_symbol)) %>%
  separate_rows(gene_symbol, sep = "[;:,]") %>%
  mutate(gene_symbol = trimws(gene_symbol)) %>%
  filter(
    gene_symbol != "",
    grepl("^[A-Za-z0-9-]+$", gene_symbol)
  )
#Merge ALT regions with GWAS genes
merged_alt <- merge(
  alt_long,
  gwas_reported_df,
  by = "gene_symbol")
#Save results
write.csv(
  merged_alt,
  "alt_asthma_regions_merged_with_GWAS_REPORTED_genes.csv",
  row.names = FALSE
)
#Read pangenome asthma regions
pan_df <- read.csv(
  "asthma_pan_regions_to_ref_genes_with_symbols.csv",
  stringsAsFactors = FALSE)

pan_genes <- pan_df$gene_symbol %>%
  strsplit("[;:,]") %>%
  unlist() %>%
  trimws() %>%
  unique()

pan_genes <- pan_genes[
  !is.na(pan_genes) &
    pan_genes != "" &
    grepl("^[A-Za-z0-9-]+$", pan_genes)
]

overlap_pan <- intersect(
  gwas_genes,
  pan_genes)

pan_long <- pan_df %>%
  filter(!is.na(gene_symbol)) %>%
  separate_rows(gene_symbol, sep = "[;:,]") %>%
  mutate(gene_symbol = trimws(gene_symbol)) %>%
  filter(
    gene_symbol != "",
    grepl("^[A-Za-z0-9-]+$", gene_symbol))

merged_pan <- merge(
  pan_long,
  gwas_reported_df,
  by = "gene_symbol")

write.csv(
  merged_pan,
  "pan_asthma_regions_merged_with_GWAS_REPORTED_genes.csv",
  row.names = FALSE)