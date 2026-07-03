library(tidyr)
library(dplyr)
library(org.Hs.eg.db)
library(AnnotationDbi)
# Read reference regions mapped to genes for asthma
asthma <- read.csv("asthma_ref_regions_to_genes.csv",
                   stringsAsFactors = FALSE)
#Expand multiple gene IDs into separate rows
asthma_long <- asthma %>%
  separate_rows(ref_gene_id, sep = ";")
#Retrive gene symbols from ENSEMBL IDs
ensembl_to_symbol <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys     = unique(asthma_long$ref_gene_id),
  keytype  = "ENSEMBL",
  columns  = c("SYMBOL")
)
#Remove duplicated mappings
ensembl_to_symbol_clean <- ensembl_to_symbol %>%
  group_by(ENSEMBL) %>%
  summarise(
    SYMBOL = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop"
  )
#Join gene symbols back to regions
asthma_annotated <- asthma_long %>%
  left_join(ensembl_to_symbol_clean,
            by = c("ref_gene_id" = "ENSEMBL"))
#Collapse back to one row per region
asthma_named <- asthma_annotated %>%
  group_by(chr, start, end) %>%
  summarise(
    ref_gene_id = paste(unique(ref_gene_id), collapse = ";"),
    gene_name   = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop"
  )
#Save results
write.csv(
  asthma_named,
  "asthma_ref_regions_with_gene_names.csv",
  row.names = FALSE
)
# Read alternative regions mapped to genes for asthma
alt_gene_map <- read.csv(
  "asthma_alt_regions_to_ref_genes.csv",
  stringsAsFactors = FALSE)

alt_long <- alt_gene_map %>%
  separate_rows(ref_gene_id, sep = ";")

ensembl_to_symbol <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(alt_long$ref_gene_id),
  keytype = "ENSEMBL",
  columns = "SYMBOL")

ensembl_to_symbol_clean <- ensembl_to_symbol %>%
  group_by(ENSEMBL) %>%
  summarise(
    SYMBOL = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

alt_annotated <- alt_long %>%
  left_join(
    ensembl_to_symbol_clean,
    by = c("ref_gene_id" = "ENSEMBL"))

alt_named <- alt_annotated %>%
  group_by(alt_region_id, chr, start, end) %>%
  summarise(
    ref_gene_id = paste(unique(ref_gene_id), collapse = ";"),
    gene_name = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

write.csv(
  alt_named,
  "asthma_alt_regions_to_ref_genes_with_symbols.csv",
  row.names = FALSE)
# Read pangenome regions mapped to genes for asthma
pan_gene_map <- read.csv(
  "asthma_pan_regions_to_ref_genes.csv",
  stringsAsFactors = FALSE)

pan_long <- pan_gene_map %>%
  separate_rows(ref_gene_id, sep = ";")

ensembl_to_symbol <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(pan_long$ref_gene_id),
  keytype = "ENSEMBL",
  columns = "SYMBOL")

ensembl_to_symbol_clean <- ensembl_to_symbol %>%
  group_by(ENSEMBL) %>%
  summarise(
    SYMBOL = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

pan_annotated <- pan_long %>%
  left_join(
    ensembl_to_symbol_clean,
    by = c("ref_gene_id" = "ENSEMBL"))

pan_named <- pan_annotated %>%
  group_by(pan_region_id, chr, start, end) %>%
  summarise(
    ref_gene_id = paste(unique(ref_gene_id), collapse = ";"),
    gene_name = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

write.csv(
  pan_named,
  "asthma_pan_regions_to_ref_genes_with_symbols.csv",
  row.names = FALSE)

# Read reference regions mapped to genes for smoking
smoking <- read.csv(
  "smoking_ref_regions_to_genes.csv",
  stringsAsFactors = FALSE)

smoking_long <- smoking %>%
  separate_rows(ref_gene_id, sep = ";") %>%
  mutate(ref_gene_id = trimws(ref_gene_id)) %>%
  filter(ref_gene_id != "", !is.na(ref_gene_id))

ensembl_to_symbol <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(smoking_long$ref_gene_id),
  keytype = "ENSEMBL",
  columns = "SYMBOL")

ensembl_to_symbol_clean <- ensembl_to_symbol %>%
  group_by(ENSEMBL) %>%
  summarise(
    SYMBOL = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

smoking_annotated <- smoking_long %>%
  left_join(
    ensembl_to_symbol_clean,
    by = c("ref_gene_id" = "ENSEMBL"))

smoking_named <- smoking_annotated %>%
  group_by(chr, start, end) %>%
  summarise(
    ref_gene_id = paste(unique(ref_gene_id), collapse = ";"),
    gene_name = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

write.csv(
  smoking_named,
  "smoking_ref_regions_with_gene_names.csv",
  row.names = FALSE)
# Read alternative regions mapped to genes for smoking
alt_gene_map <- read.csv(
  "smoking_alt_regions_to_ref_genes.csv",
  stringsAsFactors = FALSE)

alt_long <- alt_gene_map %>%
  separate_rows(ref_gene_id, sep = ";")

ensembl_to_symbol <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(alt_long$ref_gene_id),
  keytype = "ENSEMBL",
  columns = "SYMBOL")

ensembl_to_symbol_clean <- ensembl_to_symbol %>%
  group_by(ENSEMBL) %>%
  summarise(
    SYMBOL = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

alt_annotated <- alt_long %>%
  left_join(
    ensembl_to_symbol_clean,
    by = c("ref_gene_id" = "ENSEMBL"))

alt_named <- alt_annotated %>%
  group_by(alt_region_id, chr, start, end) %>%
  summarise(
    ref_gene_id = paste(unique(ref_gene_id), collapse = ";"),
    gene_name = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

write.csv(
  alt_named,
  "smoking_alt_regions_to_ref_genes_with_symbols.csv",
  row.names = FALSE)

# Read reference regions mapped to genes for age
age <- read.csv("age_ref_regions_to_genes.csv",
                  stringsAsFactors = FALSE)
age_long <- age %>%
  separate_rows(ref_gene_id, sep = ";")

ensembl_to_symbol <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys     = unique(age_long$ref_gene_id),
  keytype  = "ENSEMBL",
  columns  = c("SYMBOL"))

ensembl_to_symbol_clean <- ensembl_to_symbol %>%
  group_by(ENSEMBL) %>%
  summarise(
    SYMBOL = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

age_annotated <- age_long %>%
  left_join(ensembl_to_symbol_clean,
            by = c("ref_gene_id" = "ENSEMBL"))

age_named <- age_annotated %>%
  group_by(chr, start, end) %>%
  summarise(
    ref_gene_id = paste(unique(ref_gene_id), collapse = ";"),
    gene_name   = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

write.csv(
  age_named,
  "age_ref_regions_with_gene_names.csv",
  row.names = FALSE) 

# Read alternative regions mapped to genes for age
alt_gene_map <- read.csv(
  "age_alt_regions_to_ref_genes.csv",
  stringsAsFactors = FALSE)

alt_long <- alt_gene_map %>%
  separate_rows(ref_gene_id, sep = ";")

ensembl_to_symbol <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(alt_long$ref_gene_id),
  keytype = "ENSEMBL",
  columns = "SYMBOL")

ensembl_to_symbol_clean <- ensembl_to_symbol %>%
  group_by(ENSEMBL) %>%
  summarise(
    SYMBOL = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

alt_annotated <- alt_long %>%
  left_join(
    ensembl_to_symbol_clean,
    by = c("ref_gene_id" = "ENSEMBL"))

alt_named <- alt_annotated %>%
  group_by(alt_region_id, chr, start, end) %>%
  summarise(
    ref_gene_id = paste(unique(ref_gene_id), collapse = ";"),
    gene_name = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

write.csv(
  alt_named,
  "age_alt_regions_to_ref_genes_with_symbols.csv",
  row.names = FALSE)

# Read pangenome regions mapped to genes for age
pan_gene_map <- read.csv(
  "age_pan_regions_to_ref_genes.csv",
  stringsAsFactors = FALSE)

pan_long <- pan_gene_map %>%
  separate_rows(ref_gene_id, sep = ";")

ensembl_to_symbol <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(pan_long$ref_gene_id),
  keytype = "ENSEMBL",
  columns = "SYMBOL")

ensembl_to_symbol_clean <- ensembl_to_symbol %>%
  group_by(ENSEMBL) %>%
  summarise(
    SYMBOL = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

pan_annotated <- pan_long %>%
  left_join(
    ensembl_to_symbol_clean,
    by = c("ref_gene_id" = "ENSEMBL"))

pan_named <- pan_annotated %>%
  group_by(pan_region_id, chr, start, end) %>%
  summarise(
    ref_gene_id = paste(unique(ref_gene_id), collapse = ";"),
    gene_name = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    .groups = "drop")

write.csv(
  pan_named,
  "age_pan_regions_to_ref_genes_with_symbols.csv",
  row.names = FALSE)