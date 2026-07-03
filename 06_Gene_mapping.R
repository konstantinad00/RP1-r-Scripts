#Load Libraries
library(GenomicRanges)
library(rtracklayer)
library(dplyr)
library(stringr)
#Import gtf file 
gtf <- import("Pangenome_Atlantis2.gtf")
#Keep only transcript and exon annotations
gtf_use <- gtf[mcols(gtf)$type %in% c("transcript", "exon")]
#Asthma Status
#Read significant reference regions of asthma status
asthma_sig <- read.table(
  "ref_significant_asthma.csv",
  sep = ";",
  header = TRUE,
  stringsAsFactors = FALSE
)
#Rename first column
colnames(asthma_sig)[1] <- "raw"
#Parse genomic coordinates from feature IDs
coords <- asthma_sig$raw
parsed <- str_match(coords, "ref(\\w+)_([0-9]+)_([0-9]+)")
#Create genomic coordinate columns
asthma_sig$chr   <- sub("^ref", "", parsed[,2])
asthma_sig$start <- as.numeric(parsed[,3])
asthma_sig$end   <- as.numeric(parsed[,4])
#Convert asthma regions to GRanges
asthma_gr <- GRanges(
  seqnames = asthma_sig$chr,
  ranges   = IRanges(asthma_sig$start, asthma_sig$end)
)
#Match chromosome naming style
seqlevelsStyle(asthma_gr) <- seqlevelsStyle(gtf_use)
#Find overlaps 
hits <- findOverlaps(asthma_gr, gtf_use, ignore.strand = TRUE)
q <- queryHits(hits)
s <- subjectHits(hits)
# Build annotated overlap table
annotated <- data.frame(
  chr           = as.character(seqnames(asthma_gr)[q]),
  start         = start(asthma_gr)[q],
  end           = end(asthma_gr)[q],
  gene_id       = mcols(gtf_use)$gene_id[s],
  ref_gene_id   = mcols(gtf_use)$ref_gene_id[s],
  transcript_id = mcols(gtf_use)$transcript_id[s],
  feature       = mcols(gtf_use)$type[s]
) |> unique()
#Gene mapping
gene_map <- annotated |>
  group_by(chr, start, end) |>
  summarise(
    gene_id     = paste(unique(gene_id), collapse = ";"),
    ref_gene_id = paste(unique(na.omit(ref_gene_id)), collapse = ";"),
    .groups = "drop"
  )
#Save results
write.csv(gene_map, "asthma_ref_regions_to_genes.csv", row.names = FALSE)

#Read significant alternative regions of asthma status
alt_sig <- read.table(
  "alt_significant_asthma.csv",
  sep = ";",
  header = TRUE,
  stringsAsFactors = FALSE
)
#Rename first column
colnames(alt_sig)[1] <- "raw"
#Extract only the region ID 
alt_sig$region_id <- sub(";.*$", "", alt_sig$raw)
#Parse genomic coordinates
parsed <- stringr::str_match(
  alt_sig$region_id,
  "^alt(.+?)_([0-9]+)_([0-9]+)$"
)
#Create coordinate columns
alt_sig$chr   <- parsed[,2]
alt_sig$start <- as.numeric(parsed[,3])
alt_sig$end   <- as.numeric(parsed[,4])
#Convert to GRanges
alt_gr <- GRanges(
  seqnames = alt_sig$chr,
  ranges   = IRanges(alt_sig$start, alt_sig$end)
)
#Match chromosome naming style
seqlevelsStyle(alt_gr) <- seqlevelsStyle(gtf_use)
#Find Overlaps
hits <- findOverlaps(
  alt_gr,
  gtf_use,
  ignore.strand = TRUE
)
q <- queryHits(hits)
s <- subjectHits(hits)
#Build annotation table
annotated_alt <- data.frame(
  alt_region_id = alt_sig$raw[q],
  chr           = as.character(seqnames(alt_gr)[q]),
  start         = start(alt_gr)[q],
  end           = end(alt_gr)[q],
  gene_id       = mcols(gtf_use)$gene_id[s],
  ref_gene_id   = mcols(gtf_use)$ref_gene_id[s],
  transcript_id = mcols(gtf_use)$transcript_id[s],
  feature       = mcols(gtf_use)$type[s]
) |> unique()
#Gene mapping
alt_gene_map <- annotated_alt |>
  group_by(alt_region_id, chr, start, end) |>
  summarise(
    gene_id     = paste(unique(gene_id), collapse = ";"),
    ref_gene_id = paste(unique(na.omit(ref_gene_id)), collapse = ";"),
    .groups = "drop"
  )
#Save results
write.csv(
  alt_gene_map,
  "asthma_alt_regions_to_ref_genes.csv",
  row.names = FALSE
)

#Read significant pangenome regions of asthma status
pan_sig <- read.table(
  "pan_significant_asthma.csv",
  sep = ";",
  header = TRUE,
  stringsAsFactors = FALSE
)
# Rename first column
colnames(pan_sig)[1] <- "raw"
# Extract region ID
pan_sig$region_id <- sub(";.*$", "", pan_sig$raw)
# Parse genomic coordinates
parsed <- stringr::str_match(
  pan_sig$region_id,
  "^pan(.+?)_([0-9]+)_([0-9]+)$"
)
# Create coordinate columns
pan_sig$chr   <- parsed[,2]
pan_sig$start <- as.numeric(parsed[,3])
pan_sig$end   <- as.numeric(parsed[,4])
# Convert to GRanges
pan_gr <- GRanges(
  seqnames = pan_sig$chr,
  ranges   = IRanges(pan_sig$start, pan_sig$end)
)
# Match chromosome naming
seqlevelsStyle(pan_gr) <- seqlevelsStyle(gtf_use)
# Find overlaps
hits_pan <- findOverlaps(
  pan_gr,
  gtf_use,
  ignore.strand = TRUE
)
# Build annotation table
annotated_pan <- data.frame(
  pan_region_id = pan_sig$raw[queryHits(hits_pan)],
  chr           = as.character(seqnames(pan_gr)[queryHits(hits_pan)]),
  start         = start(pan_gr)[queryHits(hits_pan)],
  end           = end(pan_gr)[queryHits(hits_pan)],
  gene_id       = mcols(gtf_use)$gene_id[subjectHits(hits_pan)],
  ref_gene_id   = mcols(gtf_use)$ref_gene_id[subjectHits(hits_pan)],
  transcript_id = mcols(gtf_use)$transcript_id[subjectHits(hits_pan)],
  feature       = mcols(gtf_use)$type[subjectHits(hits_pan)]
) |> unique()
#Gene mapping
pan_gene_map <- annotated_pan |>
  dplyr::group_by(pan_region_id, chr, start, end) |>
  dplyr::summarise(
    gene_id     = paste(unique(gene_id), collapse = ";"),
    ref_gene_id = paste(unique(na.omit(ref_gene_id)), collapse = ";"),
    .groups = "drop"
  )
#Save results
write.csv(
  pan_gene_map,
  "asthma_pan_regions_to_ref_genes.csv",
  row.names = FALSE
)

#Smoking status
#Read significant reference regions for smoking status
smoking_sig <- read.csv("ref_significant_smoking.csv",
                        stringsAsFactors = FALSE)

colnames(smoking_sig)[1] <- "raw"

coords <- smoking_sig$raw
parsed <- str_match(coords, "ref(\\w+)_([0-9]+)_([0-9]+)")

smoking_sig$chr   <- sub("^ref", "", parsed[,2])
smoking_sig$start <- as.numeric(parsed[,3])
smoking_sig$end   <- as.numeric(parsed[,4])

smoking_gr <- GRanges(
  seqnames = smoking_sig$chr,
  ranges   = IRanges(smoking_sig$start, smoking_sig$end)
)

seqlevelsStyle(smoking_gr) <- seqlevelsStyle(gtf_use)

hits <- findOverlaps(smoking_gr, gtf_use, ignore.strand = TRUE)
q <- queryHits(hits)
s <- subjectHits(hits)

annotated <- data.frame(
  chr           = as.character(seqnames(smoking_gr)[q]),
  start         = start(smoking_gr)[q],
  end           = end(smoking_gr)[q],
  gene_id       = mcols(gtf_use)$gene_id[s],
  ref_gene_id   = mcols(gtf_use)$ref_gene_id[s],
  transcript_id = mcols(gtf_use)$transcript_id[s],
  feature       = mcols(gtf_use)$type[s]
) |> unique()

gene_map <- annotated |>
  group_by(chr, start, end) |>
  summarise(
    gene_id     = paste(unique(gene_id), collapse = ";"),
    ref_gene_id = paste(unique(na.omit(ref_gene_id)), collapse = ";"),
    .groups = "drop"
  )

write.csv(
  gene_map,
  "smoking_ref_regions_to_genes.csv",
  row.names = FALSE)

##Read significant alternative regions for smoking status
alt_sig <- read.table(
  "alt_significant_smoking.csv",
  sep = ";",
  header = TRUE,
  stringsAsFactors = FALSE)

colnames(alt_sig)[1] <- "raw"

alt_sig$region_id <- sub(";.*$", "", alt_sig$raw)

parsed <- stringr::str_match(
  alt_sig$region_id,
  "^alt(.+?)_([0-9]+)_([0-9]+)$")

alt_sig$chr   <- parsed[,2]
alt_sig$start <- as.numeric(parsed[,3])
alt_sig$end   <- as.numeric(parsed[,4])

alt_gr <- GRanges(
  seqnames = alt_sig$chr,
  ranges   = IRanges(alt_sig$start, alt_sig$end)
)

seqlevelsStyle(alt_gr) <- seqlevelsStyle(gtf_use)
hits <- findOverlaps(
  alt_gr,
  gtf_use,
  ignore.strand = TRUE)
q <- queryHits(hits)
s <- subjectHits(hits)

annotated_alt <- data.frame(
  alt_region_id = alt_sig$raw[q],
  chr           = as.character(seqnames(alt_gr)[q]),
  start         = start(alt_gr)[q],
  end           = end(alt_gr)[q],
  gene_id       = mcols(gtf_use)$gene_id[s],
  ref_gene_id   = mcols(gtf_use)$ref_gene_id[s],
  transcript_id = mcols(gtf_use)$transcript_id[s],
  feature       = mcols(gtf_use)$type[s]
) |> unique()

alt_gene_map <- annotated_alt |>
  group_by(alt_region_id, chr, start, end) |>
  summarise(
    gene_id     = paste(unique(gene_id), collapse = ";"),
    ref_gene_id = paste(unique(na.omit(ref_gene_id)), collapse = ";"),
    .groups = "drop"
  )

write.csv(
  alt_gene_map,
  "smoking_alt_regions_to_ref_genes.csv",
  row.names = FALSE
)

#Age
#Read significant reference regions for age
age_sig <- read.csv("ref_significant_age.csv",
                    stringsAsFactors = FALSE)

colnames(age_sig)[1] <- "raw"

coords <- age_sig$raw
parsed <- str_match(coords, "ref(\\w+)_([0-9]+)_([0-9]+)")

age_sig$chr   <- sub("^ref", "", parsed[,2])
age_sig$start <- as.numeric(parsed[,3])
age_sig$end   <- as.numeric(parsed[,4])

age_gr <- GRanges(
  seqnames = age_sig$chr,
  ranges   = IRanges(age_sig$start, age_sig$end))

seqlevelsStyle(age_gr) <- seqlevelsStyle(gtf_use)

hits <- findOverlaps(age_gr, gtf_use, ignore.strand = TRUE)
q <- queryHits(hits)
s <- subjectHits(hits)

annotated <- data.frame(
  chr           = as.character(seqnames(age_gr)[q]),
  start         = start(age_gr)[q],
  end           = end(age_gr)[q],
  gene_id       = mcols(gtf_use)$gene_id[s],
  ref_gene_id   = mcols(gtf_use)$ref_gene_id[s],
  transcript_id = mcols(gtf_use)$transcript_id[s],
  feature       = mcols(gtf_use)$type[s]
) |> unique()

gene_map <- annotated |>
  group_by(chr, start, end) |>
  summarise(
    gene_id     = paste(unique(gene_id), collapse = ";"),
    ref_gene_id = paste(unique(na.omit(ref_gene_id)), collapse = ";"),
    .groups = "drop")

write.csv(
  gene_map,
  "age_ref_regions_to_genes.csv",
  row.names = FALSE)

#Read significant alternative regions for age 
alt_sig <- read.table(
  "alt_significant_age.csv",
  sep = ";",
  header = TRUE,
  stringsAsFactors = FALSE)

colnames(alt_sig)[1] <- "raw"

alt_sig$region_id <- sub(";.*$", "", alt_sig$raw)

parsed <- stringr::str_match(
  alt_sig$region_id,
  "^alt(.+?)_([0-9]+)_([0-9]+)$")

alt_sig$chr   <- parsed[,2]
alt_sig$start <- as.numeric(parsed[,3])
alt_sig$end   <- as.numeric(parsed[,4])

alt_gr <- GRanges(
  seqnames = alt_sig$chr,
  ranges   = IRanges(alt_sig$start, alt_sig$end))

seqlevelsStyle(alt_gr) <- seqlevelsStyle(gtf_use)

hits <- findOverlaps(
  alt_gr,
  gtf_use,
  ignore.strand = TRUE)

q <- queryHits(hits)
s <- subjectHits(hits)

annotated_alt <- data.frame(
  alt_region_id = alt_sig$raw[q],
  chr           = as.character(seqnames(alt_gr)[q]),
  start         = start(alt_gr)[q],
  end           = end(alt_gr)[q],
  gene_id       = mcols(gtf_use)$gene_id[s],
  ref_gene_id   = mcols(gtf_use)$ref_gene_id[s],
  transcript_id = mcols(gtf_use)$transcript_id[s],
  feature       = mcols(gtf_use)$type[s]
) |> unique()


alt_gene_map <- annotated_alt |>
  group_by(alt_region_id, chr, start, end) |>
  summarise(
    gene_id     = paste(unique(gene_id), collapse = ";"),
    ref_gene_id = paste(unique(na.omit(ref_gene_id)), collapse = ";"),
    .groups = "drop"
  )

write.csv(
  alt_gene_map,
  "age_alt_regions_to_ref_genes.csv",
  row.names = FALSE
)

#Read significant pangenome regions for age 
pan_sig <- read.table(
  "pan_significant_age.csv",
  sep = ";",
  header = TRUE,
  stringsAsFactors = FALSE
)

colnames(pan_sig)[1] <- "raw"

pan_sig$region_id <- sub(";.*$", "", pan_sig$raw)

parsed <- stringr::str_match(
  pan_sig$region_id,
  "^pan(.+?)_([0-9]+)_([0-9]+)$")

pan_sig$chr   <- parsed[,2]
pan_sig$start <- as.numeric(parsed[,3])
pan_sig$end   <- as.numeric(parsed[,4])

pan_gr <- GRanges(
  seqnames = pan_sig$chr,
  ranges   = IRanges(pan_sig$start, pan_sig$end))

seqlevelsStyle(pan_gr) <- seqlevelsStyle(gtf_use)

hits_pan <- findOverlaps(
  pan_gr,
  gtf_use,
  ignore.strand = TRUE)

annotated_pan <- data.frame(
  pan_region_id = pan_sig$raw[queryHits(hits_pan)],
  chr           = as.character(seqnames(pan_gr)[queryHits(hits_pan)]),
  start         = start(pan_gr)[queryHits(hits_pan)],
  end           = end(pan_gr)[queryHits(hits_pan)],
  gene_id       = mcols(gtf_use)$gene_id[subjectHits(hits_pan)],
  ref_gene_id   = mcols(gtf_use)$ref_gene_id[subjectHits(hits_pan)],
  transcript_id = mcols(gtf_use)$transcript_id[subjectHits(hits_pan)],
  feature       = mcols(gtf_use)$type[subjectHits(hits_pan)]
) |> unique()

pan_gene_map <- annotated_pan |>
  dplyr::group_by(pan_region_id, chr, start, end) |>
  dplyr::summarise(
    gene_id     = paste(unique(gene_id), collapse = ";"),
    ref_gene_id = paste(unique(na.omit(ref_gene_id)), collapse = ";"),
    .groups = "drop")

write.csv(
  pan_gene_map,
  "age_pan_regions_to_ref_genes.csv",
  row.names = FALSE)