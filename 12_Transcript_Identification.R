#Load Libraries
library(rtracklayer)
library(GenomicRanges)
library(dplyr)
#Import pangenome annotation
gtf <- import("Pangenome_Atlantis2.sorted.gtf")
#Asthma
#pan4_111540796_111544040
#Region coordinates
region_start <- 111540796
region_end   <- 111544040
chr <- "4"
#Define genomic region
region <- GRanges(seqnames=chr,
                  ranges=IRanges(region_start, region_end))
#Extract GTF file annotation for the region
gtf_region <- subsetByOverlaps(gtf, region)
#Extract transcripts and exons
tx_region    <- gtf_region[gtf_region$type == "transcript"]
exons_region <- gtf_region[gtf_region$type == "exon"]

df <- as.data.frame(exons_region)
#Summarize exon structure for each transcript
isoforms <- df %>%
  group_by(transcript_id) %>%
  arrange(start) %>%
  summarise(exon_structure = paste(start, end, sep="-", collapse=";"))
isoforms
#Extract exons from the exon quantification results
region_exons <- exon_table[
  exon_table$Chr == as.numeric(chr) &
    exon_table$Start >= region_start &
    exon_table$End <= region_end,]

region_exons[, c("exon", "Start", "End", "Asthma", "Healthy", "logFC")]

#Convert annotation exons to GRanges
exon_gr <- GRanges(
  seqnames = chr,
  ranges = IRanges(df$start, df$end),
  transcript_id = df$transcript_id)
#Convert quantified. exons to GRanges
region_exon_gr <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons$Start, region_exons$End))
#Identify overlapping transcripts
hits <- findOverlaps(exon_gr, region_exon_gr)

matched_transcripts <- unique(mcols(exon_gr)$transcript_id[queryHits(hits)])
matched_transcripts
#Display transcriptstructures
isoforms %>%
  filter(transcript_id %in% matched_transcripts)


#ref8_127454042_127454336 
region_start8 <- 127454042
region_end8   <- 127454336
chr <- "8"

region8 <- GRanges(seqnames=chr,
                   ranges=IRanges(region_start8, region_end8))

gtf_region8 <- subsetByOverlaps(gtf, region8)

tx_region8    <- gtf_region8[gtf_region8$type == "transcript"]
exons_region8 <- gtf_region8[gtf_region8$type == "exon"]

df8 <- as.data.frame(exons_region8)

isoforms8 <- df8 %>%
  group_by(gene_id, transcript_id) %>%
  arrange(start) %>%
  summarise(exon_structure = paste(start, end, sep="-", collapse=";"),
            .groups = "drop")
isoforms8

region_exons8 <- exon_table8[
  exon_table8$Chr == as.numeric(chr) &
    exon_table8$Start >= region_start8 &
    exon_table8$End <= region_end8,]

region_exons8[, c("exon", "Start", "End", "Asthma", "Healthy", "logFC")]

exon_gr8 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df8$start, df8$end),
  transcript_id = df8$transcript_id,
  gene_id = df8$gene_id)

region_exon_gr8 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons8$Start, region_exons8$End))

hits8 <- findOverlaps(exon_gr8, region_exon_gr8)

matched_transcripts8 <- unique(
  data.frame(
    transcript_id = mcols(exon_gr8)$transcript_id[queryHits(hits8)],
    gene_id = mcols(exon_gr8)$gene_id[queryHits(hits8)]))
matched_transcripts8

isoforms8 %>%
  filter(transcript_id %in% matched_transcripts8$transcript_id)

#pan18_68478554_68481082
region_start18 <- 68478554
region_end18   <- 68481082
chr <- "18"

region18 <- GRanges(seqnames=chr,
                    ranges=IRanges(region_start18, region_end18))

gtf_region18 <- subsetByOverlaps(gtf, region18)

tx_region18    <- gtf_region18[gtf_region18$type == "transcript"]
exons_region18 <- gtf_region18[gtf_region18$type == "exon"]

df18 <- as.data.frame(exons_region18)

isoforms18 <- df18 %>%
  group_by(gene_id, transcript_id) %>%
  arrange(start) %>%
  summarise(exon_structure = paste(start, end, sep="-", collapse=";"),
            .groups = "drop")
isoforms18

region_exons18 <- exon_table18[
  exon_table18$Chr == as.numeric(chr) &
    exon_table18$Start >= region_start18 &
    exon_table18$End <= region_end18,]

region_exons18[, c("exon","Start","End","Asthma","Healthy","logFC")]

exon_gr18 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df18$start, df18$end),
  transcript_id = df18$transcript_id,
  gene_id = df18$gene_id)

region_exon_gr18 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons18$Start, region_exons18$End))

hits18 <- findOverlaps(exon_gr18, region_exon_gr18)

matched_transcripts18 <- unique(
  data.frame(
    transcript_id = mcols(exon_gr18)$transcript_id[queryHits(hits18)],
    gene_id = mcols(exon_gr18)$gene_id[queryHits(hits18)]))
matched_transcripts18

isoforms18 %>%
  filter(transcript_id %in% matched_transcripts18$transcript_id)

#panX_97185313_97185625
region_startX <- 97185313
region_endX   <- 97185625
chr <- "X"

regionX <- GRanges(seqnames=chr,
                   ranges=IRanges(region_startX, region_endX))

gtf_regionX <- subsetByOverlaps(gtf, regionX)

tx_regionX    <- gtf_regionX[gtf_regionX$type == "transcript"]
exons_regionX <- gtf_regionX[gtf_regionX$type == "exon"]

dfX <- as.data.frame(exons_regionX)

isoformsX <- dfX %>%
  group_by(gene_id, transcript_id) %>%
  arrange(start) %>%
  summarise(exon_structure = paste(start, end, sep="-", collapse=";"),
            .groups = "drop")
isoformsX

region_exonsX <- exon_tableX[
  exon_tableX$Chr == chr &
    exon_tableX$Start >= region_startX &
    exon_tableX$End <= region_endX,]

region_exonsX[, c("exon","Start","End","Asthma","Healthy","logFC")]

exon_grX <- GRanges(
  seqnames = chr,
  ranges = IRanges(dfX$start, dfX$end),
  transcript_id = dfX$transcript_id,
  gene_id = dfX$gene_id)

region_exon_grX <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exonsX$Start, region_exonsX$End))

hitsX <- findOverlaps(exon_grX, region_exon_grX)

matched_transcriptsX <- unique(
  data.frame(
    transcript_id = mcols(exon_grX)$transcript_id[queryHits(hitsX)],
    gene_id = mcols(exon_grX)$gene_id[queryHits(hitsX)]))
matched_transcriptsX

isoformsX %>%
  filter(transcript_id %in% matched_transcriptsX$transcript_id)
#Age
#ref4_71508851_71521564
#Age status
region_start4 <- 71508851
region_end4   <- 71521564
chr <- "4"

region4 <- GRanges(seqnames=chr,
                   ranges=IRanges(region_start4, region_end4))

gtf_region4 <- subsetByOverlaps(gtf, region4)

tx_region4    <- gtf_region4[gtf_region4$type == "transcript"]
exons_region4 <- gtf_region4[gtf_region4$type == "exon"]

df4 <- as.data.frame(exons_region4)

isoforms4 <- df4 %>%
  group_by(gene_id, transcript_id) %>%
  arrange(start) %>%
  summarise(exon_structure = paste(start, end, sep="-", collapse=";"),
            .groups = "drop")
isoforms4

region_exons4 <- exon_table4[
  exon_table4$Chr == as.numeric(chr) &
    exon_table4$Start >= region_start4 &
    exon_table4$End <= region_end4,]

region_exons4[, c("exon","Start","End","Young","Mid","Old","max_logFC4")]

exon_gr4 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df4$start, df4$end),
  transcript_id = df4$transcript_id,
  gene_id = df4$gene_id)

region_exon_gr4 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons4$Start, region_exons4$End))

hits4 <- findOverlaps(exon_gr4, region_exon_gr4)

matched_transcripts4 <- unique(
  data.frame(
    transcript_id = mcols(exon_gr4)$transcript_id[queryHits(hits4)],
    gene_id = mcols(exon_gr4)$gene_id[queryHits(hits4)]))
matched_transcripts4

isoforms4 %>%
  filter(transcript_id %in% matched_transcripts4$transcript_id)

#alt5_184846546_184846945
region_start5 <- 184846546
region_end5   <- 184846945
chr <- "5"

region5 <- GRanges(seqnames=chr,
                   ranges=IRanges(region_start5, region_end5))

gtf_region5 <- subsetByOverlaps(gtf, region5)

tx_region5    <- gtf_region5[gtf_region5$type == "transcript"]
exons_region5 <- gtf_region5[gtf_region5$type == "exon"]

df5 <- as.data.frame(exons_region5)

isoforms5 <- df5 %>%
  group_by(gene_id, transcript_id) %>%
  arrange(start) %>%
  summarise(exon_structure = paste(start, end, sep="-", collapse=";"),
            .groups = "drop")
isoforms5

region_exons5 <- exon_table5[
  exon_table5$Chr == as.numeric(chr) &
    exon_table5$Start >= region_start5 &
    exon_table5$End <= region_end5,]

region_exons5[, c("exon","Start","End","Young","Mid","Old","max_logFC5")]

exon_gr5 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df5$start, df5$end),
  transcript_id = df5$transcript_id,
  gene_id = df5$gene_id)

region_exon_gr5 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons5$Start, region_exons5$End))

hits5 <- findOverlaps(exon_gr5, region_exon_gr5)

matched_transcripts5 <- unique(
  data.frame(
    transcript_id = mcols(exon_gr5)$transcript_id[queryHits(hits5)],
    gene_id = mcols(exon_gr5)$gene_id[queryHits(hits5)]))
matched_transcripts5

isoforms5 %>%
  filter(transcript_id %in% matched_transcripts5$transcript_id)

#ref7_115700985_115701547 
region_start7 <- 115700985
region_end7   <- 115701547
chr <- "7"

region7 <- GRanges(seqnames=chr,
                   ranges=IRanges(region_start7, region_end7))

gtf_region7 <- subsetByOverlaps(gtf, region7)

tx_region7    <- gtf_region7[gtf_region7$type == "transcript"]
exons_region7 <- gtf_region7[gtf_region7$type == "exon"]

df7 <- as.data.frame(exons_region7)

isoforms7 <- df7 %>%
  group_by(gene_id, transcript_id) %>%
  arrange(start) %>%
  summarise(exon_structure = paste(start, end, sep="-", collapse=";"),
            .groups = "drop")
isoforms7

region_exons7 <- exon_table7[
  exon_table7$Chr == as.numeric(chr) &
    exon_table7$Start >= region_start7 &
    exon_table7$End <= region_end7,]

region_exons7[, c("exon","Start","End","Young","Mid","Old","max_logFC7")]

exon_gr7 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df7$start, df7$end),
  transcript_id = df7$transcript_id,
  gene_id = df7$gene_id)

region_exon_gr7 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons7$Start, region_exons7$End))

hits7 <- findOverlaps(exon_gr7, region_exon_gr7)

matched_transcripts7 <- unique(
  data.frame(
    transcript_id = mcols(exon_gr7)$transcript_id[queryHits(hits7)],
    gene_id = mcols(exon_gr7)$gene_id[queryHits(hits7)]))
matched_transcripts7

isoforms7 %>%
  filter(transcript_id %in% matched_transcripts7$transcript_id)

#alt9_150966134_150966421
region_start9 <- 150966134
region_end9   <- 150966421
chr <- "9"

region9 <- GRanges(seqnames=chr,
                   ranges=IRanges(region_start9, region_end9))

gtf_region9 <- subsetByOverlaps(gtf, region9)

tx_region9    <- gtf_region9[gtf_region9$type == "transcript"]
exons_region9 <- gtf_region9[gtf_region9$type == "exon"]

df9 <- as.data.frame(exons_region9)

isoforms9 <- df9 %>%
  group_by(gene_id, transcript_id) %>%
  arrange(start) %>%
  summarise(exon_structure = paste(start, end, sep="-", collapse=";"),
            .groups = "drop")
isoforms9

region_exons9 <- exon_table9[
  exon_table9$Chr == as.numeric(chr) &
    exon_table9$Start >= region_start9 &
    exon_table9$End <= region_end9,]

region_exons9[, c("exon","Start","End","Young","Mid","Old","max_logFC9")]

exon_gr9 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df9$start, df9$end),
  transcript_id = df9$transcript_id,
  gene_id = df9$gene_id)

region_exon_gr9 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons9$Start, region_exons9$End))

hits9 <- findOverlaps(exon_gr9, region_exon_gr9)

matched_transcripts9 <- unique(
  data.frame(
    transcript_id = mcols(exon_gr9)$transcript_id[queryHits(hits9)],
    gene_id = mcols(exon_gr9)$gene_id[queryHits(hits9)]))
matched_transcripts9

isoforms9 %>%
  filter(transcript_id %in% matched_transcripts9$transcript_id)

#alt10_94943152_94971861
region_start10 <- 94943152
region_end10   <- 94971861
chr <- "10"

region10 <- GRanges(seqnames=chr,
                    ranges=IRanges(region_start10, region_end10))

gtf_region10 <- subsetByOverlaps(gtf, region10)

tx_region10    <- gtf_region10[gtf_region10$type == "transcript"]
exons_region10 <- gtf_region10[gtf_region10$type == "exon"]

df10 <- as.data.frame(exons_region10)

isoforms10 <- df10 %>%
  group_by(gene_id, transcript_id) %>%
  arrange(start) %>%
  summarise(exon_structure = paste(start, end, sep="-", collapse=";"),
            .groups = "drop")
isoforms10

region_exons10 <- exon_table10[
  exon_table10$Chr == as.numeric(chr) &
    exon_table10$Start >= region_start10 &
    exon_table10$End <= region_end10,]

region_exons10[, c("exon","Start","End","Young","Mid","Old","max_logFC10")]

exon_gr10 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df10$start, df10$end),
  transcript_id = df10$transcript_id,
  gene_id = df10$gene_id)

region_exon_gr10 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons10$Start, region_exons10$End))

hits10 <- findOverlaps(exon_gr10, region_exon_gr10)

matched_transcripts10 <- unique(
  data.frame(
    transcript_id = mcols(exon_gr10)$transcript_id[queryHits(hits10)],
    gene_id = mcols(exon_gr10)$gene_id[queryHits(hits10)]))
matched_transcripts10

isoforms10 %>%
  filter(transcript_id %in% matched_transcripts10$transcript_id)

