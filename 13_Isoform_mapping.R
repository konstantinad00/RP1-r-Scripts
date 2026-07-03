#Load Libraries
library(dplyr)
library(GenomicRanges)
#Asthma status
#pan4_111540796_111544040
#Remove duplicated exons
region_exons_clean <- region_exons %>%
distinct(exon, Start, End, .keep_all = TRUE)
#Assign direction of expression
region_exons_clean$direction <- ifelse(
  region_exons_clean$Asthma > region_exons_clean$Healthy,
  "Higher in Asthma",
  "Higher in Healthy")
#Create GRanges object for exons
exon_gr <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons_clean$Start,
                   region_exons_clean$End),
  exon = region_exons_clean$exon)
#Create GRanges object for transcript isoforms
isoform_gr <- GRanges(
  seqnames = chr,
  ranges = IRanges(df$start, df$end),
  transcript_id = df$transcript_id,
  gene_id = df$gene_id)
#Identify exon-transcript overlaps
hits <- findOverlaps(isoform_gr, exon_gr, minoverlap = 20)
#Create exon to transcript mapping table
mapping <- data.frame(
  exon = mcols(exon_gr)$exon[subjectHits(hits)],
  transcript_id = mcols(isoform_gr)$transcript_id[queryHits(hits)],
  gene_id = mcols(isoform_gr)$gene_id[queryHits(hits)])
#Merge exon information with transcript annotations
final_table <- left_join(region_exons_clean,
                         mapping,
                         by = "exon")
#Keep only mapped exons
final_table <- final_table %>%
  filter(!is.na(transcript_id))
final_table

#ref8_127454042_127454336
region_exons8_clean <- region_exons8 %>%
  distinct(exon, Start, End, .keep_all = TRUE)

region_exons8_clean$direction <- ifelse(
  region_exons8_clean$Asthma > region_exons8_clean$Healthy,
  "Higher in Asthma",
  "Higher in Healthy")

exon_gr8 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons8_clean$Start,
                   region_exons8_clean$End),
  exon = region_exons8_clean$exon)

isoform_gr8 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df8$start, df8$end),
  transcript_id = df8$transcript_id,
  gene_id = df8$gene_id)

hits8 <- findOverlaps(isoform_gr8, exon_gr8, minoverlap = 20)

mapping8 <- data.frame(
  exon = mcols(exon_gr8)$exon[subjectHits(hits8)],
  transcript_id = mcols(isoform_gr8)$transcript_id[queryHits(hits8)],
  gene_id = mcols(isoform_gr8)$gene_id[queryHits(hits8)])

final_table8 <- left_join(region_exons8_clean,
                          mapping8,
                          by = "exon")

final_table8 <- final_table8 %>%
  filter(!is.na(transcript_id))
final_table8

#pan18_68478554_68481082
region_exons18_clean <- region_exons18 %>%
  distinct(exon, Start, End, .keep_all = TRUE)

region_exons18_clean$direction <- ifelse(
  region_exons18_clean$Asthma > region_exons18_clean$Healthy,
  "Higher in Asthma",
  "Higher in Healthy")

exon_gr18 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons18_clean$Start,
                   region_exons18_clean$End),
  exon = region_exons18_clean$exon)

isoform_gr18 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df18$start, df18$end),
  transcript_id = df18$transcript_id,
  gene_id = df18$gene_id)

hits18 <- findOverlaps(isoform_gr18, exon_gr18, minoverlap = 20)

mapping18 <- data.frame(
  exon = mcols(exon_gr18)$exon[subjectHits(hits18)],
  transcript_id = mcols(isoform_gr18)$transcript_id[queryHits(hits18)],
  gene_id = mcols(isoform_gr18)$gene_id[queryHits(hits18)])

final_table18 <- left_join(region_exons18_clean,
                           mapping18,
                           by = "exon")

final_table18 <- final_table18 %>%
  filter(!is.na(transcript_id))
final_table18

#panX_97185313_97185625?
region_exonsX_clean <- region_exonsX %>%
  distinct(exon, Start, End, .keep_all = TRUE)

region_exonsX_clean$direction <- ifelse(
  region_exonsX_clean$Asthma > region_exonsX_clean$Healthy,
  "Higher in Asthma",
  "Higher in Healthy")

exon_grX <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exonsX_clean$Start,
                   region_exonsX_clean$End),
  exon = region_exonsX_clean$exon)

isoform_grX <- GRanges(
  seqnames = chr,
  ranges = IRanges(dfX$start, dfX$end),
  transcript_id = dfX$transcript_id,
  gene_id = dfX$gene_id)

hitsX <- findOverlaps(isoform_grX, exon_grX, minoverlap = 20)

mappingX <- data.frame(
  exon = mcols(exon_grX)$exon[subjectHits(hitsX)],
  transcript_id = mcols(isoform_grX)$transcript_id[queryHits(hitsX)],
  gene_id = mcols(isoform_grX)$gene_id[queryHits(hitsX)])

final_tableX <- left_join(region_exonsX_clean,
                          mappingX,
                          by = "exon")

final_tableX <- final_tableX %>%
  filter(!is.na(transcript_id))
final_tableX

#Age
#ref4_71508851_71521564
region_exons4_clean <- region_exons4 %>%
  distinct(exon, Start, End, .keep_all = TRUE)

region_exons4_clean$direction <- apply(
  region_exons4_clean[, c("Young","Mid","Old")],
  1,
  function(x) {
    paste("Higher in", c("Young","Mid","Old")[which.max(x)])})

exon_gr4 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons4_clean$Start,
                   region_exons4_clean$End),
  exon = region_exons4_clean$exon)

isoform_gr4 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df4$start, df4$end),
  transcript_id = df4$transcript_id,
  gene_id = df4$gene_id)

hits4 <- findOverlaps(isoform_gr4, exon_gr4, minoverlap = 20)

mapping4 <- data.frame(
  exon = mcols(exon_gr4)$exon[subjectHits(hits4)],
  transcript_id = mcols(isoform_gr4)$transcript_id[queryHits(hits4)],
  gene_id = mcols(isoform_gr4)$gene_id[queryHits(hits4)])

final_table4 <- left_join(region_exons4_clean,
                          mapping4,
                          by = "exon")

final_table4 <- final_table4 %>%
  filter(!is.na(transcript_id))
final_table4

#alt5_184846546_184846945
region_exons5_clean <- region_exons5 %>%
  distinct(exon, Start, End, .keep_all = TRUE)

region_exons5_clean$direction <- apply(
  region_exons5_clean[, c("Young","Mid","Old")],
  1,
  function(x) {
    paste("Higher in", c("Young","Mid","Old")[which.max(x)])})

exon_gr5 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons5_clean$Start,
                   region_exons5_clean$End),
  exon = region_exons5_clean$exon)

isoform_gr5 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df5$start, df5$end),
  transcript_id = df5$transcript_id,
  gene_id = df5$gene_id)

hits5 <- findOverlaps(isoform_gr5, exon_gr5, minoverlap = 20)

mapping5 <- data.frame(
  exon = mcols(exon_gr5)$exon[subjectHits(hits5)],
  transcript_id = mcols(isoform_gr5)$transcript_id[queryHits(hits5)],
  gene_id = mcols(isoform_gr5)$gene_id[queryHits(hits5)])

final_table5 <- left_join(
  region_exons5_clean,
  mapping5,
  by = "exon")

final_table5 <- final_table5 %>%
  filter(!is.na(transcript_id))
final_table5

#ref7_115700985_115701547
region_exons7_clean <- region_exons7 %>%
  distinct(exon, Start, End, .keep_all = TRUE)

region_exons7_clean$direction <- apply(
  region_exons7_clean[, c("Young","Mid","Old")],
  1,
  function(x) {
    if (all(x == 0)) {
      "No expression"
    } else if (length(unique(x)) == 1) {
      "No difference"
    } else {
      paste("Higher in", c("Young","Mid","Old")[which.max(x)])
    }})

exon_gr7 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons7_clean$Start,
                   region_exons7_clean$End),
  exon = region_exons7_clean$exon)

isoform_gr7 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df7$start, df7$end),
  transcript_id = df7$transcript_id,
  gene_id = df7$gene_id)

hits7 <- findOverlaps(isoform_gr7, exon_gr7, minoverlap = 20)

mapping7 <- data.frame(
  exon = mcols(exon_gr7)$exon[subjectHits(hits7)],
  transcript_id = mcols(isoform_gr7)$transcript_id[queryHits(hits7)],
  gene_id = mcols(isoform_gr7)$gene_id[queryHits(hits7)])

final_table7 <- left_join(
  region_exons7_clean,
  mapping7,
  by = "exon")

final_table7 <- final_table7 %>%
  filter(!is.na(transcript_id))
final_table7

#alt9_150966134_150966421

region_exons9_clean <- region_exons9 %>%
  distinct(exon, Start, End, .keep_all = TRUE)

region_exons9_clean$direction <- apply(
  region_exons9_clean[, c("Young","Mid","Old")],
  1,
  function(x) {
    paste("Higher in", c("Young","Mid","Old")[which.max(x)])
  })

exon_gr9 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons9_clean$Start,
                   region_exons9_clean$End),
  exon = region_exons9_clean$exon)

isoform_gr9 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df9$start, df9$end),
  transcript_id = df9$transcript_id,
  gene_id = df9$gene_id)

hits9 <- findOverlaps(isoform_gr9, exon_gr9, minoverlap = 20)

mapping9 <- data.frame(
  exon = mcols(exon_gr9)$exon[subjectHits(hits9)],
  transcript_id = mcols(isoform_gr9)$transcript_id[queryHits(hits9)],
  gene_id = mcols(isoform_gr9)$gene_id[queryHits(hits9)])

final_table9 <- left_join(
  region_exons9_clean,
  mapping9,
  by = "exon")

final_table9 <- final_table9 %>%
  filter(!is.na(transcript_id))
final_table9

#alt10_94943152_94971861
region_exons10_clean <- region_exons10 %>%
  distinct(exon, Start, End, .keep_all = TRUE)

region_exons10_clean$direction <- apply(
  region_exons10_clean[, c("Young","Mid","Old")],
  1,
  function(x) {
    paste("Higher in", c("Young","Mid","Old")[which.max(x)])
  })

exon_gr10 <- GRanges(
  seqnames = chr,
  ranges = IRanges(region_exons10_clean$Start,
                   region_exons10_clean$End),
  exon = region_exons10_clean$exon)

isoform_gr10 <- GRanges(
  seqnames = chr,
  ranges = IRanges(df10$start, df10$end),
  transcript_id = df10$transcript_id,
  gene_id = df10$gene_id)

hits10 <- findOverlaps(isoform_gr10, exon_gr10, minoverlap = 20)

mapping10 <- data.frame(
  exon = mcols(exon_gr10)$exon[subjectHits(hits10)],
  transcript_id = mcols(isoform_gr10)$transcript_id[queryHits(hits10)],
  gene_id = mcols(isoform_gr10)$gene_id[queryHits(hits10)])

final_table10 <- left_join(
  region_exons10_clean,
  mapping10,
  by = "exon")

final_table10 <- final_table10 %>%
  filter(!is.na(transcript_id))
final_table10
