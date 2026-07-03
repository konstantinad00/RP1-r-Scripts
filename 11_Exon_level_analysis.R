#exon quantification for pan4_111540796_111544040
#Load counts in R
counts <- read.table("counts_region4.txt",
                     header=TRUE,
                     comment.char="#",
                     stringsAsFactors=FALSE)

counts_numeric <- counts[, -(1:6)]
#calculation of library sizes
lib_sizes <- colSums(counts_numeric)
#CPM normalization
counts_norm <- t( t(counts_numeric) / lib_sizes * 1e6 )
#Define condition
condition <- ifelse(grepl("Asthma", colnames(counts_norm)),
                    "Asthma", "Healthy")
#Mean normalized eon counts
asthma_counts <- rowMeans(counts_norm[, condition=="Asthma", drop=FALSE])
healthy_counts <- rowMeans(counts_norm[, condition=="Healthy", drop=FALSE])
#Calculate lohg2 fold change
logFC <- log2((asthma_counts + 1) / (healthy_counts + 1))
#Create exon summary table 
exon_table <- data.frame(
  exon = counts$Geneid,
  Chr = counts$Chr,
  Start = counts$Start,
  End = counts$End,
  Asthma = asthma_counts,
  Healthy = healthy_counts,
  logFC = logFC)

strong_exons <- exon_table[
  abs(exon_table$logFC) > 1 &
    (exon_table$Asthma + exon_table$Healthy) > 10,]
#Rank exons by absolute fold change
strong_exons_sorted <- strong_exons[
  order(abs(strong_exons$logFC), decreasing=TRUE),]
#Assign direction of change
strong_exons_sorted$direction <- ifelse(
  strong_exons_sorted$logFC > 0,
  "Asthma",
  "Healthy")
#Save results
write.table(
  strong_exons_sorted,
  "strong_exon_usage.txt",
  sep="\t",
  row.names=FALSE,
  quote=FALSE)
#Display strong exons
strong_exons[, c("Chr", "Start", "End", "logFC")]
#Check the genomic coordinates of strong exons
range(strong_exons$Start)
range(strong_exons$End) 
#Extract exons within the region of interest 
target <- exon_table[
  exon_table$Chr == 4 &
    exon_table$Start >= 111540796 &
    exon_table$End <= 111544040,]

target[, c("exon", "Start", "End", "Asthma", "Healthy", "logFC")]
#Extract strongly differentially used exons within the region
target_strong <- strong_exons[
  strong_exons$Chr == 4 &
    strong_exons$Start >= 111540796 &
    strong_exons$End <= 111544040,]

target_strong[, c("exon", "Start", "End", "Asthma", "Healthy", "logFC")]

#exon quantification for ref8_127454042_127454336

counts8 <- read.table("counts_region8.txt",
                      header=TRUE,
                      comment.char="#",
                      stringsAsFactors=FALSE)

counts8_numeric <- counts8[, -(1:6)]

lib_sizes8 <- colSums(counts8_numeric)
counts8_norm <- t( t(counts8_numeric) / lib_sizes8 * 1e6 )

condition8 <- ifelse(grepl("Asthma",
                           colnames(counts8_norm)),
                     "Asthma", "Healthy")

asthma_counts8 <- rowMeans(counts8_norm[, condition8=="Asthma", drop=FALSE])
healthy_counts8 <- rowMeans(counts8_norm[, condition8=="Healthy", drop=FALSE])
logFC8 <- log2((asthma_counts8 + 1) / (healthy_counts8 + 1))

exon_table8 <- data.frame(
  exon = counts8$Geneid,
  Chr = counts8$Chr,
  Start = counts8$Start,
  End = counts8$End,
  Asthma = asthma_counts8,
  Healthy = healthy_counts8,
  logFC = logFC8)

strong_exons8 <- exon_table8[
  abs(exon_table8$logFC) > 1 &
    (exon_table8$Asthma + exon_table8$Healthy) > 10,]

strong_exons_sorted8 <- strong_exons8[
  order(abs(strong_exons8$logFC), decreasing=TRUE),]

strong_exons_sorted8$direction <- ifelse(
  strong_exons_sorted8$logFC > 0,
  "Asthma",
  "Healthy")

write.table(
  strong_exons_sorted8,
  "strong_exon_usage_region8.txt",
  sep="\t",
  row.names=FALSE,
  quote=FALSE)

strong_exons8[, c("Chr", "Start", "End", "logFC")]

target8 <- exon_table8[
  exon_table8$Chr == 8 &
    exon_table8$Start >= 127454042 &
    exon_table8$End <= 127454336,]

target8[, c("exon", "Start", "End", "Asthma", "Healthy", "logFC")]

target_strong8 <- strong_exons8[
  strong_exons8$Chr == 8 &
    strong_exons8$Start >= 127454042 &
    strong_exons8$End <= 127454336,]

target_strong8[, c("exon", "Start", "End", "Asthma", "Healthy", "logFC")]

#exon quantification for pan18_68478554_68481082
counts18 <- read.table("counts_region18.txt",
                       header=TRUE,
                       comment.char="#",
                       stringsAsFactors=FALSE)

counts18_numeric <- counts18[, -(1:6)]

lib_sizes18 <- colSums(counts18_numeric)

counts18_norm <- t( t(counts18_numeric) / lib_sizes18 * 1e6 )

condition18 <- ifelse(grepl("Asthma", colnames(counts18_norm)),
                      "Asthma", "Healthy")

asthma_counts18 <- rowMeans(counts18_norm[, condition18=="Asthma", drop=FALSE])
healthy_counts18 <- rowMeans(counts18_norm[, condition18=="Healthy", drop=FALSE])
logFC18 <- log2((asthma_counts18 + 1) / (healthy_counts18 + 1))

exon_table18 <- data.frame(
  exon = counts18$Geneid,
  Chr = counts18$Chr,
  Start = counts18$Start,
  End = counts18$End,
  Asthma = asthma_counts18,
  Healthy = healthy_counts18,
  logFC = logFC18)
strong_exons18 <- exon_table18[
  abs(exon_table18$logFC) > 1 &
    (exon_table18$Asthma + exon_table18$Healthy) > 10,]

strong_exons_sorted18 <- strong_exons18[
  order(abs(strong_exons18$logFC), decreasing=TRUE),]

strong_exons_sorted18$direction <- ifelse(
  strong_exons_sorted18$logFC > 0,
  "Asthma",
  "Healthy")

write.table(
  strong_exons_sorted18,
  "strong_exon_usage_region18.txt",
  sep="\t",
  row.names=FALSE,
  quote=FALSE)
strong_exons18[, c("Chr", "Start", "End", "logFC")]

target18 <- exon_table18[
  exon_table18$Chr == 18 &
    exon_table18$Start >= 68478554 &
    exon_table18$End <= 68481082,]
target18[, c("exon", "Start", "End", "Asthma", "Healthy", "logFC")]

target_strong18 <- strong_exons18[
  strong_exons18$Chr == 18 &
    strong_exons18$Start >= 68478554 &
    strong_exons18$End <= 68481082,]

target_strong18[, c("exon", "Start", "End", "Asthma", "Healthy", "logFC")]

#exon quantification for panX_97185313_97185625
countsX <- read.table("counts_regionX.txt",
                      header=TRUE,
                      comment.char="#",
                      stringsAsFactors=FALSE)

countsX_numeric <- countsX[, -(1:6)]

lib_sizesX <- colSums(countsX_numeric)

countsX_norm <- t( t(countsX_numeric) / lib_sizesX * 1e6 )
conditionX <- ifelse(grepl("Asthma", colnames(countsX_norm)),
                     "Asthma", "Healthy")

asthma_countsX <- rowMeans(countsX_norm[, conditionX=="Asthma", drop=FALSE])
healthy_countsX <- rowMeans(countsX_norm[, conditionX=="Healthy", drop=FALSE])
logFCX <- log2((asthma_countsX + 1) / (healthy_countsX + 1))

exon_tableX <- data.frame(
  exon = countsX$Geneid,
  Chr = countsX$Chr,
  Start = countsX$Start,
  End = countsX$End,
  Asthma = asthma_countsX,
  Healthy = healthy_countsX,
  logFC = logFCX)

strong_exonsX <- exon_tableX[
  abs(exon_tableX$logFC) > 1 &
    (exon_tableX$Asthma + exon_tableX$Healthy) > 10,]

strong_exons_sortedX <- strong_exonsX[
  order(abs(strong_exonsX$logFC), decreasing=TRUE),]

strong_exons_sortedX$direction <- ifelse(
  strong_exons_sortedX$logFC > 0,
  "Asthma",
  "Healthy")

write.table(
  strong_exons_sortedX,
  "strong_exon_usage_regionX.txt",
  sep="\t",
  row.names=FALSE,
  quote=FALSE)

strong_exonsX[, c("Chr", "Start", "End", "logFC")]

targetX <- exon_tableX[
  exon_tableX$Chr == "X" &
    exon_tableX$Start >= 97185313 &
    exon_tableX$End <= 97185625,]

targetX[, c("exon", "Start", "End", "Asthma", "Healthy", "logFC")]
target_strongX <- strong_exonsX[
  strong_exonsX$Chr == "X" &
    strong_exonsX$Start >= 97185313 &
    strong_exonsX$End <= 97185625,]

target_strongX[, c("exon", "Start", "End", "Asthma", "Healthy", "logFC")]

#exon quantification for ref4_71508851_71521564
counts4 <- read.table("counts_region4_age.txt",
                      header=TRUE,
                      comment.char="#",
                      stringsAsFactors=FALSE)

counts4_numeric <- counts4[, -(1:6)]

lib_sizes4 <- colSums(counts4_numeric)
counts4_norm <- t( t(counts4_numeric) / lib_sizes4 * 1e6 )

condition4 <- ifelse(grepl("Young", colnames(counts4_norm)), "Young",
                     ifelse(grepl("Mid", colnames(counts4_norm)), "Mid",
                            "Old"))

young_counts4 <- rowMeans(counts4_norm[, condition4=="Young", drop=FALSE])
mid_counts4   <- rowMeans(counts4_norm[, condition4=="Mid", drop=FALSE])
old_counts4   <- rowMeans(counts4_norm[, condition4=="Old", drop=FALSE])

logFC_Y_vs_M4 <- log2((young_counts4 + 1) / (mid_counts4 + 1))
logFC_Y_vs_O4 <- log2((young_counts4 + 1) / (old_counts4 + 1))
logFC_M_vs_O4 <- log2((mid_counts4 + 1) / (old_counts4 + 1))

exon_table4 <- data.frame(
  exon = counts4$Geneid,
  Chr = counts4$Chr,
  Start = counts4$Start,
  End = counts4$End,
  Young = young_counts4,
  Mid = mid_counts4,
  Old = old_counts4,
  logFC_Y_vs_M = logFC_Y_vs_M4,
  logFC_Y_vs_O = logFC_Y_vs_O4,
  logFC_M_vs_O = logFC_M_vs_O4)

exon_table4$max_logFC4 <- apply(
  exon_table4[, c("logFC_Y_vs_M","logFC_Y_vs_O","logFC_M_vs_O")],
  1,
  function(x) max(abs(x)))

strong_exons4 <- exon_table4[
  exon_table4$max_logFC4 > 1 &
    (exon_table4$Young + exon_table4$Mid + exon_table4$Old) > 10,]

strong_exons_sorted4 <- strong_exons4[
  order(strong_exons4$max_logFC4, decreasing=TRUE),]

strong_exons_sorted4$main_comparison4 <- apply(
  strong_exons_sorted4[, c("logFC_Y_vs_M","logFC_Y_vs_O","logFC_M_vs_O")],
  1,
  function(x) {
    c("Y_vs_M","Y_vs_O","M_vs_O")[which.max(abs(x))]
  })

strong_exons_sorted4$direction4 <- ifelse(
  strong_exons_sorted4$main_comparison4 == "Y_vs_O" & strong_exons_sorted4$logFC_Y_vs_O > 0,
  "Higher in Young",
  ifelse(
    strong_exons_sorted4$main_comparison4 == "Y_vs_O",
    "Higher in Old",
    "Other"))

write.table(
  strong_exons_sorted4,
  "strong_exon_usage_region4_age.txt",
  sep="\t",
  row.names=FALSE,
  quote=FALSE)
 
strong_exons4[, c("Chr", "Start", "End", "max_logFC4")]

target4 <- exon_table4[
  exon_table4$Chr == 4 &
    exon_table4$Start >= 71508851 &
    exon_table4$End <= 71521564,]

target4[, c("exon", "Start", "End", "Young", "Mid", "Old", "max_logFC4")]

target_strong4 <- strong_exons_sorted4[
  strong_exons_sorted4$Chr == 4 &
    strong_exons_sorted4$Start >= 71508851 &
    strong_exons_sorted4$End <= 71521564,]

target_strong4[, c("exon", "Start", "End", "max_logFC4", "main_comparison4")]

#exon quantification for alt5_184846546_184846945
counts5 <- read.table("counts_region5_age.txt",
                      header=TRUE,
                      comment.char="#",
                      stringsAsFactors=FALSE)


counts5_numeric <- counts5[, -(1:6)]

lib_sizes5 <- colSums(counts5_numeric)
counts5_norm <- t( t(counts5_numeric) / lib_sizes5 * 1e6 )


condition5 <- ifelse(grepl("Young", colnames(counts5_norm)), "Young",
                     ifelse(grepl("Mid", colnames(counts5_norm)), "Mid",
                            "Old"))

young_counts5 <- rowMeans(counts5_norm[, condition5=="Young", drop=FALSE])
mid_counts5   <- rowMeans(counts5_norm[, condition5=="Mid", drop=FALSE])
old_counts5   <- rowMeans(counts5_norm[, condition5=="Old", drop=FALSE])

logFC_Y_vs_M5 <- log2((young_counts5 + 1) / (mid_counts5 + 1))
logFC_Y_vs_O5 <- log2((young_counts5 + 1) / (old_counts5 + 1))
logFC_M_vs_O5 <- log2((mid_counts5 + 1) / (old_counts5 + 1))


exon_table5 <- data.frame(
  exon = counts5$Geneid,
  Chr = counts5$Chr,
  Start = counts5$Start,
  End = counts5$End,
  Young = young_counts5,
  Mid = mid_counts5,
  Old = old_counts5,
  logFC_Y_vs_M = logFC_Y_vs_M5,
  logFC_Y_vs_O = logFC_Y_vs_O5,
  logFC_M_vs_O = logFC_M_vs_O5)

exon_table5$max_logFC5 <- apply(
  exon_table5[, c("logFC_Y_vs_M","logFC_Y_vs_O","logFC_M_vs_O")],
  1,
  function(x) max(abs(x)))

strong_exons5 <- exon_table5[
  exon_table5$max_logFC5 > 1 &
    (exon_table5$Young + exon_table5$Mid + exon_table5$Old) > 10,]

strong_exons_sorted5 <- strong_exons5[
  order(strong_exons5$max_logFC5, decreasing=TRUE),]

strong_exons_sorted5$main_comparison5 <- apply(
  strong_exons_sorted5[, c("logFC_Y_vs_M","logFC_Y_vs_O","logFC_M_vs_O")],
  1,
  function(x) {
    c("Y_vs_M","Y_vs_O","M_vs_O")[which.max(abs(x))]
  })

strong_exons_sorted5$direction5 <- ifelse(
  strong_exons_sorted5$main_comparison5 == "Y_vs_O" & strong_exons_sorted5$logFC_Y_vs_O > 0,
  "Higher in Young",
  ifelse(
    strong_exons_sorted5$main_comparison5 == "Y_vs_O",
    "Higher in Old",
    "Other"))

write.table(
  strong_exons_sorted5,
  "strong_exon_usage_region5_age.txt",
  sep="\t",
  row.names=FALSE,
  quote=FALSE)

strong_exons5[, c("Chr", "Start", "End", "max_logFC5")]

target5 <- exon_table5[
  exon_table5$Chr == 5 &
    exon_table5$Start >= 184846546 &
    exon_table5$End <= 184846945,]

target5[, c("exon", "Start", "End", "Young", "Mid", "Old", "max_logFC5")]

target_strong5 <- strong_exons_sorted5[
  strong_exons_sorted5$Chr == 5 &
    strong_exons_sorted5$Start >= 184846546 &
    strong_exons_sorted5$End <= 184846945,]

target_strong5[, c("exon", "Start", "End", "max_logFC5", "main_comparison5")]

#exon quantification for ref7_115700985_115701547
counts7 <- read.table("counts_region7_age.txt",
                      header=TRUE,
                      comment.char="#",
                      stringsAsFactors=FALSE)

counts7_numeric <- counts7[, -(1:6)]

lib_sizes7 <- colSums(counts7_numeric)
counts7_norm <- t( t(counts7_numeric) / lib_sizes7 * 1e6 )

condition7 <- ifelse(grepl("Young", colnames(counts7_norm)), "Young",
                     ifelse(grepl("Mid", colnames(counts7_norm)), "Mid",
                            "Old"))

young_counts7 <- rowMeans(counts7_norm[, condition7=="Young", drop=FALSE])
mid_counts7   <- rowMeans(counts7_norm[, condition7=="Mid", drop=FALSE])
old_counts7   <- rowMeans(counts7_norm[, condition7=="Old", drop=FALSE])

logFC_Y_vs_M7 <- log2((young_counts7 + 1) / (mid_counts7 + 1))
logFC_Y_vs_O7 <- log2((young_counts7 + 1) / (old_counts7 + 1))
logFC_M_vs_O7 <- log2((mid_counts7 + 1) / (old_counts7 + 1))

exon_table7 <- data.frame(
  exon = counts7$Geneid,
  Chr = counts7$Chr,
  Start = counts7$Start,
  End = counts7$End,
  Young = young_counts7,
  Mid = mid_counts7,
  Old = old_counts7,
  logFC_Y_vs_M = logFC_Y_vs_M7,
  logFC_Y_vs_O = logFC_Y_vs_O7,
  logFC_M_vs_O = logFC_M_vs_O7)

exon_table7$max_logFC7 <- apply(
  exon_table7[, c("logFC_Y_vs_M","logFC_Y_vs_O","logFC_M_vs_O")],
  1,
  function(x) max(abs(x)))

strong_exons7 <- exon_table7[
  exon_table7$max_logFC7 > 1 &
    (exon_table7$Young + exon_table7$Mid + exon_table7$Old) > 10,]

strong_exons_sorted7 <- strong_exons7[
  order(strong_exons7$max_logFC7, decreasing=TRUE),]

strong_exons_sorted7$main_comparison7 <- apply(
  strong_exons_sorted7[, c("logFC_Y_vs_M","logFC_Y_vs_O","logFC_M_vs_O")],
  1,
  function(x) {
    c("Y_vs_M","Y_vs_O","M_vs_O")[which.max(abs(x))]
  })

strong_exons_sorted7$direction7 <- ifelse(
  strong_exons_sorted7$main_comparison7 == "Y_vs_O" & strong_exons_sorted7$logFC_Y_vs_O > 0,
  "Higher in Young",
  ifelse(
    strong_exons_sorted7$main_comparison7 == "Y_vs_O",
    "Higher in Old",
    "Other"))

write.table(
  strong_exons_sorted7,
  "strong_exon_usage_region7_age.txt",
  sep="\t",
  row.names=FALSE,
  quote=FALSE)

strong_exons7[, c("Chr", "Start", "End", "max_logFC7")]

target7 <- exon_table7[
  exon_table7$Chr == 7 &
    exon_table7$Start >= 115700985 &
    exon_table7$End <= 115701547,]

target7[, c("exon", "Start", "End", "Young", "Mid", "Old", "max_logFC7")]

target_strong7 <- strong_exons_sorted7[
  strong_exons_sorted7$Chr == 7 &
    strong_exons_sorted7$Start >= 115700985 &
    strong_exons_sorted7$End <= 115701547,]

target_strong7[, c("exon", "Start", "End", "max_logFC7", "main_comparison7")]

#exon quantification for alt9_150966134_150966421
counts9 <- read.table("counts_region9_age.txt",
                      header=TRUE,
                      comment.char="#",
                      stringsAsFactors=FALSE)


counts9_numeric <- counts9[, -(1:6)]

lib_sizes9 <- colSums(counts9_numeric)
counts9_norm <- t( t(counts9_numeric) / lib_sizes9 * 1e6 )

condition9 <- ifelse(grepl("Young", colnames(counts9_norm)), "Young",
                     ifelse(grepl("Mid", colnames(counts9_norm)), "Mid",
                            "Old"))

young_counts9 <- rowMeans(counts9_norm[, condition9=="Young", drop=FALSE])
mid_counts9   <- rowMeans(counts9_norm[, condition9=="Mid", drop=FALSE])
old_counts9   <- rowMeans(counts9_norm[, condition9=="Old", drop=FALSE])

logFC_Y_vs_M9 <- log2((young_counts9 + 1) / (mid_counts9 + 1))
logFC_Y_vs_O9 <- log2((young_counts9 + 1) / (old_counts9 + 1))
logFC_M_vs_O9 <- log2((mid_counts9 + 1) / (old_counts9 + 1))

exon_table9 <- data.frame(
  exon = counts9$Geneid,
  Chr = counts9$Chr,
  Start = counts9$Start,
  End = counts9$End,
  Young = young_counts9,
  Mid = mid_counts9,
  Old = old_counts9,
  logFC_Y_vs_M = logFC_Y_vs_M9,
  logFC_Y_vs_O = logFC_Y_vs_O9,
  logFC_M_vs_O = logFC_M_vs_O9)

exon_table9$max_logFC9 <- apply(
  exon_table9[, c("logFC_Y_vs_M","logFC_Y_vs_O","logFC_M_vs_O")],
  1,
  function(x) max(abs(x)))

strong_exons9 <- exon_table9[
  exon_table9$max_logFC9 > 1 &
    (exon_table9$Young + exon_table9$Mid + exon_table9$Old) > 10,]

strong_exons_sorted9 <- strong_exons9[
  order(strong_exons9$max_logFC9, decreasing=TRUE),]

strong_exons_sorted9$main_comparison9 <- apply(
  strong_exons_sorted9[, c("logFC_Y_vs_M","logFC_Y_vs_O","logFC_M_vs_O")],
  1,
  function(x) {
    c("Y_vs_M","Y_vs_O","M_vs_O")[which.max(abs(x))]
  })

strong_exons_sorted9$direction9 <- ifelse(
  strong_exons_sorted9$main_comparison9 == "Y_vs_O" & strong_exons_sorted9$logFC_Y_vs_O > 0,
  "Higher in Young",
  ifelse(
    strong_exons_sorted9$main_comparison9 == "Y_vs_O",
    "Higher in Old",
    "Other"))

write.table(
  strong_exons_sorted9,
  "strong_exon_usage_region9_age.txt",
  sep="\t",
  row.names=FALSE,
  quote=FALSE)

strong_exons9[, c("Chr", "Start", "End", "max_logFC9")]

target9 <- exon_table9[
  exon_table9$Chr == 9 &
    exon_table9$Start >= 150966134 &
    exon_table9$End <= 150966421,]

target9[, c("exon", "Start", "End", "Young", "Mid", "Old", "max_logFC9")]

target_strong9 <- strong_exons_sorted9[
  strong_exons_sorted9$Chr == 9 &
    strong_exons_sorted9$Start >= 150966134 &
    strong_exons_sorted9$End <= 150966421,]

target_strong9[, c("exon", "Start", "End", "max_logFC9", "main_comparison9")]

#exon quantification for alt10_94943152_94971861
counts10 <- read.table("counts_region10_age.txt",
                       header=TRUE,
                       comment.char="#",
                       stringsAsFactors=FALSE)


counts10_numeric <- counts10[, -(1:6)]

lib_sizes10 <- colSums(counts10_numeric)
counts10_norm <- t( t(counts10_numeric) / lib_sizes10 * 1e6 )

condition10 <- ifelse(grepl("Young", colnames(counts10_norm)), "Young",
                      ifelse(grepl("Mid", colnames(counts10_norm)), "Mid",
                             "Old"))

young_counts10 <- rowMeans(counts10_norm[, condition10=="Young", drop=FALSE])
mid_counts10   <- rowMeans(counts10_norm[, condition10=="Mid", drop=FALSE])
old_counts10   <- rowMeans(counts10_norm[, condition10=="Old", drop=FALSE])

logFC_Y_vs_M10 <- log2((young_counts10 + 1) / (mid_counts10 + 1))
logFC_Y_vs_O10 <- log2((young_counts10 + 1) / (old_counts10 + 1))
logFC_M_vs_O10 <- log2((mid_counts10 + 1) / (old_counts10 + 1))

exon_table10 <- data.frame(
  exon = counts10$Geneid,
  Chr = counts10$Chr,
  Start = counts10$Start,
  End = counts10$End,
  Young = young_counts10,
  Mid = mid_counts10,
  Old = old_counts10,
  logFC_Y_vs_M = logFC_Y_vs_M10,
  logFC_Y_vs_O = logFC_Y_vs_O10,
  logFC_M_vs_O = logFC_M_vs_O10
)

exon_table10$max_logFC10 <- apply(
  exon_table10[, c("logFC_Y_vs_M","logFC_Y_vs_O","logFC_M_vs_O")],
  1,
  function(x) max(abs(x)))

strong_exons10 <- exon_table10[
  exon_table10$max_logFC10 > 1 &
    (exon_table10$Young + exon_table10$Mid + exon_table10$Old) > 10,]

strong_exons_sorted10 <- strong_exons10[
  order(strong_exons10$max_logFC10, decreasing=TRUE),]

strong_exons_sorted10$main_comparison10 <- apply(
  strong_exons_sorted10[, c("logFC_Y_vs_M","logFC_Y_vs_O","logFC_M_vs_O")],
  1,
  function(x) {
    c("Y_vs_M","Y_vs_O","M_vs_O")[which.max(abs(x))]
  })

strong_exons_sorted10$direction10 <- ifelse(
  strong_exons_sorted10$main_comparison10 == "Y_vs_O" & strong_exons_sorted10$logFC_Y_vs_O > 0,
  "Higher in Young",
  ifelse(
    strong_exons_sorted10$main_comparison10 == "Y_vs_O",
    "Higher in Old",
    "Other"))

write.table(
  strong_exons_sorted10,
  "strong_exon_usage_region10_age.txt",
  sep="\t",
  row.names=FALSE,
  quote=FALSE)
 
strong_exons10[, c("Chr", "Start", "End", "max_logFC10")]

target10 <- exon_table10[
  exon_table10$Chr == 10 &
    exon_table10$Start >= 94943152 &
    exon_table10$End <= 94971861,]

target10[, c("exon", "Start", "End", "Young", "Mid", "Old", "max_logFC10")]

target_strong10 <- strong_exons_sorted10[
  strong_exons_sorted10$Chr == 10 &
    strong_exons_sorted10$Start >= 94943152 &
    strong_exons_sorted10$End <= 94971861,]

target_strong10[, c("exon", "Start", "End", "max_logFC10", "main_comparison10")]



