#Load library 
library(DESeq2)
#Read count matrix and sample metadata
counts  <- read.table("readcounts.txt",
                      header = TRUE,
                      row.names = 1,
                      check.names = FALSE)

coldata <- read.csv("samplesheet.csv", stringsAsFactors = FALSE)
#Remove _R from column names in the counts file
colnames(counts) <- sub("_R$", "", colnames(counts))
#Use sample IDs as metadata rows names
rownames(coldata) <- coldata$original_id
#Keep only samples passed QC 
coldata <- subset(coldata, QC_check == "YES")
#Match data between two files
common.samples <- intersect(colnames(counts), rownames(coldata))
counts  <- counts[, common.samples]
coldata <- coldata[common.samples, ]
#Verify identical sample order
stopifnot(all(colnames(counts) == rownames(coldata)))
#Setting factors 
coldata$asthma.status <- factor(coldata$asthma.status)
coldata$asthma.status <- relevel(coldata$asthma.status, ref = "H")

coldata$smoking.status <- factor(coldata$smoking.status)
coldata$smoking.status <- relevel(coldata$smoking.status, ref = "Non.smoker")

coldata$age <- as.numeric(coldata$age)
#Differential expression analysis: Asthma status
dds_asthma <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = coldata,
  design    = ~ asthma.status
)

dds_asthma <- DESeq(dds_asthma)
#Display avaliable model coefficients
resultsNames(dds_asthma)
#Extract results
res_asthma <- results(dds_asthma,
                      name = "asthma.status_A_vs_H")
#Remove features with NA adjusted p-values
res_asthma <- res_asthma[!is.na(res_asthma$padj), ]
#Significant features (FDR < 0.05)
res_asthma_fdr <- res_asthma[res_asthma$padj < 0.05, ]

#Differential expression analysis: Smoking status
  dds_smoking <- DESeqDataSetFromMatrix(
    countData = counts,
    colData   = coldata,
    design    = ~ smoking.status
  )

dds_smoking <- DESeq(dds_smoking)
#Display avaliable model coefficients
resultsNames(dds_smoking)
#Current smokers vs Non-smokers
res_current_vs_non <- results(dds_smoking,
                              name = "smoking.status_Current.smoker_vs_Non.smoker")
#Remove features with NA adjudted p-values
res_current_vs_non <- res_current_vs_non[!is.na(res_current_vs_non$padj), ]
#Significant features (FDR < 0.05)
res_current_vs_non_fdr <- res_current_vs_non[
  res_current_vs_non$padj < 0.05, ]
#Ex-smokers vs Non-smokers
res_ex_vs_non <- results(dds_smoking,
                         name = "smoking.status_Ex.smoker_vs_Non.smoker")
#Remove features with NA adjusted p-values
res_ex_vs_non <- res_ex_vs_non[!is.na(res_ex_vs_non$padj), ]
#Significant features (FDR < 0.05)
res_ex_vs_non_fdr <- res_ex_vs_non[
  res_ex_vs_non$padj < 0.05, ]

#Differential expression analysis: Age
  dds_age <- DESeqDataSetFromMatrix(
    countData = counts,
    colData   = coldata,
    design    = ~ age
  )

dds_age <- DESeq(dds_age)
#Display avaliable model coefficients
resultsNames(dds_age)
#Extract age results 
res_age <- results(dds_age)
#Remove features with NA adjusted p-values
res_age <- res_age[!is.na(res_age$padj), ]
#Significant features (FDR < 0.05)
res_age_fdr <- res_age[res_age$padj < 0.05, ]
#save data 
write.csv(as.data.frame(res_asthma),
          "DEG_asthma_all.csv")
write.csv(as.data.frame(res_asthma_fdr),
          "DEG_asthma_FDR05.csv")


write.csv(as.data.frame(res_current_vs_non),
          "Smoking_Current_vs_Non_all.csv")

write.csv(as.data.frame(res_current_vs_non_fdr),
          "Smoking_Current_vs_Non_FDR05.csv")

write.csv(as.data.frame(res_ex_vs_non),
          "Smoking_Ex_vs_Non_all.csv")

write.csv(as.data.frame(res_ex_vs_non_fdr),
          "Smoking_Ex_vs_Non_FDR05.csv")

write.csv(as.data.frame(res_age),
          "DEG_age_all.csv")
write.csv(as.data.frame(res_age_fdr),
          "DEG_age_FDR05.csv")
