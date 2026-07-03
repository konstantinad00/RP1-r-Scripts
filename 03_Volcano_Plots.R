#Load library
library(ggplot2)
#Convert DESeq2 results to data frames
res_asthma_df  <- as.data.frame(res_asthma)
res_current_vs_non_df <- as.data.frame(res_current_vs_non)
res_ex_vs_non_df <- as.data.frame(res_ex_vs_non)
res_age_df <- as.data.frame(res_age)
#Annotate feature by genomic origin
annotate_volcano_df <- function(df) {
df$feature_id <- rownames(df)
  
  df$type <- ifelse(
    grepl("^alt", df$feature_id), "alt",
    ifelse(
      grepl("^ref", df$feature_id), "ref",
      ifelse(
        grepl("^pan", df$feature_id), "pan",
        "other"
      )
    )
  )
  
## FDR-only significance 
df$significant <- "NS"
df$significant[!is.na(df$padj) & df$padj < 0.05] <- "FDR < 0.05"
  
  return(df)
}
ls()
#Annotate all results tables
res_asthma_df  <- annotate_volcano_df(res_asthma_df)
res_current_vs_non_df <- annotate_volcano_df(res_current_vs_non_df)
res_ex_vs_non_df <- annotate_volcano_df(res_ex_vs_non_df)
res_age_df <- annotate_volcano_df(res_age_df)
#Volcano plot Asthma vs Healthy
pdf("Volcano_asthma_sig_by_type.pdf")

ggplot(res_asthma_df, aes(log2FoldChange, -log10(padj))) +
  
  geom_point(
    data = subset(res_asthma_df, significant == "NS"),
    color = "grey80",
    alpha = 0.4
  ) +
  
  geom_point(
    data = subset(res_asthma_df, significant == "FDR < 0.05"),
    aes(color = type),
    alpha = 0.8
  ) +
  
  scale_color_manual(
    values = c(
      alt   = "#E41A1C",
      ref   = "#377EB8",
      pan   = "#4DAF4A",
      other = "grey40"
    )
  ) +
  
  theme_minimal() +
  labs(
    title = "Asthma-associated transcriptomic features",
    subtitle = "Significant features colored by origin (FDR < 0.05)",
    x = "Log2 fold change (Asthma vs Healthy)",
    y = "-log10 adjusted p-value",
    color = "Feature type"
  )
dev.off()
#Volcano plot Current vs Non-smokers
pdf("Volcano_smoking_Current_vs_Non_sig_by_type.pdf")

ggplot(res_current_vs_non_df, aes(log2FoldChange, -log10(padj))) +
  
  geom_point(
    data = subset(res_current_vs_non_df, significant == "NS"),
    color = "grey80",
    alpha = 0.4
  ) +
  
  geom_point(
    data = subset(res_current_vs_non_df, significant == "FDR < 0.05"),
    aes(color = type),
    alpha = 0.8
  ) +
  
  scale_color_manual(
    values = c(
      alt   = "#E41A1C",
      ref   = "#377EB8",
      pan   = "#4DAF4A",
      other = "grey40"
    )
  ) +
  
  theme_minimal() +
  labs(
    title = "Smoking-associated transcriptomic features",
    subtitle = "Current vs Non smokers (FDR < 0.05)",
    x = "Log2 fold change",
    y = "-log10 adjusted p-value",
    color = "Feature type"
  )

dev.off()
#Volcano plot Ex-smokers vs Non-smokers
pdf("Volcano_smoking_Ex_vs_Non_sig_by_type.pdf")

ggplot(res_ex_vs_non_df, aes(log2FoldChange, -log10(padj))) +
  
  geom_point(
    data = subset(res_ex_vs_non_df, significant == "NS"),
    color = "grey80",
    alpha = 0.4
  ) +
  
  geom_point(
    data = subset(res_ex_vs_non_df, significant == "FDR < 0.05"),
    aes(color = type),
    alpha = 0.8
  ) +
  
  scale_color_manual(
    values = c(
      alt   = "#E41A1C",
      ref   = "#377EB8",
      pan   = "#4DAF4A",
      other = "grey40"
    )
  ) +
  
  theme_minimal() +
  labs(
    title = "Smoking-associated transcriptomic features",
    subtitle = "Ex vs Non smokers (FDR < 0.05)",
    x = "Log2 fold change",
    y = "-log10 adjusted p-value",
    color = "Feature type"
  )

dev.off()
#Volcano plot Age
pdf("Volcano_age_sig_by_type.pdf")

ggplot(res_age_df, aes(log2FoldChange, -log10(padj))) +
  
  geom_point(
    data = subset(res_age_df, significant == "NS"),
    color = "grey80",
    alpha = 0.4
  ) +
  
  geom_point(
    data = subset(res_age_df, significant == "FDR < 0.05"),
    aes(color = type),
    alpha = 0.8
  ) +
  
  scale_color_manual(
    values = c(
      alt   = "#E41A1C",
      ref   = "#377EB8",
      pan   = "#4DAF4A",
      other = "grey40"
    )
  ) +
  
  theme_minimal() +
  labs(
    title = "Age-associated transcriptomic features",
    subtitle = "Age effect (FDR < 0.05)",
    x = "Log2 fold change per year of age",
    y = "-log10 adjusted p-value",
    color = "Feature type"
  )
dev.off()
