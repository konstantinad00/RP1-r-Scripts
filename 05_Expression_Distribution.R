#Load Libraries
library(edgeR)
library(reshape2)
library(ggplot2)
#Asthma Status
#CPM-normalization
dge <- DGEList(counts = counts)
logCPM <- cpm(dge, log = TRUE, prior.count = 1)
# Convert DESeq2 results to data frame
de <- as.data.frame(res_asthma_fdr)
#Top 5 significant features
top5 <- de[order(de$padj), ][1:5, ]
regions_top5 <- rownames(top5)
#Extract expression values
expr_top5 <- logCPM[regions_top5, ]
#Asthma annotation
coldata$condition <- factor(
  coldata$asthma.status,
  levels = c("H", "A"),
  labels = c("Healthy", "Asthma")
)
#Covert to long format
df_long <- melt(expr_top5)
df_long$condition <- coldata[df_long$Var2, "condition"]
#Plot
ggplot(df_long, aes(x = condition, y = value, fill = condition)) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.6
  ) +
  geom_jitter(
    aes(color = condition),
    width = 0.15,
    size = 1.8,
    alpha = 0.8
  ) +
  facet_wrap(~ Var1, scales = "free_y") +
  theme_classic() +
  scale_fill_manual(
    values = c(
      "Healthy" = "#2C7BB6",  
      "Asthma"  = "#D7191C" 
    )
  ) +
  scale_color_manual(
    values = c(
      "Healthy" = "#2C7BB6",  
      "Asthma"  = "#D7191C"   
    )
  ) +
  labs(
    title = "Top 5 asthma-associated regions: expression distribution",
    x = "Asthma status",
    y = "log2 CPM"
  )

#Age
#CPM normalization
# Convert DESeq2 results to data frame
de_age <- as.data.frame(res_age_fdr)
#Top 5 significant features
top5_age <- de_age[order(de_age$padj), ][1:5, ]
regions_top5_age <- rownames(top5_age)
#Extract expression values
expr_top5_age <- logCPM[regions_top5_age, ]
#Classify samples into younger and older based on the median 
coldata$age_group <- cut(
  coldata$age,
  breaks = quantile(coldata$age, probs = c(0, 0.5, 1)),
  labels = c("Younger", "Older"),
  include.lowest = TRUE
)
#Convert to long format
df_long_age <- melt(expr_top5_age)
df_long_age$age_group <- coldata[df_long_age$Var2, "age_group"]
#Plot
ggplot(df_long_age, aes(x = age_group, y = value, fill = age_group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(
    aes(color = age_group),
    width = 0.15,
    size = 1.8,
    alpha = 0.8
  ) +
  facet_wrap(~ Var1, scales = "free_y") +
  theme_classic() +
  scale_fill_manual(
    values = c("Younger" = "#00A087", "Older" = "#3C5488")
  ) +
  scale_color_manual(
    values = c("Younger" = "#00A087", "Older" = "#3C5488")
  ) +
  labs(
    title = "Top 5 age-associated regions: expression distribution",
    x = "Age group",
    y = "log2 CPM"
  )
