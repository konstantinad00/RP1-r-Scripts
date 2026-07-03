#Load Libraries
library(edgeR)
library(dplyr)
library(reshape2)
library(ggplot2)
#Create DGElist
dge <- DGEList(counts = counts)
#Filter lowly expressed regions
keep <- filterByExpr(dge, group = coldata$asthma.status)
dge <- dge[keep, , keep.lib.sizes = FALSE]
# TMM normalization
dge <- calcNormFactors(dge)
#log2CPM
cpm_mat <- cpm(
  dge,
  log = TRUE,
  prior.count = 1
)
#Sample annotation
coldata$condition <- factor(
  coldata$asthma.status,
  levels = c("H", "A"),
  labels = c("Healthy", "Asthma")
)
#Read alternative regions for asthma status 
alt_df <- read.csv(
  "alt_asthma_regions_with_gene_names.csv",
  stringsAsFactors = FALSE
)
alt_region_ids <- alt_df$alt_region_id

alt_regions_present <- intersect(
  alt_region_ids,
  rownames(cpm_mat)
)
#Expression matrix
expr_alt <- cpm_mat[alt_regions_present, ]
#Mean expression in each group
mean_expr <- data.frame(
  region = rownames(expr_alt),
  mean_healthy = rowMeans(expr_alt[, coldata$condition == "Healthy", drop = FALSE]),
  mean_asthma  = rowMeans(expr_alt[, coldata$condition == "Asthma",  drop = FALSE]))
#Expression difference
mean_expr$delta <- mean_expr$mean_asthma - mean_expr$mean_healthy
#Direction of change
mean_expr$direction <- ifelse(
  mean_expr$delta > 0,
  "Up in Asthma",
  "Down in Asthma")

#Select the 5 regions with the largest absolute differences
top5_alt <- mean_expr %>%
  arrange(desc(abs(delta))) %>%
  slice(1:5) %>%
  pull(region)
#Convert expression matrix to long format
df_long <- melt(expr_alt)
df_long$condition <- coldata[df_long$Var2, "condition"]
# Keep only the top 5 regions
df_top5 <- df_long[df_long$Var1 %in% top5_alt, ]
# Remove the "alt_" prefix
df_top5$Var1 <- as.character(df_top5$Var1)
df_top5$Var1 <- gsub("alt", "", df_top5$Var1)
#Plot
ggplot(df_top5, aes(x = condition, y = value)) +
  geom_boxplot(
    aes(fill = condition),
    outlier.shape = NA,
    alpha = 0.6
  ) +
  geom_jitter(
    aes(color = condition),
    width = 0.15,
    size = 1.5,
    alpha = 0.7
  ) +
  facet_wrap(~Var1, scales = "free_y", ncol = 5) +
  theme_classic() +
  theme(
    strip.text = element_text(size = 5)
  ) +
  scale_fill_manual(
    values = c("Healthy" = "#2C7BB6", "Asthma" = "#D7191C")
  ) +
  scale_color_manual(
    values = c("Healthy" = "#2C7BB6", "Asthma" = "#D7191C")
  ) +
  labs(
    title = "Top 5 ALT regions with the largest absolute expression differences (logCPM)",
    x = "Asthma status",
    y = "log2 CPM"
  )

# Read pangenome regions for asthma
pan_df <- read.csv(
  "asthma_pan_regions_to_ref_genes_with_symbols.csv",
  stringsAsFactors = FALSE)

pan_region_ids <- pan_df$pan_region_id

pan_regions_present <- intersect(
  pan_region_ids,
  rownames(logCPM)
)

expr_pan <- logCPM[pan_regions_present, ]

mean_expr_pan <- data.frame(
  region = rownames(expr_pan),
  mean_healthy = rowMeans(expr_pan[, coldata$condition == "Healthy", drop = FALSE]),
  mean_asthma  = rowMeans(expr_pan[, coldata$condition == "Asthma",  drop = FALSE])
)

mean_expr_pan$delta <- mean_expr_pan$mean_asthma - mean_expr_pan$mean_healthy

mean_expr_pan$direction <- ifelse(
  mean_expr_pan$delta > 0,
  "Up in Asthma",
  "Down in Asthma"
)

top5_pan <- mean_expr_pan %>%
  arrange(desc(abs(delta))) %>%
  slice(1:5) %>%
  pull(region)

df_long_pan <- melt(expr_pan)
df_long_pan$condition <- coldata[df_long_pan$Var2, "condition"]

df_top5_pan <- df_long_pan[df_long_pan$Var1 %in% top5_pan, ]
df_top5_pan$Var1 <- gsub("pan", "", df_top5_pan$Var1)
ggplot(df_top5_pan, aes(x = condition, y = value)) +
  
  geom_boxplot(
    aes(fill = condition),
    outlier.shape = NA,
    alpha = 0.6
  ) +
  
  geom_jitter(
    aes(color = condition),
    width = 0.15,
    size = 1.5,
    alpha = 0.7
  ) +
  
  facet_wrap(~ Var1, scales = "free_y", ncol = 5) +
  theme_classic() +
  theme(
    strip.text = element_text(size = 6)
  ) +
  
  scale_fill_manual(
    values = c("Healthy" = "#2C7BB6", "Asthma" = "#D7191C")
  ) +
  scale_color_manual(
    values = c("Healthy" = "#2C7BB6", "Asthma" = "#D7191C")
  ) +
  
  labs(
    title = "Top 5 PAN regions with the largest absolute expression differences",
    x = "Asthma status",
    y = "log2 CPM"
  )


