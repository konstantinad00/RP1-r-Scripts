#Load the libraries
library(DESeq2)
library(ggplot2)
library(viridis)
#Variance stabilizing transformation (VST)
vsd <- vst(dds_asthma, blind = TRUE)
vsd_mat <- assay(vsd)
#Select top 500 most variable features
gene_var <- apply(vsd_mat, 1, var)
top500_genes <- names(sort(gene_var, decreasing = TRUE))[1:500]
vsd_top500 <- vsd_mat[top500_genes, ]
#Principal Component Analysis (PCA) 
pca <- prcomp(t(vsd_top500), scale. = TRUE)
#Percentage of variance explained
var_explained <- (pca$sdev^2) / sum(pca$sdev^2) * 100
pc1_var <- round(var_explained[1], 1)
pc2_var <- round(var_explained[2], 1)
#Prepare PCA data frame 
pca_df <- data.frame(
  Sample  = rownames(pca$x),
  PC1     = pca$x[,1],
  PC2     = pca$x[,2],
  asthma  = coldata[rownames(pca$x), "asthma.status"],
  smoking = coldata[rownames(pca$x), "smoking.status"],
  age     = coldata[rownames(pca$x), "age"]
)
##PCA colored by asthma status
#PCI VS PC2
ggplot(pca_df, aes(PC1, PC2, color = asthma)) +
  geom_point(size = 3) +
  theme_bw() +
  scale_color_manual(
    values = c(
      "H" = "#2C7BB6",  # blue = Healthy
      "A" = "#D7191C"   # red  = Asthma
    ),
    labels = c(
      "H" = "Healthy",
      "A" = "Asthma"
    )
  ) +
  labs(
    title = "PCA (Top 500 Variable Genes)",
    subtitle = "Colored by Asthma Status",
    x = paste0("PC1 (", pc1_var, "% variance)"),
    y = paste0("PC2 (", pc2_var, "% variance)"),
    color = "Asthma status"
  )
##PCA colored by smoking status
#PCI VS PC2
ggplot(pca_df, aes(PC1, PC2, color = smoking)) +
  geom_point(size = 3) +
  theme_bw() +
  scale_color_manual(
    values = c(
      "Non.smoker"     = "#2C7BB6",  # blue
      "Ex.smoker"      = "#1A9850",  # green
      "Current.smoker" = "#D7191C"   # red
    )
  ) +
  labs(
    title = "PCA (Top 500 Variable Genes)",
    subtitle = "Colored by Smoking Status",
    x = paste0("PC1 (", pc1_var, "% variance)"),
    y = paste0("PC2 (", pc2_var, "% variance)"),
    color = "Smoking status"
  )
##PCA colored by age
#PCI VS PC2
ggplot(pca_df, aes(PC1, PC2, color = age)) +
  geom_point(size = 3) +
  scale_color_viridis_c() +
  theme_bw() +
  labs(
    title = "PCA (Top 500 Variable Genes)",
    subtitle = "Colored by Age",
    x = paste0("PC1 (", pc1_var, "% variance)"),
    y = paste0("PC2 (", pc2_var, "% variance)")
  )
