#Load Libraries
library(edgeR)
library(pheatmap)
#Asthma Heatmap
# CPM normalization
dge <- DGEList(counts = counts)
logCPM <- cpm(dge, log = TRUE, prior.count = 1)
#Create annotation for asthma
annotation_asthma <- data.frame(
  Asthma = coldata$asthma.status
)
rownames(annotation_asthma) <- rownames(coldata)
#Function to plot heatmap
plot_deg_heatmap_asthma <- function(sig_res, title, annotation_cols) {
  
  if (nrow(sig_res) == 0) {
    stop("No significant genes to plot")
  }
# Top 500 most significant features
top_genes <- rownames(sig_res)[order(sig_res$padj)][1:min(500, nrow(sig_res))]
# Extract expression matrix
mat <- logCPM[top_genes, , drop = FALSE]
# Remove features with zero variance
 mat <- mat[apply(mat, 1, var) > 0, , drop = FALSE]
#Row-wise z-score 
mat_scaled <- t(scale(t(mat)))
mat_scaled <- mat_scaled[complete.cases(mat_scaled), ]
#Limit z-scores to [-3, 3]
mat_scaled[mat_scaled > 3] <- 3
mat_scaled[mat_scaled < -3] <- -3
#Match annotation to samples
annotation_cols <- annotation_cols[colnames(mat_scaled), , drop = FALSE]
  annotation_cols$Asthma <- factor(
  annotation_cols$Asthma,
    levels = c("H", "A")
  )
# Order samples
sample_order <- order(annotation_cols$Asthma)
mat_scaled <- mat_scaled[, sample_order]
annotation_cols <- annotation_cols[sample_order, , drop = FALSE]
#Plot heatmap for asthma
  pheatmap(
    mat_scaled,
    annotation_col = annotation_cols,
    show_rownames = FALSE,
    show_colnames = FALSE,
    cluster_cols = FALSE,
    clustering_distance_rows = "correlation",
    clustering_method = "complete",
    main = title,
    color = colorRampPalette(c(
      "#4575B4",
      "#91BFDB",
      "#FFFFFF",
      "#FFFFBF",
      "#FDAE61",
      "#D73027"
    ))(100),
    breaks = seq(-3, 3, length.out = 101)
  )
}
# Plot
plot_deg_heatmap_asthma(
  sig_res = res_asthma_fdr,
  title = "Asthma DEGs (FDR < 0.05)",
  annotation_cols = annotation_asthma
)

#Smoking Heatmap
# Combine significant smoking features
sig_res_smoking <- rbind(
  as.data.frame(res_current_vs_non_fdr),
  as.data.frame(res_ex_vs_non_fdr))
# Remove duplicated features
sig_res_smoking <- sig_res_smoking[
  !duplicated(rownames(sig_res_smoking)),]
# Create annotation for smoking
annotation_smoking <- data.frame(
  Smoking = factor(
    coldata$smoking.status,
    levels = c("Ex.smoker", "Non.smoker", "Current.smoker")
  )
)
rownames(annotation_smoking) <- rownames(coldata)
# Colors for smoking groups
ann_colors <- list(
  Smoking = c(
    "Ex.smoker"      = "#2ECC71",
    "Non.smoker"     = "#F1948A",
    "Current.smoker" = "#5DADE2"
  )
)

# Function to plot smoking heatmap
plot_deg_heatmap_smoking <- function(sig_res, title, annotation_cols) {
  
  if (nrow(sig_res) == 0) {
    stop("No significant genes to plot")
  }
#Top 500 most significant features
top_genes <- rownames(sig_res)[order(sig_res$padj)][1:min(500, nrow(sig_res))]
#Extract expression matrix
mat <- logCPM[top_genes, , drop = FALSE]
#Remove genes with zero variance
mat <- mat[apply(mat, 1, var) > 0, , drop = FALSE]
#Row-wise z-score
mat_scaled <- t(scale(t(mat)))
mat_scaled <- mat_scaled[complete.cases(mat_scaled), ]
#Limit z-scores to [-3, 3]
mat_scaled[mat_scaled > 3] <- 3
mat_scaled[mat_scaled < -3] <- -3
#Match annotation to samples
annotation_cols <- annotation_cols[colnames(mat_scaled), , drop = FALSE]
#Order samples by smoking status
sample_order <- order(annotation_cols$Smoking)
mat_scaled <- mat_scaled[, sample_order]
annotation_cols <- annotation_cols[sample_order, , drop = FALSE]
# Add gaps between smoking groups
group_sizes <- table(annotation_cols$Smoking)
gaps <- cumsum(group_sizes)[-length(group_sizes)]
# Plot heatmap
  pheatmap(
    mat_scaled,
    annotation_col = annotation_cols,
    annotation_colors = ann_colors,
    gaps_col = gaps,
    show_rownames = FALSE,
    show_colnames = FALSE,
    cluster_cols = FALSE,
    clustering_distance_rows = "correlation",
    clustering_method = "complete",
    main = title,
    color = colorRampPalette(c(
      "#4575B4",
      "#91BFDB",
      "#FFFFFF",
      "#FFFFBF",
      "#FDAE61",
      "#D73027"
    ))(100),
    breaks = seq(-3, 3, length.out = 101)
  )
}
# Plot
plot_deg_heatmap_smoking(
  sig_res = sig_res_smoking,
  title = "Smoking DEGs (Current + Ex vs Non, FDR < 0.05)",
  annotation_cols = annotation_smoking
)
#Age heatmap
#Create annotation for age
annotation_age <- data.frame(
  Age = coldata$age
)
rownames(annotation_age) <- rownames(coldata)
#Function to plot age heatmap
plot_deg_heatmap_age <- function(sig_res, title, annotation_cols) {
  
  if (nrow(sig_res) == 0) {
    stop("No significant genes to plot")
  }
#Top 500 most significant features
top_genes <- rownames(sig_res)[order(sig_res$padj)][1:min(500, nrow(sig_res))]
#Extract expression matrix
mat <- logCPM[top_genes, , drop = FALSE]
#Remove genes with zero variance
mat <- mat[apply(mat, 1, var) > 0, , drop = FALSE]
#Row-wise z-score
mat_scaled <- t(scale(t(mat)))
mat_scaled <- mat_scaled[complete.cases(mat_scaled), ]
#Limit z-scores to [-3, 3]
mat_scaled[mat_scaled > 3] <- 3
mat_scaled[mat_scaled < -3] <- -3
#Match annotation to samples
annotation_cols <- annotation_cols[colnames(mat_scaled), , drop = FALSE]
#Order samples by age
sample_order <- order(annotation_cols$Age)
mat_scaled <- mat_scaled[, sample_order]
annotation_cols <- annotation_cols[sample_order, , drop = FALSE]
#Plot heatmap
  pheatmap(
    mat_scaled,
    annotation_col = annotation_cols,
    show_rownames = FALSE,
    show_colnames = FALSE,
    cluster_cols = FALSE,
    clustering_distance_rows = "correlation",
    clustering_method = "complete",
    main = title,
    color = colorRampPalette(c(
      "#4575B4",  # blue
      "#91BFDB",  # light blue
      "#FFFFFF",  # white
      "#FFFFBF",  # yellow
      "#FDAE61",  # orange
      "#D73027"   # red
    ))(100),
    breaks = seq(-3, 3, length.out = 101)
  )
  
}
# Plot heatmap
plot_deg_heatmap_age(
  sig_res = res_age_fdr,
  title = "Age-associated DEGs (FDR < 0.05)",
  annotation_cols = annotation_age
)