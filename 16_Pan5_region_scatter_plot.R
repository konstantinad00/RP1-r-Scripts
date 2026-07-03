#Load Libraries
library(edgeR)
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
# Create DGE object
dge <- DGEList(counts = counts)
# CPM normalization 
cpm_counts <- cpm(dge, normalized.lib.sizes = TRUE) 
# Region of interest 
region_id <- "pan5_81987201_81993268"
# Extract CPM values
region_cpm <- cpm_counts[region_id, ]
# Build dataframe
plot_df <- data.frame( sample.id = names(region_cpm), CPM = as.numeric(region_cpm), asthma.status = coldata[names(region_cpm), "asthma.status"] )
# Log transform
plot_df$logCPM <- log2(plot_df$CPM + 1)
# Convert asthma groups to numeric positions
x <- ifelse(plot_df$asthma.status == "H", 1, 2)
# Add jitter
x_jitter <- jitter(x, amount = 0.15)
# Define point colors
point_colors <- ifelse(plot_df$asthma.status == "H",
                       "blue",
                       "red")
# Scatter plot
plot(x_jitter,
     plot_df$logCPM,
     pch = 16,
     col = point_colors,
     xaxt = "n",
     xlab = "Asthma status",
     ylab = "Expression log2 (CPM + 1)",
     main = region_id)

axis(1, at = c(1,2), labels = c("Healthy", "Asthma"))
#Withoout zero values 
plot_df_nonzero <- subset(plot_df, CPM > 0)
plot_df_nonzero$logCPM <- log2(plot_df_nonzero$CPM + 1)
x <- ifelse(plot_df_nonzero$asthma.status == "H", 1, 2)
x_jitter <- jitter(x, amount = 0.15)

point_colors <- ifelse(plot_df_nonzero$asthma.status == "H",
                       "blue", "red")

plot(x_jitter,
     plot_df_nonzero$logCPM,
     pch = 16,
     col = point_colors,
     xaxt = "n",
     xlab = "Asthma status",
     ylab = "Expression log2(CPM + 1)",
     main = paste(region_id, "(CPM > 0)"))

axis(1, at = c(1, 2), labels = c("Healthy", "Asthma"))

legend(x = 2.20,
       y = max(plot_df_nonzero$logCPM),
       legend = c("Healthy", "Asthma"),
       col = c("blue", "red"),
       pch = 16,
       bty = "n")
# Including zeros
tapply(plot_df$CPM, plot_df$asthma.status, median)
# Excluding zeros
tapply(plot_df_nonzero$CPM, plot_df_nonzero$asthma.status, median)

stopifnot(region_id %in% rownames(cpm_counts))
