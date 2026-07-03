#Load Library
library(ggplot2)
#Load total transcriptomic read counts
df <- read.table("readcounts.txt", header = TRUE, sep = "\t", check.names = FALSE)
#Get gene names as row names
rownames(df) <- df$Gene
df$Gene <- NULL
#Calculate total reads per sample
total_reads <- colSums(df)
total_reads_df <- data.frame(
  Sample = names(total_reads),
  Total_reads = as.numeric(total_reads))
#Save results
write.table(total_reads_df, "total_reads_per_sample.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)

#Load region reads counts for asthma 
region <- read.table("asthma_region_clean.txt", sep="\t",
                     col.names=c("Sample","Region_reads"))
#Merge asthma regional reads with total read counts 
asthma_merged <- merge(region, total_reads_df, by="Sample")

asthma_merged$Condition <- "Asthma"

#Load reagion read counts for healthy 
healthy_region <- read.table("healthy_region_clean.txt",
                             sep="\t",
                             col.names=c("Sample","Region_reads"))
#Merge healthy regionla reads with total read counts
healthy_merged <- merge(healthy_region, total_reads_df, by="Sample")

healthy_merged$Condition <- "Healthy"
#Combine asthma and healthy 
final <- rbind(asthma_merged, healthy_merged)
#Scatter Plot
ggplot(final, aes(x = Total_reads, y = Region_reads, color = Condition)) +
  geom_point(size = 0.5, alpha = 0.7) +   
  geom_smooth(method = "lm", se = TRUE) + 
  theme_minimal() +
  labs(
    title = "chr21 ALT region signal",
    x = "Total transcriptomic reads",
    y = "Region reads"
  )