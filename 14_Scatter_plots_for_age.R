#Load Library
library(edgeR)
#ref4_71508851_71521564 without linear with zero values
# Region of interest
age_region4_id <- "ref4_71508851_71521564"
# Create DGE object
dge4 <- DGEList(counts = counts)
# CPM normalization
cpm_counts4 <- cpm(dge4)
# Extract region expression
region_expr4 <- cpm_counts4[age_region4_id, ]
# Build dataframe
plot_df4 <- data.frame(
  sample.id = names(region_expr4),
  CPM = as.numeric(region_expr4),
  age = coldata[names(region_expr4), "age"]
)
# Log transform
plot_df4$logCPM <- log2(plot_df4$CPM + 1)
# Scatter plot
plot(plot_df4$age,
     plot_df4$logCPM,
     pch = 16,
     col = "darkblue",
     xlab = "Age",
     ylab = "log2(CPM + 1)",
     main = age_region4_id)

#ref4_71508851_71521564 with linear without zero values
  age_region4_id <- "ref4_71508851_71521564"
dge4 <- DGEList(counts = counts)
cpm_counts4 <- cpm(dge4)
region_expr4 <- cpm_counts4[age_region4_id, ]
plot_df4 <- data.frame(
  sample.id = names(region_expr4),
  CPM = as.numeric(region_expr4),
  age = coldata[names(region_expr4), "age"]
)
plot_df4$logCPM <- log2(plot_df4$CPM + 1)
plot_df4_nz <- subset(plot_df4, CPM > 0)
fit4 <- lm(logCPM ~ age, data = plot_df4_nz)

plot(plot_df4_nz$age,
     plot_df4_nz$logCPM,
     pch = 16,
     col = "darkblue",
     xlab = "Age",
     ylab = "log2(CPM + 1)",
     main = paste(age_region4_id, "(non-zero CPM)"))

x_vals <- seq(min(plot_df4_nz$age),
              max(plot_df4_nz$age),
              length.out = 100)

y_vals <- predict(fit4,
                  newdata = data.frame(age = x_vals))

lines(x_vals,
      y_vals,
      col = "red",
      lwd = 2)
## Model summary
summary(fit4)
# Pearson correlation
cor.test(
  plot_df4_nz$age,
  plot_df4_nz$logCPM
)
#alt5_184846546_184846945 with zero values
age_region5_id <- "alt5_184846546_184846945"

dge5 <- DGEList(counts = counts)

cpm_counts5 <- cpm(dge5)

region_expr5 <- cpm_counts5[age_region5_id, ]

plot_df5 <- data.frame(
  sample.id = names(region_expr5),
  CPM = as.numeric(region_expr5),
  age = coldata[names(region_expr5), "age"]
)

plot_df5$logCPM <- log2(plot_df5$CPM + 1)

plot(plot_df5$age,
     plot_df5$logCPM,
     pch = 16,
     col = "darkblue",
     xlab = "Age",
     ylab = "log2(CPM + 1)",
     main = age_region5_id)

#alt5_184846546_184846945 without zero values
#Region of interest
age_region5_id <- "alt5_184846546_184846945"

dge5 <- DGEList(counts = counts)

cpm_counts5 <- cpm(dge5)

region_expr5 <- cpm_counts5[age_region5_id, ]

plot_df5 <- data.frame(
  sample.id = names(region_expr5),
  CPM = as.numeric(region_expr5),
  age = coldata[names(region_expr5), "age"]
)

plot_df5$logCPM <- log2(plot_df5$CPM + 1)

plot_df5_nz <- subset(plot_df5, CPM > 0)

fit5 <- lm(logCPM ~ age, data = plot_df5_nz)

plot(plot_df5_nz$age,
     plot_df5_nz$logCPM,
     pch = 16,
     col = "darkblue",
     xlab = "Age",
     ylab = "log2(CPM + 1)",
     main = paste(age_region5_id, "(non-zero CPM)"))

x_vals5 <- seq(min(plot_df5_nz$age),
               max(plot_df5_nz$age),
               length.out = 100)

y_vals5 <- predict(fit5,
                   newdata = data.frame(age = x_vals5))

lines(x_vals5,
      y_vals5,
      col = "red",
      lwd = 2)
# Model summary
summary(fit5)

# Pearson correlation
cor.test(
  plot_df5_nz$age,
  plot_df5_nz$logCPM
)
#ref7_115700985_115701547 with zero values 
age_region7_id <- "ref7_115700985_115701547"

dge7 <- DGEList(counts = counts)

cpm_counts7 <- cpm(dge7)

region_expr7 <- cpm_counts7[age_region7_id, ]

plot_df7 <- data.frame(
  sample.id = names(region_expr7),
  CPM = as.numeric(region_expr7),
  age = coldata[names(region_expr7), "age"]
)

plot_df7$logCPM <- log2(plot_df7$CPM + 1)

plot(plot_df7$age,
     plot_df7$logCPM,
     pch = 16,
     col = "darkblue",
     xlab = "Age",
     ylab = "log2(CPM + 1)",
     main = age_region7_id)

##ref7_115700985_115701547 without zero values 
age_region7_id <- "ref7_115700985_115701547"

dge7 <- DGEList(counts = counts)

cpm_counts7 <- cpm(dge7)

region_expr7 <- cpm_counts7[age_region7_id, ]

plot_df7 <- data.frame(
  sample.id = names(region_expr7),
  CPM = as.numeric(region_expr7),
  age = coldata[names(region_expr7), "age"]
)

plot_df7$logCPM <- log2(plot_df7$CPM + 1)

plot_df7_nz <- subset(plot_df7, CPM > 0)

fit7 <- lm(logCPM ~ age, data = plot_df7_nz)

plot(plot_df7_nz$age,
     plot_df7_nz$logCPM,
     pch = 16,
     col = "darkblue",
     xlab = "Age",
     ylab = "log2(CPM + 1)",
     main = paste(age_region7_id, "(non-zero CPM)"))

x_vals7 <- seq(min(plot_df7_nz$age),
               max(plot_df7_nz$age),
               length.out = 100)

y_vals7 <- predict(fit7,
                   newdata = data.frame(age = x_vals7))
lines(x_vals7,
      y_vals7,
      col = "red",
      lwd = 2)

# Linear regression summary
summary(fit7)

# Pearson correlation
cor.test(
  plot_df7_nz$age,
  plot_df7_nz$logCPM
)
#alt9_150966134_150966421 with zero vlues
age_region9_id <- "alt9_150966134_150966421"

dge9 <- DGEList(counts = counts)

cpm_counts9 <- cpm(dge9)

region_expr9 <- cpm_counts9[age_region9_id, ]

plot_df9 <- data.frame(
  sample.id = names(region_expr9),
  CPM = as.numeric(region_expr9),
  age = coldata[names(region_expr9), "age"]
)

plot_df9$logCPM <- log2(plot_df9$CPM + 1)

plot(plot_df9$age,
     plot_df9$logCPM,
     pch = 16,
     col = "darkblue",
     xlab = "Age",
     ylab = "log2(CPM + 1)",
     main = age_region9_id)
#alt9_150966134_150966421 without zero vlues
age_region9_id <- "alt9_150966134_150966421"

dge9 <- DGEList(counts = counts)

cpm_counts9 <- cpm(dge9)

region_expr9 <- cpm_counts9[age_region9_id, ]

plot_df9 <- data.frame(
  sample.id = names(region_expr9),
  CPM = as.numeric(region_expr9),
  age = coldata[names(region_expr9), "age"]
)

plot_df9$logCPM <- log2(plot_df9$CPM + 1)

plot_df9_nz <- subset(plot_df9, CPM > 0)

fit9 <- lm(logCPM ~ age, data = plot_df9_nz)

plot(plot_df9_nz$age,
     plot_df9_nz$logCPM,
     pch = 16,
     col = "darkblue",
     xlab = "Age",
     ylab = "log2(CPM + 1)",
     main = paste(age_region9_id, "(non-zero CPM)"))

x_vals9 <- seq(min(plot_df9_nz$age),
               max(plot_df9_nz$age),
               length.out = 100)

y_vals9 <- predict(fit9,
                   newdata = data.frame(age = x_vals9))

lines(x_vals9,
      y_vals9,
      col = "red",
      lwd = 2)
# Linear regression summary
summary(fit9)

# Pearson correlation
cor.test(
  plot_df9_nz$age,
  plot_df9_nz$logCPM
)
#alt10_94943152_94971861 with zero values 
age_region10_id <- "alt10_94943152_94971861"

dge10 <- DGEList(counts = counts)

cpm_counts10 <- cpm(dge10)

region_expr10 <- cpm_counts10[age_region10_id, ]

plot_df10 <- data.frame(
  sample.id = names(region_expr10),
  CPM = as.numeric(region_expr10),
  age = coldata[names(region_expr10), "age"]
)

plot_df10$logCPM <- log2(plot_df10$CPM + 1)

plot(
  plot_df10$age,
  plot_df10$logCPM,
  pch = 16,
  col = "darkblue",
  xlab = "Age",
  ylab = "log2(CPM + 1)",
  main = age_region10_id
)
#alt10_94943152_94971861 without zero values  
age_region10_id <- "alt10_94943152_94971861"

dge10 <- DGEList(counts = counts)

cpm_counts10 <- cpm(dge10)

region_expr10 <- cpm_counts10[age_region10_id, ]

plot_df10 <- data.frame(
  sample.id = names(region_expr10),
  CPM = as.numeric(region_expr10),
  age = coldata[names(region_expr10), "age"]
)

plot_df10$logCPM <- log2(plot_df10$CPM + 1)

plot_df10_nz <- subset(plot_df10, CPM > 0)

fit10 <- lm(logCPM ~ age, data = plot_df10_nz)

plot(plot_df10_nz$age,
     plot_df10_nz$logCPM,
     pch = 16,
     col = "darkblue",
     xlab = "Age",
     ylab = "log2(CPM + 1)",
     main = paste(age_region10_id, "(non-zero CPM)"))

x_vals10 <- seq(min(plot_df10_nz$age),
                max(plot_df10_nz$age),
                length.out = 100)

y_vals10 <- predict(fit10,
                    newdata = data.frame(age = x_vals10))

lines(x_vals10,
      y_vals10,
      col = "red",
      lwd = 2)

# Linear regression summary
summary(fit10)
# Pearson correlation
cor.test(
  plot_df10_nz$age,
  plot_df10_nz$logCPM
)
