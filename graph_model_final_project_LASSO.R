library(data.table)
library(matrixStats)
library(glasso)
library(igraph)
library(glmnet)
library(mvtnorm)
library(pROC)
library(ggplot2)
library(pheatmap)
library(AnnotationDbi)
library(hgu133plus2.db)
library(limma)

set.seed(67)

gene_number <- 300
lambda <- 0.8
subnetwork_size <- 150
module_size <- 150
ridge <- 0.1
lambda_logistic <- 0.1
B <- 20




raw_data <- fread("C:/Users/xujin/Downloads/Normalized_expression.txt", 
                  header = TRUE)

raw_data <- raw_data[-1, ]
colnames(raw_data)[1] <- "Probe_ID"

expression_data <- as.matrix(raw_data[, -1])
rownames(expression_data) <- raw_data$Probe_ID
storage.mode(expression_data) <- "double"




metadata_raw <- read.delim("E-MTAB-1425.sdrf.txt", header = TRUE,
  sep = "\t", check.names = FALSE, colClasses = "character")

colnames(metadata_raw)

metadata <- data.frame(
  sample_ID = metadata_raw[["Source Name"]],
  family_ID = metadata_raw[["Comment [FamilyID]"]],
  age = as.numeric(metadata_raw[["Characteristics[age]"]]),
  sex = metadata_raw[["Characteristics[sex]"]],
  disease = metadata_raw[["Characteristics[disease]"]]
)