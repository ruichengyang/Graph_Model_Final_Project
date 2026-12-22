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