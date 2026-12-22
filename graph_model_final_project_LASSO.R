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








metadata <- metadata[match(colnames(expression_data), metadata$sample_ID), 
              , drop = FALSE]
rownames(metadata) <- metadata$sample_ID

keep <- metadata$disease %in% c("asthma", "normal")
metadata <- metadata[keep, , drop = FALSE]
expression_data <- expression_data[, keep, drop = FALSE]

metadata$asthma <- as.integer(metadata$disease == "asthma")

Y <- metadata$asthma

expression_data <- expression_data[
  !grepl("^AFFX", rownames(expression_data)) & 
    rowSums(!is.finite(expression_data)) == 0, , drop = FALSE]

valid_probes <- intersect(
  rownames(expression_data),keys(hgu133plus2.db, keytype = "PROBEID"))

expression_data <- expression_data[valid_probes, , drop = FALSE]

gene_symbols <- mapIds(hgu133plus2.db,
  keys = rownames(expression_data), column = "SYMBOL",
  keytype = "PROBEID", multiVals = "asNA")

keep <- !is.na(gene_symbols) & gene_symbols != ""

expression_data <- expression_data[!is.na(gene_symbols) & gene_symbols != "", 
                , drop = FALSE]
gene_symbols <- gene_symbols[!is.na(gene_symbols) & gene_symbols != ""]

gene_expression <- limma::avereps(expression_data, ID = gene_symbols)

gene_expression_data <- t(gene_expression)












data_split <- function(metadata, prop = 0.8) {
  
  family_groups <- split(metadata$asthma, metadata$family_ID)
  
  family_type <- vapply(family_groups,function(z) {
    if (all(z == 1)) {
      return("Asthma_only")
    }
    if (all(z == 0)) {
      return("Control_only")
    }
    return("Mixed")
  }, character(1))
  
  strata <- split(names(family_type), family_type)
  
  selected_groups <- unlist(
    lapply(strata, function(ids) {
      ids[sample.int(length(ids), size = floor(prop * length(ids)))]
    }), use.names = FALSE)
  
  idx <- which(metadata$family_ID %in% selected_groups)
  
  return(idx)
}

set.seed(67)

discovery_idx <- data_split(metadata, prop = 0.8)
test_idx <- setdiff(seq_len(nrow(metadata)), discovery_idx)

partition <- ifelse(seq_len(nrow(metadata)) %in% discovery_idx,
  "discovery", "test")

covariates <- cbind(age = metadata$age, Male = as.integer(
  metadata$sex == "male"))
design_matrix <- cbind(Intercept = 1, covariates)

beta <- qr.solve(design_matrix[discovery_idx, , drop = FALSE],
                 gene_expression_data[discovery_idx, , drop = FALSE])
covariate_beta <- beta[c("age", "Male"), , drop = FALSE]

gene_expression_data_adjusted <- gene_expression_data - covariates %*% 
  covariate_beta
gene_variances <- colVars(gene_expression_data_adjusted[
  discovery_idx, , drop = FALSE])

names(gene_variances) <- colnames(gene_expression_data_adjusted)

gene_variances <- gene_variances[is.finite(gene_variances) &
                                   gene_variances > 0]
gene_variances <- sort(gene_variances, decreasing = TRUE)

selected_genes <- head(names(gene_variances), 300)
gene_expression_data_filtered <- gene_expression_data_adjusted[
  , selected_genes, drop = FALSE]

train_means <- colMeans(
  gene_expression_data_filtered[discovery_idx, , drop = FALSE])

train_sds <- apply(
  gene_expression_data_filtered[discovery_idx, , drop = FALSE], 2, sd)

centered_expression <- scale(gene_expression_data_filtered,
                             center = train_means, scale = train_sds)

centered_expression_discovery <- centered_expression[discovery_idx, , drop = FALSE]
centered_expression_test <- centered_expression[test_idx, , drop = FALSE]

















