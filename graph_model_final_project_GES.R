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
library(pcalg)
library(graph)
library(Matrix)
library(pbapply)
library(parallel)

set.seed(67)

gene_number <- 300
ges_penalty <- 4
subnetwork_size <- 150
module_size <- 150
ridge <- 0.1
lambda_logistic <- 0.1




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












data_split <- function(metadata, proportion) {
  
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
      ids[sample.int(length(ids), size = floor(proportion * length(ids)))]
    }), use.names = FALSE)
  
  idx <- which(metadata$family_ID %in% selected_groups)
  
  return(idx)
}

set.seed(67)

discovery_idx <- data_split(metadata, 0.8)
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









Y_discovery <- Y[discovery_idx]
Y_test <- Y[test_idx]

design_DE <- model.matrix(~ Y_discovery)

fit_DE <- lmFit(t(centered_expression_discovery), design_DE)
fit_DE <- eBayes(fit_DE)

results_DE <- topTable(fit_DE, coef = 2, number = Inf,
                       adjust.method = "BH")

genes_DE <- rownames(results_DE)[results_DE$adj.P.Val < 0.05]

print(genes_DE)









centered_expression_asthma <- 
  centered_expression_discovery[Y_discovery == 1, , drop = FALSE]
centered_expression_control <- 
  centered_expression_discovery[Y_discovery == 0, , drop = FALSE]

estimate_ges <- function(expression, penalty) {
  
  expression <- as.matrix(expression)
  genes <- colnames(expression)
  
  score <- new("GaussL0penObsScore", data = expression,
               lambda = penalty * log(nrow(expression)) / 2, intercept = TRUE,
               use.cpp = TRUE)
  
  fit <- ges(score, phase = c("forward", "backward"),
             iterate = FALSE, verbose = FALSE)
  
  G <- as.matrix(as(as(fit$essgraph, "graphNEL"), "Matrix"))
  
  G <- G[genes, genes, drop = FALSE]
  
  adjacency <- (G != 0) | (t(G) != 0)
  diag(adjacency) <- FALSE
  
  theta <- cor(expression) * adjacency
  diag(theta) <- 0
  
  return(theta)
}

theta_asthma <- estimate_ges(centered_expression_asthma, ges_penalty)
theta_control <- estimate_ges(centered_expression_control, ges_penalty)

edges_asthma <- sum(abs(theta_asthma[upper.tri(theta_asthma)]) > 1e-8)
edges_control <- sum(abs(theta_control[upper.tri(theta_control)]) > 1e-8)

max_edges <- choose(length(selected_genes), 2)

network_summary <- data.frame(Group = c("Asthma", "Control"),
                              Edges = c(edges_asthma, edges_control),
                              Density = c(edges_asthma, edges_control) / max_edges)

print(network_summary)

heatmap_colors <- colorRampPalette(c("navy", "yellow", "red"))(100)

common_breaks <- seq(min(theta_control), max(theta_control),
                     length.out = 101)

pheatmap(theta_asthma, color = heatmap_colors, breaks = common_breaks, 
         cluster_rows = FALSE, cluster_cols = FALSE,
         show_rownames = FALSE, show_colnames = FALSE, main = "GES Asthma Network")

pheatmap(theta_control, color = heatmap_colors, breaks = common_breaks, 
         cluster_rows = FALSE, cluster_cols = FALSE, 
         show_rownames = FALSE, show_colnames = FALSE, main = "GES Control Network")








edges_asthma <- abs(theta_asthma) > 1e-8
edges_control <- abs(theta_control) > 1e-8

diag(edges_asthma) <- FALSE
diag(edges_control) <- FALSE

upper <- upper.tri(edges_asthma, diag = FALSE)

shared_edges <- sum(edges_asthma[upper.tri(edges_asthma, diag = FALSE)] & 
                      edges_control[upper.tri(edges_asthma, diag = FALSE)])
asthma_only_edges <- sum(edges_asthma[upper.tri(edges_asthma, diag = FALSE)] & 
                           !edges_control[upper.tri(edges_asthma, diag = FALSE)])
control_only_edges <- sum(!edges_asthma[upper.tri(edges_asthma, diag = FALSE)] & 
                            edges_control[upper.tri(edges_asthma, diag = FALSE)])

edge_comparison <- data.frame(Shared = shared_edges, 
                              Asthma_only = asthma_only_edges, 
                              Control_only = control_only_edges)

print(edge_comparison)









estimate_differential <- function(expression, Y, penalty) {
  
  theta_1 <- estimate_ges(expression[Y == 1, , drop = FALSE], penalty)
  theta_0 <- estimate_ges(expression[Y == 0, , drop = FALSE], penalty)
  
  delta <- theta_1 - theta_0
  
  delta[abs(delta) <= 1e-8] <- 0
  diag(delta) <- 0
  
  return(delta)
}

extract_subnetwork <- function(delta, n_hubs, module_size) {
  
  differential_degree <- rowSums(abs(delta))
  differential_degree <- differential_degree[differential_degree > 0]
  
  hubs <- head(names(sort(differential_degree, decreasing = TRUE)), n_hubs)
  
  modules <- lapply(hubs, function(hubs) {
    neighbors <- sort(abs(delta[hubs, ]), decreasing = TRUE)
    neighbors <- neighbors[names(neighbors) != hubs & neighbors > 0]
    
    selected <- head(names(neighbors), module_size - 1)
    c(hubs, selected)
  })
  
  names(modules) <- hubs
  modules <- modules[lengths(modules) >= 2]
  
  return(modules)
}

delta <- estimate_differential(centered_expression_discovery, Y_discovery, ges_penalty)
differential_degree <- rowSums(abs(delta))

subnetworks <- extract_subnetwork(delta, subnetwork_size, module_size)

family_bootstrap <- function(idx) {
  family_members <- split(idx, metadata$family_ID[idx])
  sampled_families <- sample.int(length(family_members), 
                                 size = length(family_members), replace = TRUE)
  
  boot_idx <- unlist(family_members[sampled_families], use.names = FALSE) 
  return(boot_idx)
}

set.seed(67)

hub_genes <- names(subnetworks)

detectCores()
n_cores <- max(1, detectCores() - 2)

cl <- makeCluster(n_cores)

clusterEvalQ(cl, {
  library(pcalg)
  library(graph)
  library(Matrix)
})

clusterExport(
  cl, varlist = c("family_bootstrap", "estimate_ges", "estimate_differential",
                  "extract_subnetwork", "centered_expression", "discovery_idx", "metadata",
                  "Y", "ges_penalty", "subnetwork_size", 
                  "module_size", "hub_genes"),envir = environment())

set.seed(67)
clusterSetRNGStream(cl, iseed = 67)

pboptions(type = "timer")

bootstrap_results <- pblapply(seq_len(20), function(b) {
  
  boot_idx <- family_bootstrap(discovery_idx)
  
  if (length(unique(Y[boot_idx])) < 2) {
    return(rep(NA_real_, length(hub_genes)))
  }
  
  delta_boot <- estimate_differential(centered_expression[boot_idx, , 
                        drop = FALSE], Y[boot_idx], ges_penalty)
  
  modules_boot <- extract_subnetwork(delta_boot, subnetwork_size, module_size)
  
  return(as.integer(hub_genes %in% names(modules_boot)))
}, cl = cl)

stopCluster(cl)

hub_gene_selection <- do.call(rbind, bootstrap_results)
colnames(hub_gene_selection) <- hub_genes

hub_stability <- colMeans(hub_gene_selection, na.rm = TRUE)
stable_hubs <- hub_stability[hub_stability > 0.9]

stable_hub_results <- data.frame(
  Hub_Gene = names(stable_hubs),
  Bootstrap_Stability = as.numeric(stable_hubs)
)

head(stable_hub_results, 20)

hub_genes_stable_GES <- stable_hub_results$Hub_Gene
selected_subnetworks <- subnetworks[hub_genes_stable_GES]

print(hub_genes_stable_GES)











model_distribution <- function(expression, Y, genes) {
  
  expression1 <- expression[Y == 1, genes, drop = FALSE]
  expression0 <- expression[Y == 0, genes, drop = FALSE]
  
  return(list(genes = genes, mean1 = colMeans(expression1),
              mean0 = colMeans(expression0), 
              sigma1 = cov(expression1) + ridge * diag(length(genes)),
              sigma0 = cov(expression0) + ridge * diag(length(genes))))
}

calculate_ratio <- function(expression, model) {
  
  expression <- expression[, model$genes, drop = FALSE]
  
  loglik1 <- dmvnorm(expression, mean = model$mean1, 
                     sigma = model$sigma1, log = TRUE)
  loglik0 <- dmvnorm(expression, mean = model$mean0, 
                     sigma = model$sigma0, log = TRUE)
  
  return(loglik1 - loglik0)
}

subnetwork_models <- lapply(selected_subnetworks, function(genes) {
  model_distribution(centered_expression_discovery, Y_discovery, genes)
})

scores_discovery <- vapply(subnetwork_models, function(model) {
  calculate_ratio(centered_expression_discovery, model)
}, numeric(nrow(centered_expression_discovery)))

scores_test <- vapply(subnetwork_models,function(model){
  calculate_ratio(centered_expression_test, model)
}, numeric(nrow(centered_expression_test)))

logit_model <- glmnet(x = scores_discovery, y = Y_discovery, family = "binomial",
                      alpha = 0, lambda = lambda_logistic, standardize = TRUE)
probability_model <- as.numeric(predict(logit_model, newx = scores_test,
                                        s = lambda_logistic, type = "response"))

reiceiving_operating_curve_GES <- roc(Y_test, probability_model, levels = c(0, 1),
                                  direction = "<", quiet = TRUE)
auc_model_GES <- as.numeric(auc(reiceiving_operating_curve_GES))


plot(reiceiving_operating_curve_GES, col = "navy",
     lwd = 3, legacy.axes = TRUE, main = "GES Disease-Specific Covariance Model")
legend("bottomright",legend = paste0("AUC = ", round(auc_model_GES, 3)))