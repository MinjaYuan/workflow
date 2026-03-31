# --- 1. Load Libraries ---
library(fastICA)
library(moments)
library(matrixStats)
library(fdrtool)
library(pheatmap)
library(RColorBrewer)
library(WGCNA)
library(flashClust)

# --- 2. Data Preprocessing ---
# Read expression data (Genes in rows, Samples in columns)
df <- read.csv("gene_expression.csv", header=TRUE, row.names=1, check.names=FALSE)

# Filter: Mean TPM > 1 and Standard Deviation > 0.5
df$Mean_TPM <- rowMeans(df)
df_filtered <- subset(df, Mean_TPM > 1)
df_filtered$Mean_TPM <- NULL
ge1 <- subset(df_filtered, matrixStats::rowSds(as.matrix(df_filtered)) > 0.5)

# Standardize (Scale) data
X <- t(scale(t(ge1)))
write.csv(X, "standardized_expression_X.csv")

# --- 3. Component Selection (SVD) ---
# Perform SVD to determine optimal number of components
svd_res <- svd(X)
ev <- svd_res$d^2
var_explained <- ev / sum(ev) * 100
n_comp <- which(cumsum(ev / sum(ev)) > 0.95)[1] # Explain 95% variance
message("Optimal ICA components identified: ", n_comp)

# Save SVD metrics
write.csv(data.frame(SVD=ev, Var=var_explained, Cumulative=cumsum(var_explained/100)), "svd_metrics.csv")

# --- 4. FastICA Execution ---
set.seed(2026)
ica_res <- fastICA(X, n.comp = n_comp)

# S: Source matrix (Genes x ICs), A: Mixing matrix (ICs x Samples)
S <- ica_res$S
A <- ica_res$A
rownames(S) <- rownames(ge1)
colnames(S) <- paste0("IC", 1:n_comp)
rownames(A) <- paste0("IC", 1:n_comp)
colnames(A) <- colnames(ge1)

write.csv(A, "ICA_Mixing_Matrix_A.csv", quote = FALSE)

# --- 5. Gene-to-IC Assignment (FDR Control) ---
# Calculate FDR for each gene in each IC
fdr_matrix <- apply(S, 2, function(x) {
    fdrtool(x, statistic = "normal", plot = FALSE, verbose = FALSE)$qval
})

# Assign genes to ICs based on FDR < 0.01
mod_assignment <- t(apply(fdr_matrix, 1, function(x) x < 0.01))
gene_list <- apply(mod_assignment, 2, function(x) names(x[x]))

# Save Gene-IC clusters
IC_gene_df <- data.frame(
    Gene = unlist(gene_list), 
    IC = rep(names(gene_list), sapply(gene_list, length))
)
write.csv(IC_gene_df, "gene_IC_clusters.csv", row.names = FALSE)

# --- 6. Quality Control: Kurtosis Filtering ---
# Keep only ICs with Kurtosis >= 3 (biological signal vs noise)
kurt_values <- apply(S, 2, kurtosis)
selected_ics <- kurt_values >= 3
A_sel <- A[selected_ics, ]
S_sel <- S[, selected_ics]

message("Components remaining after Kurtosis filtering: ", sum(selected_ics))
write.csv(A_sel, "ICA_Filtered_Matrix_A.csv")

# --- 7. Visualization: Module Heatmap ---
pdf("ICA_Module_Heatmap.pdf", width = 12, height = 8)
pheatmap(
    A_sel, 
    scale = "row", 
    color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
    clustering_distance_rows = "correlation",
    clustering_method = "ward.D2",
    main = "ICA Module Expression Profile (Kurtosis >= 3)",
    border_color = NA
)
dev.off()

# --- 8. Module-Trait Association ---
# Load Trait data
trait_data <- read.csv("trait_phenotypes.csv", header = TRUE, row.names = 1)
common_samples <- intersect(colnames(A_sel), rownames(trait_data))
A_matched <- t(A_sel[, common_samples])
trait_matched <- trait_data[common_samples, ]

# Calculate Correlation
moduleTraitCor <- cor(A_matched, trait_matched, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, length(common_samples))

# Plot Heatmap
pdf("Module_Trait_Relationships.pdf", width = 14, height = 10)
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)

labeledHeatmap(
    Matrix = moduleTraitCor,
    xLabels = names(trait_matched),
    yLabels = rownames(A_sel),
    ySymbols = rownames(A_sel),
    colorLabels = FALSE,
    colors = greenWhiteRed(50),
    textMatrix = textMatrix,
    setStdMargins = FALSE,
    cex.text = 0.7,
    zlim = c(-1, 1),
    main = "ICA Module-Trait Relationships"
)
dev.off()

# --- 9. Final Export ---
save.image("ICA_Analysis_Final.RData")