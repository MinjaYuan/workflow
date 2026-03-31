# --- 1. Load Libraries ---
library(devtools)
if (!require("ggbiplot")) install_github("vqv/ggbiplot")
library(ggbiplot)
library(Hmisc)
library(ggplot2)
library(igraph)
library(dplyr)
library(tidyr)
library(tibble)

# --- 2. PCA Calculation & Data Export ---
# Load phenotypic data (Rows: Samples, Cols: Traits)
data_raw <- read.table("phenotype_data.txt", header = TRUE, row.names = 1, sep = "\t")

# Impute missing values with mean
data_imputed <- impute(data_raw, mean)

# Perform PCA (centered and scaled)
pca_model <- prcomp(data_imputed, center = TRUE, scale. = TRUE)
summary(pca_model)

# Export Rotation Matrix (Loadings)
rotation_out <- cbind(Trait = rownames(pca_model$rotation), as.data.frame(pca_model$rotation))
write.table(rotation_out, "PCA_loadings_rotation.txt", sep = "\t", row.names = FALSE, quote = FALSE)

# Export Principal Component Scores
pca_scores <- cbind(SampleID = rownames(pca_model$x), as.data.frame(pca_model$x))
write.table(pca_scores, "PCA_component_scores.txt", sep = "\t", row.names = FALSE, quote = FALSE)

# --- 3. PCA Visualization (Variance & Biplot) ---
# 3.1 Scree Plot: Variance Explained
var_exp <- pca_model$sdev^2 / sum(pca_model$sdev^2) * 100
var_df <- data.frame(
  PC = factor(paste0("PC", 1:length(var_exp)), levels = paste0("PC", 1:length(var_exp))),
  Individual = var_exp,
  Cumulative = cumsum(var_exp)
)

p_var <- ggplot(var_df, aes(x = PC)) +
  geom_bar(aes(y = Individual), stat = "identity", fill = "#4E79A7", alpha = 0.8) +
  geom_line(aes(y = Cumulative, group = 1), color = "#E15759", size = 1.2) +
  geom_point(aes(y = Cumulative), color = "#E15759", size = 3) +
  geom_hline(yintercept = 80, linetype = "dashed", color = "#59A14F") +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 10)) +
  labs(title = "Variance Explained by Principal Components", x = "PCs", y = "Variance (%)") +
  theme_bw() + theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("PCA_Scree_Plot.pdf", p_var, width = 8, height = 6)

# 3.2 Standard PCA Biplot
p_biplot <- ggbiplot(pca_model, obs.scale = 1, var.scale = 1, ellipse = TRUE, circle = TRUE) +
  theme_bw() + labs(title = "PCA Biplot Visualization") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("PCA_Biplot.pdf", p_biplot, width = 10, height = 8)

# --- 4. PCA-Trait Association Network ---
# 4.1 Filter Loadings (Extract significant contributors to PC1-3)
network_edges <- rotation_out %>%
  select(Trait, PC1, PC2, PC3) %>%
  filter(if_any(c(PC1, PC2, PC3), ~ abs(.x) > 0.4)) %>% # Threshold for significance
  pivot_longer(cols = starts_with("PC"), names_to = "PC", values_to = "Loading")

# Create Graph Object
g <- graph_from_data_frame(network_edges, directed = FALSE)

# 4.2 Define Network Aesthetics
V(g)$is_pc <- V(g)$name %in% c("PC1", "PC2", "PC3")
V(g)$color <- ifelse(V(g)$is_pc, "#3B7BBD", "#E18A07")
V(g)$size <- ifelse(V(g)$is_pc, 42, 32)
V(g)$label.cex <- ifelse(V(g)$is_pc, 1.2, 1.0)
V(g)$label.font <- 2

E(g)$color <- ifelse(network_edges$Loading > 0, "#D55E00", "#0072B2") # Red: Pos, Blue: Neg
E(g)$width <- abs(network_edges$Loading) * 8
E(g)$lty <- 1

# 4.3 Custom Layout (PCs at bottom, Traits at top)
set.seed(123)
layout_mat <- matrix(0, nrow = vcount(g), ncol = 2)
pc_idx <- which(V(g)$is_pc)
trait_idx <- which(!V(g)$is_pc)

layout_mat[pc_idx, ] <- cbind(seq(-1.5, 1.5, length.out = length(pc_idx)), -1.2)
layout_mat[trait_idx, ] <- cbind(seq(-1.8, 1.8, length.out = length(trait_idx)), 1.2)

# 4.4 Final Network Rendering
pdf("PCA_Trait_Network.pdf", width = 12, height = 10)
par(mar = c(2, 2, 4, 2))
plot(g, layout = layout_mat,
     main = "PCA-Trait Association Network (Loading > 0.4)",
     vertex.label.family = "sans",
     asp = 0.6, cex.main = 1.8)

legend("topright", 
       legend = c("Principal Components", "Phenotypic Traits", "Positive Correlation", "Negative Correlation"),
       col = c("#3B7BBD", "#E18A07", "#D55E00", "#0072B2"),
       pch = c(15, 16, NA, NA), lty = c(NA, NA, 1, 1), lwd = 3,
       bty = "n", cex = 1.1, text.font = 2)
dev.off()

message("Success: All PCA files and Network visualization generated.")