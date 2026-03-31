# ==============================================================================
# Phenotypic Correlation and Distribution Matrix (ggpairs customization)
# Focus: Visualization of Pleiotropic Relationships between Traits
# ==============================================================================

# 1. Load Required Libraries
if (!require("customLayout")) install.packages("customLayout")
library(tidyverse)
library(ggpointdensity)
library(cowplot)
library(ggtext)
library(customLayout)
library(GGally)

# 2. Data Loading
# Ensure the file 'phe2.txt' is in the current working directory
data <- read.table("phe2.txt", header = TRUE, row.names = 1, sep = "\t")
d1 <- as.data.frame(data)
corr_matrix <- cor(d1, use = "pairwise.complete.obs")

# 3. Custom Function for Lower Triangle (Scatter + Linear Fit)
custom_smooth <- function(data, mapping, ...) {
  ggplot(data = data, mapping = mapping) +
    # Linear model fit with teal color
    geom_smooth(method = "lm", color = "#5cb3ba", alpha = 0.4, linewidth = 1, ...) +  
    # Data points with orange color
    geom_point(color = "#ff5e00", alpha = 0.6, size = 0.2) +  
    theme_minimal()
}

# 4. Initialize ggpairs Object
# Lower: Custom scatter plots; Diag: Density plots; Upper: Blank (to be filled manually)
ggpairs_plot <- ggpairs(
  d1,
  upper = "blank",
  lower = list(continuous = wrap(custom_smooth)),
  diag = list(continuous = wrap("densityDiag", alpha = 0.5, fill = "#5cb3ba")),
  progress = FALSE,
  axisLabels = "show",
  labeller = label_value  
) + 
  theme(
    strip.text = element_text(size = 8, face = "bold"),  # Facet titles
    axis.text.x = element_text(size = 5, angle = 45, hjust = 1),  # X-axis labels
    axis.text.y = element_text(size = 5)  # Y-axis labels
  )

# 5. Define Color Mapping for Correlation Strengths
# Teal (-1) -> White (0) -> Orange (1)
color_mapping <- function(value) {
  scales::col_numeric(
    palette = c("#5cb3ba", "white", "#ff5e00"),  
    domain = c(-1, 1)  
  )(value)
}

# 6. Fill Upper Triangle with Scalable Squares (Correlation Heatmap)
# Iterating through the plot matrix
for (i in seq_along(d1)) {
  for (j in seq_along(d1)) {
    if (i < j) {  # Process upper triangle only
      corr_val <- corr_matrix[i, j]  
      corr_col <- color_mapping(corr_val)  
      # Dynamically adjust square size based on the absolute correlation coefficient
      corr_size <- abs(corr_val) * 30  
      
      # Create a square point cell
      rect_cell <- ggplot() +
        geom_point(aes(x = 0.5, y = 0.5), shape = 22, size = corr_size, 
                   fill = corr_col, colour = "black", alpha = 0.8) +  
        theme_void() +  
        theme(aspect.ratio = 1)  # Force square cells
      
      # Inject the custom plot into the ggpairs matrix
      ggpairs_plot[i, j] <- rect_cell
    }
  }
}

# 7. Output Results
print(">>> Plot successfully generated. Saving to PDF...")
ggsave("ggpairs_plot_final.pdf", plot = ggpairs_plot, dpi = 600, height = 8, width = 10)
message("DONE! Plot saved as: ggpairs_plot_final.pdf")