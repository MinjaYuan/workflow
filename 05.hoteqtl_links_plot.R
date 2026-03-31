# ==============================================================================
# Poplar eQTL Hotspot Circos - Final Revised Version
# Features: Synchronized Label and Linkage Colors for Consistency
# ==============================================================================

library(circlize)
library(RColorBrewer)

# 1. Load Input Data
chr    <- read.csv("chromosome_general.csv", header = TRUE, check.names = FALSE)
links  <- read.csv("links_discrete_color.csv", header = TRUE, check.names = FALSE)
labels <- read.csv("gene_label.csv", header = TRUE, check.names = FALSE)

# --- Data Cleaning ---
chr[,1]    <- trimws(as.character(chr[,1]))
links[,1]  <- trimws(as.character(links[,1]))
links[,5]  <- trimws(as.character(links[,5]))
labels[,1] <- trimws(as.character(labels[,1]))
labels     <- na.omit(labels)
# ---------------------

# [Core: Unified Color Definitions]
# Ensure these three colors match both labels and links
color1 <- "#4E79A7" # Slate Blue (Group 1)
color2 <- "#F28E2B" # Golden Orange (Group 2)
color3 <- "#E15759" # Brick Red (Group 3)
color_default <- "#34495E" # Grey for other labels

# Create label color vector
label_cols <- rep(color_default, nrow(labels))
label_cols[1] <- color1
label_cols[2] <- color2
label_cols[3] <- color3

pdf("eQTL_Hotspot_Color_Matched.pdf", width = 9, height = 9)

# 2. Set Global Parameters (Chr01 starts at the top)
circos.par("start.degree" = 90, 
           "track.height" = 0.08, 
           cell.padding = c(0, 0, 0, 0), "track.margin" = c(0, 0.03),
           gap.after = 2)

# 3. Initialize Genome Plot
circos.genomicInitialize(chr,
                         labels.cex = 1,
                         track.height = 0.05,
                         plotType = c('labels'),
                         sector.names = c(paste('Chr', 1:19, sep = '')))

# 4. Background Track Region
circos.genomicTrackPlotRegion(ylim = c(0, 0.8),
                              bg.col = "#3F6081",
                              bg.border = NA, 
                              track.height = 0.03)

# Add Genomic Axis (Ticks)
circos.genomicAxis(h = "top",              
                   labels.cex = 0.3,       
                   labels.facing = "outside", 
                   major.at = NULL,        
                   minor.ticks = 1,        
                   labels.niceFacing = TRUE)

# 5. Draw Outer Labels (using synchronized label_cols)
circos.genomicLabels(labels, 
                     cex = 0.78, 
                     labels.column = 4, 
                     side = "outside", 
                     col = label_cols, 
                     line_col = "#AAAAAA",
                     connection_height = mm_h(3.5), 
                     padding = 1.3)    

# 6. Draw Linkages (Strictly mapped to color variables)

# Group 1: Rows 1-28 -> color1 (Slate Blue)
links_g1 <- links[1:28, ]
circos.genomicLink(links_g1[, 1:3], links_g1[, 5:7], 
                   col = color1, lwd = 1.2, h.ratio = 0.8) 

# Group 2: Rows 29-100 -> color2 (Golden Orange)
links_g2 <- links[29:100, ]
circos.genomicLink(links_g2[, 1:3], links_g2[, 5:7], 
                   col = color2, lwd = 1, h.ratio = 0.8) 

# Group 3: Rows 101-172 -> color3 (Brick Red)
links_g3 <- links[101:172, ]
circos.genomicLink(links_g3[, 1:3], links_g3[, 5:7], 
                   col = color3, lwd = 0.8, h.ratio = 0.8)

# 7. Cleanup and Finalize
circos.clear()
dev.off()

message(">>> Plotting complete! Linkage colors are now fully synchronized with the first three labels.")