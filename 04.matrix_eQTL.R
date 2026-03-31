library(MatrixEQTL)
library(ggplot2)
library(dplyr)

# --- 1. Data Loading Configuration ---
# Set paths to processed files (from Step 1)
SNP_file_name = "genotype_transpose.txt"
snps_location_file_name = "variant_locations.txt"
expression_file_name = "normalized_expression.csv"
gene_location_file_name = "gene_locations.txt"
covariates_file_name = "covariates.tsv"

# Define output paths for temporary result storage
output_file_name_cis = tempfile()
output_file_name_tra = tempfile()
errorCovariance = numeric()

# --- 2. Load Genomic Data into SlicedData Objects ---
# Load Genotype (SNPs/SVs)
snps = SlicedData$new()
snps$fileDelimiter = " "
snps$fileOmitCharacters = "NA"
snps$fileSkipRows = 1
snps$fileSkipColumns = 1
snps$fileSliceSize = 50000
snps$LoadFile(SNP_file_name)

# Load Gene Expression
gene = SlicedData$new()
gene$fileDelimiter = ","
gene$fileOmitCharacters = "NA"
gene$fileSkipRows = 1
gene$fileSkipColumns = 1
gene$fileSliceSize = 2000
gene$LoadFile(expression_file_name)

# Load Covariates (Population structure, PEER factors, etc.)
cvrt = SlicedData$new()
cvrt$fileDelimiter = "\t"
cvrt$fileOmitCharacters = "NA"
cvrt$fileSkipRows = 1
cvrt$fileSkipColumns = 1
if(length(covariates_file_name) > 0) {
    cvrt$LoadFile(covariates_file_name)
}

# Load Location Metadata
snpspos = read.table(snps_location_file_name, header = TRUE, stringsAsFactors = FALSE)
genepos = read.table(gene_location_file_name, header = TRUE, stringsAsFactors = FALSE)

# --- 3. Run Matrix eQTL Analysis ---
me = Matrix_eQTL_main(
    snps = snps, 
    gene = gene, 
    cvrt = cvrt,
    output_file_name = output_file_name_tra,
    pvOutputThreshold = pvOutputThreshold_tra,
    useModel = modelLINEAR_CROSS, 
    errorCovariance = errorCovariance, 
    verbose = TRUE, 
    output_file_name.cis = output_file_name_cis,
    pvOutputThreshold.cis = pvOutputThreshold_cis,
    snpspos = snpspos, 
    genepos = genepos,
    cisDist = 1e6,  # 1Mb window for cis-associations
    pvalue.hist = "qqplot",
    min.pv.by.genesnp = FALSE,
    noFDRsaveMemory = FALSE
)

# Export QQ-plot for model diagnostics
png(filename = "eqtl_qqplot.png", width = 800, height = 600)
plot(me)
dev.off()

# --- 4. Result Integration and Formatting ---
# Extract and clean results
df_cis = me$cis$eqtls %>% select(snps, gene, pvalue)
df_tra = me$trans$eqtls %>% select(snps, gene, pvalue)

# Rename columns for consistency
colnames(snpspos) <- c("snps", "eQTL_chr", "eQTL_start")
colnames(genepos) <- c("gene", "gene_chr", "gene_start", "gene_end")

# Merge with spatial information
cis_full = df_cis %>% 
    left_join(snpspos, by = "snps") %>% 
    left_join(genepos, by = "gene") %>% 
    mutate(class = "cis")

tra_full = df_tra %>% 
    left_join(snpspos, by = "snps") %>% 
    left_join(genepos, by = "gene") %>% 
    mutate(class = "trans")

eQTL_results = rbind(cis_full, tra_full) %>% na.omit()

# Standardize chromosome labels and ordering
eQTL_results$gene_chr = factor(eQTL_results$gene_chr, levels = rev(paste0("Chr", sprintf("%02d", 1:19))))
eQTL_results$eQTL_chr = factor(eQTL_results$eQTL_chr, levels = paste0("Chr", sprintf("%02d", 1:19)))

write.csv(eQTL_results, "All_eQTL_Results.csv", row.names = FALSE)

# --- 5. Visualization: eQTL Dot Plot ---
p_eQTL = eQTL_results %>%
    ggplot(aes(x = eQTL_start, y = gene_start, color = class)) +
    geom_point(aes(size = class), alpha = 0.9) +
    facet_grid(gene_chr ~ eQTL_chr, switch = "both", scales = "free") +
    scale_color_manual(values = c("cis" = "firebrick", "trans" = "steelblue")) +
    scale_size_manual(values = c("cis" = 1.2, "trans" = 0.3)) +
    guides(color = guide_legend(override.aes = list(size = 6))) +
    theme_bw() +
    theme(
        panel.spacing = unit(0.1, "lines"),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 24, face = "bold"),
        legend.text = element_text(size = 20, face = "bold"),
        legend.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 10, face = "bold"),
        plot.margin = margin(1, 1, 1, 1, "cm")
    ) +
    labs(x = "Genomic Position of eVariant", y = "Genomic Position of Target Gene", color = "eQTL Class")

ggsave("eQTL_distribution_map.png", p_eQTL, height = 20, width = 20, dpi = 300)