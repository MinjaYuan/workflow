#!/bin/bash

# --- 1. Configuration ---
# Software and reference files
VCF_IN="genotype_filter.vcf"        # Filtered VCF file
FAM_REF="reference_samples.fam"     # Reference .fam file for ID matching
GEMMA_EXEC="gemma"                  # Path to GEMMA executable
MANHATTAN_SCRIPT="manhattan_plot.R" # Path to R visualization script

# Genetic filtering parameters
GENO=0.2
MAF=0.05

# --- 2. Iterative Processing for Phenotypes ---
# Loop through all sorted phenotype files (from previous step)
for file in ./*.sort.txt; do
    # Extract trait name from filename
    trait_name=$(basename "${file%.sort.txt}")
    echo "----------------------------------------------------------"
    echo "Processing Trait: $trait_name"
    
    # Step A: Generate PLINK Binary Files (.bed, .bim, .fam)
    # Using specific genotype filtering and multi-threading
    plink --vcf "$VCF_IN" \
          --geno $GENO \
          --maf $MAF \
          --recode vcf-iid \
          --allow-extra-chr \
          --const-fid \
          --threads 20 \
          --make-bed \
          --out "${trait_name}_geno"

    # Step B: Update Phenotype in .fam file
    # Replace the 6th column (phenotype) with values from the sorted .txt file
    awk 'NR==FNR{a[NR]=$2; next} { $6=a[FNR]; print }' "$file" "${trait_name}_geno.fam" > temp.fam
    mv temp.fam "${trait_name}_geno.fam"

    # Step C: Calculate Genetic Relatedness Matrix (Kinship)
    # Using GEMMA to calculate centered relatedness matrix (-gk 2)
    $GEMMA_EXEC -bfile "${trait_name}_geno" -gk 2 -o "${trait_name}_kin"
    
    # Step D: Run Genome-Wide Association Study (LMM)
    # Using Linear Mixed Model (LMM) with Wald test (-lmm 4)
    $GEMMA_EXEC -bfile "${trait_name}_geno" \
                -k "./output/${trait_name}_kin.sXX.txt" \
                -lmm 4 \
                -o "${trait_name}_gemma"

    # Step E: Format Output for Visualization
    # Extract SNP ID, Chromosome, Position, and P-value (Col 13 in GEMMA output)
    awk 'BEGIN{print "SNP\tCHR\tBP\tP"} NR>1 {print $2"\t"$1"\t"$3"\t"$13}' \
        "./output/${trait_name}_gemma.assoc.txt" > "${trait_name}_gemma_formatted.txt"
    
    # Step F: Generate Manhattan and QQ Plots
    # Call R script for high-quality visualization
    Rscript "$MANHATTAN_SCRIPT" "${trait_name}_gemma_formatted.txt" "${trait_name}_figures"
    
    echo "Completed processing for $trait_name"
done

echo "----------------------------------------------------------"
echo "GWAS Pipeline Finished Successfully."