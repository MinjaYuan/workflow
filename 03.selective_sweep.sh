#!/bin/bash

# --- 1. Configuration ---
# Path to genomic files and scripts
GFF_FILE="genome_annotation.gff3"           
SWEEP_SCRIPT="./fst_pi_select_sweep.r"      
FST_DIR="../04.Fst"                        
PI_DIR="../01.pi"                          

# Statistical parameters
THRESHOLD=0.05                             
WINDOW_LABEL="25kwindow"

# --- 2. Pre-processing: Extract Gene Features ---
# Filter GFF3 for gene entries only
awk '$3=="gene"' "$GFF_FILE" > gene_reference.gff3

# --- 3. Iterative Processing Loop ---
# Define population pairs for comparison
POP_PAIRS=("Q1 Q2" "Q1 Q3" "Q2 Q3")

for pair in "${POP_PAIRS[@]}"; do
    # Assign population variables
    set -- $pair
    popA=$1
    popB=$2
    prefix="${popA}_vs_${popB}"
    
    echo "------------------------------------------------"
    echo "Processing Selective Sweep: $prefix"

    # Step A: Run R script for combined Fst and Pi screening
    # Expected output: fst-pi.${prefix}.selected.region.txt
    Rscript "$SWEEP_SCRIPT" \
        --fst "${FST_DIR}/${popA}_${popB}_${WINDOW_LABEL}.windowed.weir.fst" \
        --pi1 "${PI_DIR}/${popA}_pi_50kb.windowed.pi" \
        --pi2 "${PI_DIR}/${popB}_pi_50kb.windowed.pi" \
        --zscore --log2 \
        -A "$popA" -B "$popB" \
        -c "$THRESHOLD" \
        -n "fst-pi.${prefix}" \
        -f pdf

    # Step B: Convert to BED format (0-based) and Sort
    # $2-1 converts 1-based coordinates to BED-standard 0-based
    awk 'NR > 1 {print $1"\t"$2-1"\t"$3}' "fst-pi.${prefix}.selected.region.txt" | \
    sort -k1,1 -k2,2n > "${prefix}.top.bed"

    # Step C: Merge adjacent windows into selective regions
    bedtools merge -i "${prefix}.top.bed" > "${prefix}.merged.bed"

    # Step D: Intersect with GFF3 to identify candidate genes
    # -F 0.1 requires at least 10% of the gene to overlap with the selective region
    bedtools intersect -wo -F 0.1 -a "${prefix}.merged.bed" -b gene_reference.gff3 > "${prefix}.overlap.txt"

    # Step E: Extract Unique Gene IDs and Coordinates
    # Adjust column indices ($4, $7, $8, $9) based on your specific overlap file structure
    awk -F "\t" '{print $4"\t"$7"\t"$8"\t"$9}' "${prefix}.overlap.txt" | \
    sort -u | sort -k1,1 -k2,2n > "${prefix}.candidate_genes.txt"

    echo "Completed: Results saved to ${prefix}.candidate_genes.txt"
done

# --- 4. Final Summary ---
# Aggregate all unique genes from all comparisons
cat *.candidate_genes.txt | sort -u > ALL_final_sweep_genes.txt

echo "------------------------------------------------"
echo "Analysis finished. Final gene list: ALL_final_sweep_genes.txt"