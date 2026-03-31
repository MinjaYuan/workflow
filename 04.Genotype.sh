#!/bin/bash

# --- 1. Genotype Format Conversion (VCF to 012) ---
# Generate 012 matrix for Matrix eQTL
vcftools --vcf final_variants.vcf --012 --out genotype_matrix

# Format variant position file
sed -i '1i chr\tstart' genotype_matrix.012.pos

# Remove sample index and merge with individual IDs
awk '{$1=null; print $0}' genotype_matrix.012 > tmp_genotype.txt
paste -d" " genotype_matrix.012.indv tmp_genotype.txt > genotype_with_indv.txt

# --- 2. Create Header and Transpose Matrix ---
# Extract Variant IDs
echo "ID" > variant_ids.txt
grep -v "^#" final_variants.vcf | cut -f3 >> variant_ids.txt

# Create horizontal header
cat variant_ids.txt | tr "\n" " " > header.txt && echo "" >> header.txt

# Merge header with genotype data
cat header.txt genotype_with_indv.txt > genotype_merged.txt

# Transpose matrix (Rows: Variants, Columns: Samples)
awk '
{ 
    for (i=1; i<=NF; i++)  {
        a[i,NR] = $i
    }
}
END {
    for (i=1; i<=NF; i++) {
        for (j=1; j<=NR; j++) {
            printf a[i,j] (j==NR ? "" : " ")
        }
        print ""
    }
}' genotype_merged.txt > genotype_transpose.txt

# --- 3. Population Structure & PCA ---
# Create binary PLINK files
plink --vcf final_variants.vcf --make-bed --out variant_binary --allow-extra-chr --set-missing-var-ids @:#

# Admixture analysis (K=2 to 4)
seq 2 4 | awk '{print "admixture --cv -j2 variant_binary.bed "$1" > admix."$1".log 2>&1"}' > run_admixture.sh
sh run_admixture.sh
grep "CV" ./*.log

# PCA for population stratification
plink --vcf final_variants.vcf --pca 10 --out pca_results --allow-extra-chr --set-missing-var-ids @:#

# --- 4. Coordinate File Preparation ---
# Variant locations
paste variant_ids.txt genotype_matrix.012.pos -d ' ' > variant_locations.txt

# Gene locations from GFF3
awk 'BEGIN{FS="\t"; OFS="\t"} $3=="gene" {print $9, $1, $4, $5}' genome_annotation.gff3 > gene_raw.txt
# Standardize format: geneid, chr, left, right
echo -e "geneid\tchr\tleft\tright" > gene_locations.txt
awk '{print $1"\t"$2"\t"$3"\t"$4}' gene_raw.txt >> gene_locations.txt

