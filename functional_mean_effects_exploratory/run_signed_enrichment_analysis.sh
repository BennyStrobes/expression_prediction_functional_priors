#!/bin/bash
#SBATCH -c 1                               # Request one core
#SBATCH -t 0-9:30                         # Runtime in D-HH:MM format
#SBATCH --mem=10GB                         # Memory total in MiB (for all cores)

source ~/.bashrc
conda activate borzoi



signed_enrichment_output_file="$1"
tissue="$2"
processed_fm_eqtl_output_file="$3"
ldsc_snp_annotation_dir="${4}"
genotype_1000G_plink_stem="${5}"
gene_tss_file="${6}"
gene_constraint_file="${7}"

python run_signed_enrichment_analysis.py $signed_enrichment_output_file $tissue $processed_fm_eqtl_output_file $ldsc_snp_annotation_dir $genotype_1000G_plink_stem $gene_tss_file $gene_constraint_file