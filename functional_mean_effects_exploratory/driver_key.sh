
##################
# Input data
##################

raw_fine_mapping_eqtl_results_file="/lab-share/CHIP-Strober-e2/Public/GTEx/fine_mapping/GTEx_49tissues_release1.tsv"


ldsc_snp_annotation_dir="/lab-share/CHIP-Strober-e2/Public/ldsc/reference_files/1000G_EUR_Phase3_hg38/baselineLD_v2.2/"


genotype_1000G_plink_stem="/lab-share/CHIP-Strober-e2/Public/1000G_Phase3/hg38/1000G.EUR.hg38."

ancestral_allele_fasta_file="/lab-share/CHIP-Strober-e2/Public/ancestral_allele_fasta/homo_sapiens_ancestor_GRCh38/homo_sapiens_ancestor_"

gene_tss_file="/lab-share/CHIP-Strober-e2/Public/gene_annotation_files/genecode.v39.GRCh38.bed"
#gene_tss_file="/lab-share/CHIP-Strober-e2/Public/gene_annotation_files/gene_tss.bed"

gene_constraint_file="/lab-share/CHIP-Strober-e2/Public/gene_annotation_files/gnomad.v4.1.constraint_metrics.tsv"


##################
# Output data
##################
output_root="/lab-share/CHIP-Strober-e2/Public/ben/expression_prediction_functional_priors/functional_mean_effects_exploratory/"

# Processed fine-mapping results dir
processed_fm_eqtl_data_dir=${output_root}"processed_fm_data/" 

# Signed enrichment results dir
signed_enrichment_results_dir=${output_root}"signed_enrichments/"


##############################################################
# Extract fine-mapped eqtls
pip_threshold="0.9"
processed_fm_eqtl_output_file=${processed_fm_eqtl_data_dir}"PIP_"${pip_threshold}"_fine_mapped_eqtl_results.txt"
fm_tissues_file=${processed_fm_eqtl_data_dir}"PIP_"${pip_threshold}"_fine_mapped_tissues.txt"
if false; then
sh parse_eqtl_data.sh $raw_fine_mapping_eqtl_results_file $pip_threshold $processed_fm_eqtl_output_file $fm_tissues_file $ancestral_allele_fasta_file
fi

pip_threshold="0.5"
processed_fm_eqtl_output_file=${processed_fm_eqtl_data_dir}"PIP_"${pip_threshold}"_fine_mapped_eqtl_results.txt"
fm_tissues_file=${processed_fm_eqtl_data_dir}"PIP_"${pip_threshold}"_fine_mapped_tissues.txt"
if false; then
sh parse_eqtl_data.sh $raw_fine_mapping_eqtl_results_file $pip_threshold $processed_fm_eqtl_output_file $fm_tissues_file $ancestral_allele_fasta_file
fi

pip_threshold="0.9"
processed_fm_eqtl_output_file=${processed_fm_eqtl_data_dir}"PIP_"${pip_threshold}"_fine_mapped_eqtl_results.txt"
tissue="Adipose_Subcutaneous"
signed_enrichment_output_stem=${signed_enrichment_results_dir}"signed_enrichment_"${tissue}"_"${pip_threshold}"_"
sh run_signed_enrichment_analysis.sh $signed_enrichment_output_stem $tissue $processed_fm_eqtl_output_file $ldsc_snp_annotation_dir $genotype_1000G_plink_stem $gene_tss_file $gene_constraint_file
