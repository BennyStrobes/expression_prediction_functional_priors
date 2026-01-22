import numpy as np
import os
import sys
import pdb
import pysam









#########################
# Command line args
#########################
raw_fine_mapping_eqtl_results_file = sys.argv[1]
pip_threshold = float(sys.argv[2])
processed_fm_eqtl_output_file = sys.argv[3]
fm_tissues_output_file = sys.argv[4]
ancestral_allele_fasta_file = sys.argv[5]

# Get dictionary of valid, autosomal chromosomes
valid_chroms= {}
fasta_cache = {}
for chrom_num in range(1,23):
	valid_chroms['chr' + str(chrom_num)] = 1
	fasta_cache[chrom_num] = pysam.FastaFile(ancestral_allele_fasta_file + str(chrom_num) + '.fa')


unique_tissues = {}
f = open(raw_fine_mapping_eqtl_results_file)
t = open(processed_fm_eqtl_output_file,'w')
weird_cases = 0
aa = 0
bb=0
head_count = 0
for line in f:
	line = line.rstrip()
	data = line.split('\t')
	if len(data) != 20:
		weird_cases = weird_cases + 1
		continue
	if head_count == 0:
		head_count =head_count + 1
		t.write('tissue\t' + data[0] + '\t' + 'variant_position' + '\t' + data[4] + '\t' + data[5] + '\t' + data[6] + '\t' + data[7] + '\t' + 'derived_allele' + '\t' + data[11] + '\t' + data[12] + '\t' + data[16] + '\t' + data[18] + '\t' + data[19] + '\n')
		continue

	# Filter out irrelevent lines
	if data[8] != 'GTEx':
		continue
	if data[9] != 'SUSIE':
		continue

	if float(data[16]) < pip_threshold:
		continue

	# Limit to snps only
	if len(data[5]) > 1 or len(data[6]) > 1:
		continue

	if data[4].split('_')[2] != data[5] or data[4].split('_')[3] != data[6]:
		if data[4].split('_')[2] != data[6] or data[4].split('_')[3] != data[5]:
			continue	
		continue

	if data[0] not in valid_chroms:
		continue


	hg38_variant_pos = data[4].split('_')[1]

	if data[0] != data[4].split('_')[0]:
		continue

	unique_tissues[data[10]] = 1


	# Extract ancestral allele
	chrom_int = int(data[0].split('hr')[1])
	fa =fasta_cache[chrom_int]
	reference = fa.references[0]
	pos0 = int(hg38_variant_pos)-1
	pos1 = int(hg38_variant_pos)
	ancestral_allele = fa.fetch(reference, pos0, pos1).upper()

	ref_allele = data[5]
	alt_allele = data[6]

	if ref_allele == ancestral_allele:
		derived_allele = alt_allele
	elif alt_allele == ancestral_allele:
		derived_allele = ref_allele
	elif ancestral_allele == '.':
		derived_allele = 'NA'
		aa = aa + 1
	else:
		derived_allele = 'ancestral:' +ancestral_allele
		bb = bb + 1


	t.write(data[10] + '\t' + data[0] + '\t' + hg38_variant_pos + '\t' + data[4] + '\t' + data[5] + '\t' + data[6] + '\t' + data[7] + '\t' + derived_allele + '\t' + data[11] + '\t' + data[12] + '\t' + data[16] + '\t' + data[18] + '\t' + data[19] + '\n')

f.close()
t.close()


t = open(fm_tissues_output_file,'w')
t.write('tissue\n')
for tissue in np.sort([*unique_tissues]):
	t.write(tissue + '\n')
t.close()
print(fm_tissues_output_file)
print(aa)
print(bb)
