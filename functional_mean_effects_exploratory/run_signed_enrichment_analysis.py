import numpy as np
import os
import sys
import pdb
import gzip
import statsmodels.api as sm

def extract_fine_mapped_variant_info(processed_fm_eqtl_output_file, tissue):
	f = open(processed_fm_eqtl_output_file)
	used = {}
	variant_names = []
	effect_sizes = []
	afs = []
	gene_arr = []
	head_count = 0
	for line in f:
		line = line.rstrip()
		data = line.split('\t')
		if head_count == 0:
			head_count = head_count +1
			header = np.asarray(data)
			continue
		line_tissue = data[0]
		'''
		if line_tissue != tissue:
			continue
		'''

		beta_posterior = float(data[11])
		variant_name = data[3]
		ref_allele = data[4]
		alt_allele = data[5]
		minor_allele = data[6]
		derived_allele = data[7]
		if derived_allele == 'NA' or derived_allele.startswith('ancestral'):
			derived_allele = minor_allele
			continue
		gene_id = data[8]

		if variant_name.startswith('chr13') == False and variant_name.startswith('chr14') == False:
			continue
		
		variant_gene_pair = variant_name + ':' + gene_id
		if variant_gene_pair in used:
			continue
		used[variant_gene_pair] = 1

		# Flip
		if alt_allele != derived_allele:
			if ref_allele != derived_allele:
				print('assumption eroror')
				pdb.set_trace()
			beta_posterior = beta_posterior*-1.0

			variant_info = variant_name.split('_')
			variant_name = variant_info[0] + '_' + variant_info[1] + '_' + variant_info[3] + '_' + variant_info[2] + '_' + variant_info[4]

		maf = float(data[9])
		afs.append(maf)
		variant_names.append(variant_name)
		effect_sizes.append(beta_posterior)
		gene_arr.append(gene_id)
	f.close()

	return np.asarray(variant_names), np.asarray(effect_sizes), np.asarray(afs), np.asarray(gene_arr)


def create_mapping_from_rsid_to_variant_id(genotype_dir):
	dicti = {}
	for chrom_num in range(1,23):
		chrom_bim_file = genotype_dir + str(chrom_num) + '.bim'
		f = open(chrom_bim_file)
		for line in f:
			line = line.rstrip()
			data = line.split('\t')
			rsid = data[1]
			variant_id1 = 'chr' + data[0] + '_' + data[3] + '_' + data[4] + '_' + data[5] + '_b38'
			variant_id2 = 'chr' + data[0] + '_' + data[3] + '_' + data[5] + '_' + data[4] + '_b38'

			if rsid in dicti:
				print('assumption eororr')
				pdb.set_trace()

			dicti[rsid] = (variant_id1, variant_id2)


		f.close()
	return dicti


# 
def create_mapping_from_fm_variant_to_annotation_info(ldsc_snp_annotation_dir, fm_variant_names, rsid_to_variantids):
	fm_variant_names_dicti = {}
	for variant_name in fm_variant_names:
		fm_variant_names_dicti[variant_name] = 1

	mapping = {}
	for chrom_num in range(1,23):
		filer = ldsc_snp_annotation_dir + 'baselineLD.' + str(chrom_num) + '.annot.gz'
		f = gzip.open(filer,'rt')
		head_count = 0
		for line in f:
			line = line.rstrip()
			data = line.split('\t')
			if head_count == 0:
				head_count = head_count  + 1
				anno_names = np.asarray(data[4:])
				continue
			rsid = data[2]
			variant_id1, variant_id2 = rsid_to_variantids[rsid]

			if variant_id1 in fm_variant_names_dicti:
				mapping[variant_id1] = np.asarray(data[4:]).astype(float)
			elif variant_id2 in fm_variant_names_dicti:
				mapping[variant_id2] = np.asarray(data[4:]).astype(float)

		f.close()

	return mapping, anno_names


def extract_anno_vec_for_variants(fm_variant_names, fm_variant_to_annotation_info, anno_iter):
	vec = []
	for variant_name in fm_variant_names:
		if variant_name not in fm_variant_to_annotation_info:
			vec.append(np.nan)
		else:
			anno_info = fm_variant_to_annotation_info[variant_name]
			vec.append(anno_info[anno_iter])
	return np.asarray(vec)

def run_variant_enrichment_analysis_and_print_to_output_file(output_file, anno_names, fm_variant_names, fm_variant_to_annotation_info, fm_variant_effects, fm_variant_mafs):
	t = open(output_file,'w')
	for anno_iter, anno_name in enumerate(anno_names):
		anno_vec = extract_anno_vec_for_variants(fm_variant_names, fm_variant_to_annotation_info, anno_iter)

		# Skip non binary anno
		if np.array_equal(np.unique(anno_vec[np.isnan(anno_vec)==False]), np.asarray([0.0,1.0])) == False:
			if len(np.unique(anno_vec[np.isnan(anno_vec)==False])) != 1:
				continue

		indices = (anno_vec == 1) & (fm_variant_mafs < .2)

		mean = np.mean(fm_variant_effects[indices])
		sem = np.std(fm_variant_effects[indices])/np.sqrt(len(fm_variant_effects[indices]))
		mean_lb = mean - (1.96*sem)
		mean_ub = mean + (1.96*sem)

		prop = np.sum(fm_variant_effects[indices] > 0.0)/len(fm_variant_effects[indices])
		se = np.sqrt(prop*(1-prop)/len(fm_variant_effects[indices]))
		prop_lb = prop - (1.96*sem)
		prop_ub = prop + (1.96*sem)


		tmp_indices =  (np.isnan(anno_vec) ==False)
		tmp_anno_vec = anno_vec[tmp_indices]

		yy =fm_variant_effects[tmp_indices]
		XX = np.ones((len(yy),5))
		XX[:,1] = tmp_anno_vec
		XX[:,2] = 1.0*(fm_variant_mafs[tmp_indices] < .05)
		XX[:,3] = 1.0*(fm_variant_mafs[tmp_indices] < .1)
		XX[:,4] = 1.0*(fm_variant_mafs[tmp_indices] < .2)

		model = sm.OLS(yy, XX).fit()

		pvalue = model.pvalues[1]

		#t.write(anno_name + '\t' + str(mean) + '\t' + str(mean_lb) + '\t' + str(mean_ub) + '\t' + str(pvalue) + '\n')
		t.write(anno_name + '\t' + str(prop) + '\t' + str(prop_lb) + '\t' + str(prop_ub) + '\t' + str(pvalue) + '\n')

	t.close()

	return

def create_mapping_from_gene_to_tss(gene_tss_file):
	f = open(gene_tss_file)
	head_count = 0
	dicti = {}
	for line in f:
		line = line.rstrip()
		data = line.split('\t')
		gene_id = data[3].split('.')[0]
		tss = int(data[1])
		chrom_string = data[0]
		if chrom_string == 'chrX' or chrom_string== 'chrY':
			continue
		if gene_id in dicti:
			pdb.set_trace()
		dicti[gene_id] = (chrom_string, tss)
	f.close()

	return dicti

def run_signed_variant_gene_enrichment_by_confident_loeuf(fm_variant_effects, fm_variant_mafs, fm_gene_ids, fm_variant_names, gene_to_loeuf_score, output_file, statistic='mean'):
	versions = ['low_loeuf', 'high_loeuf']
	if statistic == 'proportion_positive':
		print('LOEUF\tproportion_positive\tLB\tUB\tN_eqtls\taverage_MAF')
	for version in versions:
		effect_size_array = []
		maf_array = []
		for var_iter, variant_effect in enumerate(fm_variant_effects):
			maf = fm_variant_mafs[var_iter]
			gene_id = fm_gene_ids[var_iter].split('.')[0]
			variant_name = fm_variant_names[var_iter]
			if gene_id not in gene_to_loeuf_score:
				#print(gene_id)
				continue
			gene_info = gene_to_loeuf_score[gene_id]
			var_maf = fm_variant_mafs[var_iter]
			if var_maf > .1:
				continue


			if version == 'low_loeuf' and gene_info[0] > .5:
				continue
			if version == 'high_loeuf' and gene_info[3] < .75:
				continue


			#if np.isnan(gene_info[1]):
				#print('odd')
				#continue

			maf_array.append(var_maf)
			effect_size_array.append(variant_effect)

			print(variant_name + '\t' + gene_id + '\t' + str(variant_effect))
		pdb.set_trace()

		effect_size_array = np.asarray(effect_size_array)
		maf_array = np.asarray(maf_array)


		if statistic == 'mean':
			mean = np.mean(effect_size_array)
			sem = np.std(effect_size_array,ddof=1)/np.sqrt(len(effect_size_array))
			mean_lb = mean - (1.96*sem)
			mean_ub = mean + (1.96*sem)

			print(str(decile) + '\t' + str(mean) + '\t' + str(mean_lb) + '\t' + str(mean_ub) + '\t' + str(len(effect_size_array)) + '\t' + str(np.mean(maf_array)))
		elif statistic == 'proportion_positive':
			prop = np.sum(effect_size_array > 0.0)/len(effect_size_array)

			se = np.sqrt(prop*(1.0-prop)/len(effect_size_array))
			lb = prop - (1.96*se)
			ub = prop + (1.96*se)
			print(str(version) + '\t' + str(prop) + '\t' + str(lb) + '\t' + str(ub) + '\t' + str(len(effect_size_array)) + '\t' + str(np.mean(maf_array)))
			#pdb.set_trace()



def run_signed_variant_gene_enrichment_by_loeuf_decile(fm_variant_effects, fm_variant_mafs, fm_gene_ids, fm_variant_names, gene_to_loeuf_score, output_file, statistic='mean'):
	deciles = np.arange(0.0, 10.0)
	if statistic == 'proportion_positive':
		print('LOEUF\tproportion_positive\tLB\tUB\tN_eqtls\taverage_MAF')
	for decile in deciles:
		effect_size_array = []
		maf_array = []
		for var_iter, variant_effect in enumerate(fm_variant_effects):
			maf = fm_variant_mafs[var_iter]
			gene_id = fm_gene_ids[var_iter].split('.')[0]
			variant_name = fm_variant_names[var_iter]
			if gene_id not in gene_to_loeuf_score:
				#print(gene_id)
				continue
			gene_info = gene_to_loeuf_score[gene_id]
			var_maf = fm_variant_mafs[var_iter]
			if var_maf > .1:
				continue

			if gene_info[1] != decile:
				continue


			if np.isnan(gene_info[1]):
				print('odd')
				continue

			maf_array.append(var_maf)
			effect_size_array.append(variant_effect)

		effect_size_array = np.asarray(effect_size_array)
		maf_array = np.asarray(maf_array)


		if statistic == 'mean':
			mean = np.mean(effect_size_array)
			sem = np.std(effect_size_array,ddof=1)/np.sqrt(len(effect_size_array))
			mean_lb = mean - (1.96*sem)
			mean_ub = mean + (1.96*sem)

			print(str(decile) + '\t' + str(mean) + '\t' + str(mean_lb) + '\t' + str(mean_ub) + '\t' + str(len(effect_size_array)) + '\t' + str(np.mean(maf_array)))
		elif statistic == 'proportion_positive':
			prop = np.sum(effect_size_array > 0.0)/len(effect_size_array)

			se = np.sqrt(prop*(1.0-prop)/len(effect_size_array))
			lb = prop - (1.96*se)
			ub = prop + (1.96*se)
			print(str(decile) + '\t' + str(prop) + '\t' + str(lb) + '\t' + str(ub) + '\t' + str(len(effect_size_array)) + '\t' + str(np.mean(maf_array)))

def run_signed_variant_gene_enrichment_by_tss_distance(fm_variant_effects, fm_variant_mafs, fm_gene_ids, fm_variant_names, gene_to_tss_mapping, output_file):
	distance_thresholds = np.asarray([100, 500, 1000, 5000, 10000, 50000, 100000, 500000, 1000000])
	for distance in distance_thresholds:
		effect_size_array = []
		for var_iter, variant_effect in enumerate(fm_variant_effects):
			maf = fm_variant_mafs[var_iter]
			gene_id = fm_gene_ids[var_iter].split('.')[0]
			variant_name = fm_variant_names[var_iter]
			if gene_id not in gene_to_tss_mapping:
				#print(gene_id)
				continue
			gene_tss_info = gene_to_tss_mapping[gene_id]
			variant_info = variant_name.split('_')
			variant_chrom = variant_info[0]
			variant_pos = int(variant_info[1])
			gene_chrom = gene_tss_info[0]
			gene_pos = gene_tss_info[1]
			var_maf = fm_variant_mafs[var_iter]
			if var_maf > .2:
				continue
			if variant_chrom != gene_chrom:
				print('assumptineornrornr')
				continue
			abs_dist = np.abs(gene_pos - variant_pos)
			if abs_dist > distance:
				continue
			effect_size_array.append(variant_effect)
		effect_size_array = np.asarray(effect_size_array)

		mean = np.mean(effect_size_array)
		sem = np.std(effect_size_array,ddof=1)/np.sqrt(len(effect_size_array))
		mean_lb = mean - (1.96*sem)
		mean_ub = mean + (1.96*sem)

		print(str(distance) + '\t' + str(mean) + '\t' + str(mean_lb) + '\t' + str(mean_ub) + '\t' + str(len(effect_size_array)))
	return

def create_mapping_from_gene_to_loeuf_score(gene_constraint_file):
	dicti = {}
	head_count = 0

	f = open(gene_constraint_file)
	for line in f:
		line = line.rstrip()
		data = line.split('\t')
		if head_count == 0:
			head_count = head_count + 1
			header = np.asarray(data)
			continue
		gene_id = data[1]
		if gene_id.startswith('ENSG') == False:
			continue
		cannonical = data[3]
		if cannonical == 'false':
			continue
		if data[22] == 'NA':
			loeuf_score = np.nan
		else:
			loeuf_score = float(data[22])
		if data[24] != 'NA':
			loeuf_decile = float(data[24])
		else:
			loeuf_decile = np.nan
		if data[16] != 'NA':
			mean_loeuf = float(data[16])
		else:
			mean_loeuf = np.nan


		if data[21] == 'NA':
			loeuf_lower = np.nan
		else:
			loeuf_lower = float(data[21])

		if gene_id in dicti:
			print('error')
			pdb.set_trace()
		dicti[gene_id] = (loeuf_score, loeuf_decile, mean_loeuf, loeuf_lower)

	return dicti


######################
# Command line args
######################
output_stem = sys.argv[1]
tissue = sys.argv[2]
processed_fm_eqtl_output_file = sys.argv[3]
ldsc_snp_annotation_dir = sys.argv[4]
genotype_dir = sys.argv[5]
gene_tss_file = sys.argv[6]
gene_constraint_file = sys.argv[7]


# Extract fine-mapped variant info
fm_variant_names, fm_variant_effects, fm_variant_mafs, fm_gene_ids = extract_fine_mapped_variant_info(processed_fm_eqtl_output_file, tissue)


# Create mapping from gene to LOEUF score
gene_to_loeuf_score = create_mapping_from_gene_to_loeuf_score(gene_constraint_file)
run_signed_variant_gene_enrichment_by_loeuf_decile(fm_variant_effects, fm_variant_mafs, fm_gene_ids, fm_variant_names, gene_to_loeuf_score, output_stem + 'loeuf_decile_signed_enrichments.txt', statistic='proportion_positive')
run_signed_variant_gene_enrichment_by_confident_loeuf(fm_variant_effects, fm_variant_mafs, fm_gene_ids, fm_variant_names, gene_to_loeuf_score, output_stem + 'loeuf_decile_signed_enrichments.txt', statistic='proportion_positive')



'''
# Create mapping from gene to tss
gene_to_tss_mapping = create_mapping_from_gene_to_tss(gene_tss_file)

print(len(fm_variant_names))

run_signed_variant_gene_enrichment_by_tss_distance(fm_variant_effects, fm_variant_mafs, fm_gene_ids, fm_variant_names, gene_to_tss_mapping, output_stem + 'dist_to_tss_signed_enrichments.txt')
'''



# Now create mapping from rsid to variant id
rsid_to_variantid = create_mapping_from_rsid_to_variant_id(genotype_dir)

# Now create mapping from fm variant to annotation info
fm_variant_to_annotation_info, anno_names = create_mapping_from_fm_variant_to_annotation_info(ldsc_snp_annotation_dir, fm_variant_names, rsid_to_variantid)
#run_variant_enrichment_analysis_and_print_to_output_file(output_stem + 'baselineLD_variant_enrichments.txt', anno_names, fm_variant_names, fm_variant_to_annotation_info, fm_variant_effects, fm_variant_mafs)



'''
af_cutoffs = [.05, .15, .25, .35, .5]
print('\n')
print('maf_threshold\tmean_effect\tmean_effect_lb\tmean_effect_ub\tn_eqtls')
prev_af_cutoff = None
for af_cutoff in af_cutoffs:
	if prev_af_cutoff == None:
		indices = fm_variant_mafs < af_cutoff
	else:
		indices = (fm_variant_mafs < af_cutoff) & (fm_variant_mafs >= prev_af_cutoff)

	meany = np.mean(fm_variant_effects[indices])

	se = np.std(fm_variant_effects[indices], ddof=1)/np.sqrt(len(fm_variant_effects[indices]))
	lb = meany - (1.96*se)
	ub = meany + (1.96*se)

	print(str(af_cutoff) + '\t' + str(meany) + '\t' + str(lb) + '\t' + str(ub) + '\t' + str(len(fm_variant_effects[indices])))

	prev_af_cutoff = af_cutoff


af_cutoffs = [.01, .05, .15, .25, .4, .5]
print('\n')
print('maf_threshold\tproportion_positive\tproportion_positive_lb\tproportion_positive_ub\tn_eqtls')
prev_af_cutoff = None
for af_cutoff in af_cutoffs:
	if prev_af_cutoff == None:
		indices = fm_variant_mafs < af_cutoff
	else:
		indices = (fm_variant_mafs < af_cutoff) & (fm_variant_mafs >= prev_af_cutoff)

	prop = np.sum(fm_variant_effects[indices] > 0.0)/len(fm_variant_effects[indices])

	se = np.sqrt(prop*(1.0-prop)/len(fm_variant_effects[indices]))
	lb = prop - (1.96*se)
	ub = prop + (1.96*se)

	print(str(af_cutoff) + '\t' + str(prop) + '\t' + str(lb) + '\t' + str(ub) + '\t' + str(len(fm_variant_effects[indices])))

	prev_af_cutoff = af_cutoff

'''


'''
for anno_iter, anno_name in enumerate(anno_names):
	anno_vec = extract_anno_vec_for_variants(fm_variant_names, fm_variant_to_annotation_info, anno_iter)

	# Skip non binary anno
	if np.array_equal(np.unique(anno_vec[np.isnan(anno_vec)==False]), np.asarray([0.0,1.0])) == False:
		if len(np.unique(anno_vec[np.isnan(anno_vec)==False])) != 1:
			continue

	indices = (anno_vec == 1) & (fm_variant_mafs < .025)

	mean = np.mean(fm_variant_effects[indices])
	sem = np.std(fm_variant_effects[indices])/np.sqrt(len(fm_variant_effects[indices]))
	mean_lb = mean - (1.96*sem)
	mean_ub = mean + (1.96*sem)


	tmp_indices = (fm_variant_mafs < .025) & (np.isnan(anno_vec) ==False)
	tmp_anno_vec = anno_vec[tmp_indices]

	yy =fm_variant_effects[tmp_indices]
	XX = np.ones((len(yy),2))
	XX[:,1] = tmp_anno_vec

	model = sm.OLS(yy, XX).fit()

	pvalue = model.pvalues[1]

	print(anno_name + '\t' + str(mean) + '\t' + str(mean_lb) + '\t' + str(mean_ub) + '\t' + str(pvalue))

pdb.set_trace()
'''




