# snp_autoSVD args
thr_r2 = 0.2
size = 100 / thr_r2  # 500 if thr_r2 == 0.2
min_maf = 0.01  # used also to write a filtered SNP file in the output directory
min_mac = 5  # minimum minor allele count - used in PopStruct_01_filter_vcf.py, to filter imputed SNPs, and in snp_autoSVD (default there is 10)

# snp subset used to choose K and estimate ancestry for imputation (select_snp_subset.py)
subset_snps = 1e6  # maximum number of snps in the subset
subset_max_genotypes = 5e8  # the subset is also limited to subset_max_genotypes / n_samples snps
seed = 42  # random seed for the snp subset and for filling missing genotypes before estimating genotype frequencies

# imputation (LEA_smnf_impute.R)
batch_genotypes = 2e7  # snps are imputed in batches of batch_genotypes / n_samples snps - memory scales with this
