# snp_autoSVD args
thr_r2 = 0.2
size = 100 / thr_r2  # 500 if thr_r2 == 0.2
min_maf = 0.01  # used also to write a filtered SNP file in the output directory
min_mac = 5  # minimum minor allele count - used with min_maf to write the filtered SNP file and in snp_autoSVD (default there is 10)
