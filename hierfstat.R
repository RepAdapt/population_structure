##########################################################
#
# Run hierfstat on thinned SNP set when there are discrete populations.
#
# Usage
# -----
# cd <output_directory>
# Rscript hierfstat.R thinned_geno_file samples_file samp_to_pop_file
#
# Parameters
# ----------
# thinned_geno_file : Path
#     .geno format - one line per SNP, one character per individual (0/1/2 ALT allele count, 9 = missing)
#     written by LEA_smnf_impute.R with a matching prefix_snps.txt file (CHROM, POS, ID) in the same directory
#     genotypes are converted to hierfstat genotype codes (11/12/22), missing genotypes to NA
# samples_file : Path
#     one sample name per line, in the order of individuals in thinned_geno_file (basename_samples.txt)
# samp_to_pop_file : Path
#     tab-separated datatable with two columns (arbitrarily named) 
#         - first column is sample ID - every sample in samples_file must be present
#         - second column is population ID (must be numeric ≥ 1)
#
# Notes
# -----
# - if run manually, direct output to a file : Rscript hierfstat.R thinned_geno_file samples_file samp_to_pop_file > output
#     - the output text should be pretty mimal and most stats are printed
#
# Outline
# -------
# 1. GET INPUT ARGUMENTS
# 2. ADD IN SNP AND SAMPLE NAMES
# 3. CALCULATE BASIC STATS
# 4. CALCULATE PAIRWISE FST
# 5. CALCULATE AVERAGED STATS
#
##########################################################

library(hierfstat)

# 1. GET INPUT ARGUMENTS
args = commandArgs(trailingOnly=TRUE)
if (length(args) != 3) {
  stop("Usage: hierfstat.R <thinned_geno_file> <samples_file> <samp_to_pop_file>")
}
thinned_geno_file <- args[1]
samples_file <- args[2]
samp_to_pop_file <- args[3]

## metadata
name <- sub("\\.geno$", "", basename(thinned_geno_file), perl = TRUE)
snps_file <- file.path(dirname(thinned_geno_file), sprintf('%s_snps.txt', name))  # written by LEA_smnf_impute.R

## read in data - individuals x SNPs, in chunks of snps
samples <- readLines(samples_file)
snp_ids <- read.table(snps_file, header=T, sep='\t', colClasses='character', comment.char='')$ID
con <- file(thinned_geno_file, 'r')
geno_list <- list()
repeat {
    lines <- readLines(con, n = max(1, floor(5e7 / length(samples))))
    if (length(lines) == 0) break
    stopifnot(all(nchar(lines) == length(samples)))  # assert one genotype for each individual on each line
    geno_list[[length(geno_list) + 1]] <- matrix(as.integer(charToRaw(paste(lines, collapse = ''))) - 48L, nrow = length(samples))
}
close(con)
geno <- do.call(cbind, geno_list)
rm(geno_list)
stopifnot(ncol(geno) == length(snp_ids))  # assert one line of snp info for each snp
geno[geno == 9] <- NA  # missing genotypes
thinned_snps <- as.data.frame(geno)
rm(geno)
colnames(thinned_snps) <- snp_ids
rownames(thinned_snps) <- samples

## convert allele counts (0/1/2) to hierfstat genotype codes (11/12/22) - otherwise hierfstat reads eg 2 as alleles 0 and 2 (a heterozygote)
stopifnot(all(as.matrix(thinned_snps) %in% c(0:2, NA)))  # assert allele counts
geno_codes <- c(11, 12, 22)
thinned_snps[] <- lapply(thinned_snps, function(x) geno_codes[x + 1])

samp_to_pop <- read.table(samp_to_pop_file, header=T)
stopifnot(is.numeric(samp_to_pop[ ,2]))  # assert numeric pop IDs
stopifnot(all(rownames(thinned_snps) %in% samp_to_pop[ ,1]))  # assert samp names present
samp_idx <- match(rownames(thinned_snps), samp_to_pop[, 1])
samp_to_pop <- samp_to_pop[samp_idx[!is.na(samp_idx)],  , drop = FALSE]  # reorder, given samp names in samp_to_pop
stopifnot(all(samp_to_pop[ ,1] == rownames(thinned_snps)))  # assert sample order and full sample name set



# 2. ADD IN SNP AND SAMPLE NAMES
snp_data <- data.frame(pop=samp_to_pop[,2], thinned_snps, check.names=FALSE)


# 3. CALCULATE BASIC STATS
cat(sprintf('\nINFO [%s] calculating hierfstat basic stats', Sys.time()))
stats <- basic.stats(snp_data)

cat(sprintf('\nINFO [%s] overall stats \n', Sys.time()))
print( data.frame(stats$overall))

stats_file <- sprintf('%s_hierfstat_overall_stats.txt', name)
write.table(data.frame(stats$overall), stats_file)
cat(sprintf('\nINFO [%s] basic hierfstat stats saved to: %s\n', Sys.time(), stats_file))


# 4. CALCULATE PAIRWISE FST
cat(sprintf('\nINFO [%s] running hierfstat pairwise FST\n', Sys.time()))
pw_fst <- pairwise.WCfst(snp_data)
cat(sprintf('\nINFO [%s] pairwise FST:\n', Sys.time()))
print(pw_fst)

pw_file <- sprintf('%s_hierfstat_pw_fst.txt', name)
write.table(pw_fst, pw_file, sep='\t', row.names=TRUE, col.names=TRUE)
cat(sprintf('\nINFO [%s] saved pairwise FST to : %s\n', Sys.time(), pw_file))


# 5. CALCULATE AVERAGED STATS
cat(sprintf('\nINFO [%s] calculating hierfstat averaged stats\n', Sys.time()))
mean_Ho  <- colMeans(stats$Ho,  na.rm = TRUE)
mean_Hs  <- colMeans(stats$Hs,  na.rm = TRUE)
mean_Fis <- colMeans(stats$Fis, na.rm = TRUE)

cat(sprintf('\nINFO [%s] mean_Ho :\n', Sys.time()))
print(mean_Ho)

cat(sprintf('\nINFO [%s] mean_Hs\n', Sys.time()))
print(mean_Hs)

cat(sprintf('\nINFO [%s] mean_Fis\n', Sys.time()))
print(mean_Fis)

mean_data <- cbind(mean_Ho, mean_Hs, mean_Fis)
mean_file <- sprintf('%s_hierfstat_mean_Ho_Hs_Fis.txt', name)
write.table(mean_data, mean_file, sep='\t', row.names=TRUE, col.names=TRUE)
cat(sprintf('\nINFO [%s] wrote averaged stats to: %s\n', Sys.time(), mean_file))

print('DONE!')
