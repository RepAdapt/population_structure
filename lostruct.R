#############################################################################################
#
# Run lostruct on full set of imputed + maf-filtered snps.
#
# Usage
# -----
# cd <output_directory>
# Rscript lostruct.R imputed_maf_filt_snp_file
# 
# Parameters
# ----------
# imputed_snp_file : Path
#    path to full snp data set (imputed, maf-filtered, but not thinned)
#    tab-separated datatable (.txt) with rows for individuals and columns for SNPs
#
# Notes
# -----
# - local PCA is run in windows of 1000 SNPs within each chromosome - SNPs after the last full window of a chromosome are not used
# - chromosome and position of each SNP are read from basename_snp_info.txt (written by LEA_smnf_impute.R)
#     in the same directory as imputed_snp_file
# - MDS coordinates are saved with the chromosome and start/end positions of each window
#
#############################################################################################
library(lostruct)

# GET INPUT ARGUMENTS
args = commandArgs(trailingOnly=TRUE)
if (length(args) != 1) {
  stop("Usage: lostruct.R <imputed_maf_filt_snp_file>")
}
snp_file <- args[1]
name <- sub("\\.(lfmm|txt)$", "", basename(snp_file), perl = TRUE)
snp_info_file <- file.path(dirname(snp_file), sprintf('%s_snp_info.txt', name))  # written by LEA_smnf_impute.R
win <- 1000  # number of SNPs per window

## read in data
cat(sprintf('\nINFO [%s] reading in SNPs\n', Sys.time()))
snps <- t(as.matrix(read.table(snp_file, header=T)))  # transpose so inds are columns and snps are rows
snp_info <- read.table(snp_info_file, header=T, colClasses=c(CHROM='character'))  # CHROM, POS, ID
stopifnot(nrow(snp_info) == nrow(snps))  # assert one row of snp info for each snp

# RUN LOSTRUCT
cat(sprintf('\nINFO [%s] calculating eigen windows within each chromosome\n', Sys.time()))
ew_list <- list()
region_list <- list()
for (chrom in unique(snp_info$CHROM)) {
    idx <- which(snp_info$CHROM == chrom)
    n_win <- floor(length(idx) / win)
    if (n_win == 0) next  # fewer than win SNPs on this chromosome
    ew_list[[chrom]] <- eigen_windows(snps[idx, , drop=FALSE], win = win, k = 2)
    win_starts <- idx[(seq_len(n_win) - 1) * win + 1]
    win_ends <- idx[seq_len(n_win) * win]
    region_list[[chrom]] <- data.frame(CHROM=chrom, START=snp_info$POS[win_starts], END=snp_info$POS[win_ends])
}
stopifnot(length(ew_list) > 0)  # assert at least one chromosome has >= win SNPs
ew <- do.call(rbind, ew_list)
attr(ew, 'npc') <- 2  # rbind drops this attribute, which pc_dist uses
regions <- do.call(rbind, region_list)
cat(sprintf('\nINFO [%s] %s windows across %s chromosomes\n', Sys.time(), nrow(regions), length(ew_list)))

cat(sprintf('\nINFO [%s] calculating distance matrix\n', Sys.time()))
dist_mat <- pc_dist(ew)

cat(sprintf('\nINFO [%s] running multidimensional scaling\n', Sys.time()))
fit2d <- cmdscale(dist_mat, eig = TRUE, k = 2)

mds_fig_file <- sprintf('%s_mds_plot.pdf', name)
pdf(mds_fig_file, height=4, width=8)
plot(fit2d$points, xlab = "Coordinate 1", ylab = "Coordinate 2", col=rainbow(1.2 * nrow(dist_mat)) )
dev.off()
cat(sprintf('\nINFO [%s] saved MDS plot to: %s\n', Sys.time(), mds_fig_file))

mds_file <- sprintf('%s_mds_points.txt', name)
mds_points <- data.frame(regions, MDS1=fit2d$points[, 1], MDS2=fit2d$points[, 2])
write.table(mds_points, mds_file, sep='\t', row.names=FALSE, col.names=TRUE, quote=FALSE)
cat(sprintf('\nINFO [%s] saved MDS data to: %s\n', Sys.time(), mds_file))

print('DONE!')
