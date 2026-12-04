####################
#
# Impute and thin filtered SNPs from an input VCF file.
#
# Usage
# -----
# conda activate lea_bigsnpr
# Rscript LEA_smnf_impute.R vcf_path output_path cpus
#
# Parameters
# ----------
# vcf : Path
#     path to unzipped filtered vcf (basename.vcf) - the basename will be used to prefix output files
#     vcf is assumed to be filtered according to PopStruct_01_filter_vcf.py
#         - remove SNPs with > 10% missing data across individuals
# output_path : Path
#     Where to save output
# threads : int
#     the number of cpus for parallelization of snmf function
# 
# Notes
# -----
# - if run manually, direct output to a file : Rscript LEA_smnf_impute.R vcf_path output_path cpus > output
# - after running, cat either the slurm.out file or manually created output file for useful information:
#     cat output | grep INFO
# - admixture figures are available for before and after thinning
# - this script will explore K up to 12 - if this needs adjustment, the colors in make_ancestry_plot also need to be updated
# - sample names are read from the vcf header, and the chromosome, position, and ID of each snp from the basename.vcfsnp
#     file written by LEA::vcf2geno (same order as the .geno file) - chromosome names are kept as in the vcf, and snps
#     without an ID (.) are named CHROM:POS
# - the .lfmm file is written from the .geno file by write_lfmm() instead of LEA::geno2lfmm, and the thinned snps are
#     written in .geno format with LEA::write.geno so that LEA::snmf does not convert them with LEA::lfmm2geno
#     - LEA::geno2lfmm and LEA::lfmm2geno index individuals x snps with a 32-bit integer - for more than 2147483647
#       genotypes they fail, or write a wrong file without an error
# - the thinned snps are saved with and without imputation (basename_imputed_maf-filtered_thinned.txt and
#     basename_maf-filtered_thinned_unimputed.txt) - both are used by hierfstat.R
# 
# Assumed
# -------
# LEA_config.R
#    this file contains adjustable variables for input to snp_autoSVD (thr_r2, size, min_maf, min_mac)
#    min_maf and min_mac are also used to filter imputed loci before snp_autoSVD
#
# After running
# -------------
# double check the ce_vs_k.pdf figure for input snps (k used for imputation) and imputed/maf-filtered/thinned snps (k used for ancestry proportions)
#
# Outline
# -------
# 1. GET INPUT ARGUMENTS, METADATA, AND FUNCTIONS
# 2. CONVERT VCF TO GENO FILE, THEN TO LFMM
# 3. RUN SNMF - PLOT ANCESTRY PROPORTIONS
# 4. IMPUTE, FILTER MAF AND MAC (FULL SNP DATASET)
# 5. BIGSNPR
# 6. ESTIMATE PCs FOR THINNED SNP DATA
# 7. ISOLATE THINNED SNP SET - PLOT AND SAVE ANCESTRY PROPORTIONS
# 8. ADMIXTURE ANALYSIS ON THINNED SNP DATASET
#
####################

library(LEA)
library(bigsnpr)
library(ggplot2)

print(sessionInfo())

# 1. GET INPUT ARGUMENTS, METADATA, AND FUNCTIONS
args = commandArgs(trailingOnly=TRUE)
if (length(args) != 3) {
  stop("Usage: LEA_smnf_impute.R <input.vcf> <output_path> <cpus>")
}
vcf <- args[1]
output_path <- args[2]
cpus <- as.integer(args[3])
setwd(output_path)

source(sprintf('%s/pop_struct/LEA_config.R', Sys.getenv('HOME')))  # args for snp_autoSVD and snmf

cat(sprintf('\nINFO [%s] vcf = %s\n', Sys.time(), vcf))

## set global vars
name <- sub("\\.(vcf|vcf\\.gz)$", "", basename(vcf), perl = TRUE)

## metadata - sample names from the vcf header
con <- file(vcf, 'r')
repeat {
    line <- readLines(con, n = 1)
    stopifnot(length(line) == 1)  # assert the #CHROM header line was found
    if (startsWith(line, '#CHROM')) break
}
close(con)
samples <- strsplit(line, '\t')[[1]][-(1:9)]
cat(sprintf('\nINFO [%s] %s samples\n', Sys.time(), length(samples)))

## functions
write_lfmm <- function(geno_file, lfmm_file, n_samples, n_snps){
    ################################################################################################
    # 
    # Write data in .geno format to .lfmm format (replaces LEA::geno2lfmm).
    #
    # Parameters
    # ----------
    # geno_file : path
    #    path to data in .geno format - one line per snp, one character per individual (0/1/2/9)
    # lfmm_file : path
    #    path to write data in .lfmm format - one line per individual, genotypes separated by spaces
    # n_samples : int
    #    number of individuals in geno_file
    # n_snps : int
    #    number of snps (lines) in geno_file
    # 
    # Notes
    # -----
    # - LEA::geno2lfmm indexes individuals x snps with a 32-bit integer - for more than 2147483647 genotypes it fails,
    #   or writes a wrong lfmm file without an error
    # - output is the same format as LEA::geno2lfmm (write_data_int in LEA src/io/io_data_int.c)
    # - genotypes are held in memory as one byte each (n_samples x n_snps bytes)
    ################################################################################################
    ## read genotypes - individuals x snps
    geno <- raw(n_samples * n_snps)
    dim(geno) <- c(n_samples, n_snps)
    batch_size <- max(1, floor(5e7 / n_samples))  # number of lines read at a time
    con <- file(geno_file, 'r')
    n_read <- 0
    repeat {
        lines <- readLines(con, n = batch_size)
        if (length(lines) == 0) break
        stopifnot(all(nchar(lines) == n_samples))  # assert one genotype for each individual on each line
        stopifnot(n_read + length(lines) <= n_snps)  # assert no more lines than snps
        geno[, n_read + seq_along(lines)] <- charToRaw(paste(lines, collapse = ''))
        n_read <- n_read + length(lines)
    }
    close(con)
    stopifnot(n_read == n_snps)  # assert one line for each snp

    ## write one line per individual
    con <- file(lfmm_file, 'wb')
    line <- rep(charToRaw(' '), 2 * n_snps)
    line[2 * n_snps] <- charToRaw('\n')
    geno_idx <- seq(1, 2 * n_snps, 2)
    for (i in seq_len(n_samples)) {
        line[geno_idx] <- geno[i, ]
        writeBin(line, con)
    }
    close(con)
}


read_geno_snps <- function(geno_file, idx, n_samples){
    ################################################################################################
    # 
    # Read the genotypes of some snps from a .geno file.
    #
    # Parameters
    # ----------
    # geno_file : path
    #    path to data in .geno format - one line per snp, one character per individual (0/1/2/9)
    # idx : vector
    #    line numbers (1-based) of the snps to read
    # n_samples : int
    #    number of individuals in geno_file
    # 
    # Returns
    # -------
    # matrix
    #    individuals x snps integer matrix (0/1/2/9), columns in the order of idx
    ################################################################################################
    sorted_idx <- sort(unique(idx))
    geno <- matrix(0L, n_samples, length(sorted_idx))
    batch_size <- max(1, floor(5e7 / n_samples))  # number of lines read at a time
    con <- file(geno_file, 'r')
    offset <- 0
    repeat {
        lines <- readLines(con, n = batch_size)
        if (length(lines) == 0) break
        # positions of sorted_idx within this batch
        lo <- findInterval(offset, sorted_idx) + 1
        hi <- findInterval(offset + length(lines), sorted_idx)
        if (hi >= lo) {
            batch_lines <- lines[sorted_idx[lo:hi] - offset]
            stopifnot(all(nchar(batch_lines) == n_samples))  # assert one genotype for each individual on each line
            geno[, lo:hi] <- as.integer(charToRaw(paste(batch_lines, collapse = ''))) - 48L
        }
        offset <- offset + length(lines)
    }
    close(con)
    stopifnot(offset >= max(sorted_idx))  # assert all snps were read

    geno[, match(idx, sorted_idx), drop = FALSE]
}


choose_k <- function(LFMM_file, Kvals=1:12, reps=10, project="new", CPU=1){
    ################################################################################################
    # 
    # Estimate individual ancestry coefficients and ancestral allele frequencies.
    #
    # Parameters
    # ----------
    # LFMM_file : path
    #    path to data in .lfmm format
    # Kvals : vector
    #    vector of k values to evaluate
    # reps : int
    #    An integer corresponding with the number of repetitions for each value of ‘K’.
    # project : str
    #    if 'new' - current project is removed and a new one is created to store the result
    # 
    # Returns
    # -------
    # list 
    #    a list with the following 1) snmfProject class object, bestK (int), best_run_idx (int)
    ################################################################################################
    proj <- snmf(LFMM_file, K = Kvals, repetitions = reps, entropy = TRUE, project = project, CPU=CPU)
    
    # choose K
    cat(sprintf('\nINFO [%s] choosing K\n', Sys.time()))
    ce_mat <- sapply(Kvals, function(k) cross.entropy(proj, K = k))
    ce_med <- apply(ce_mat, 2, median)
    
    bestK <- Kvals[which.min(ce_med)]
    run_ce <- cross.entropy(proj, K = bestK)
    best_run_idx <- which.min(run_ce)
    
    cat(sprintf("INFO [%s] best K = %s (run %s)\n", Sys.time(), bestK, best_run_idx))

    # make figure of ce vs k
    colnames(ce_mat) <- Kvals
    figname <- sprintf('%s_ce_vs_k.pdf', strsplit(LFMM_file, '.lfmm')[[1]])

    df <- stack(as.data.frame(ce_mat))
    lev <- levels(df$ind)

    pdf(figname)
    p <- ggplot(df, aes(ind, values, color = ind == lev[bestK])) +
        geom_boxplot(fill = NA, size = 0.6, outlier.shape = 16, key_glyph = "point") +
        scale_color_manual(
            values = c(`FALSE` = "grey70", `TRUE` = "black"),
            breaks = "TRUE",
            labels = "lowest cross-entropy median",
            name = NULL
        ) +
        guides(color = guide_legend(override.aes = list(shape = 15, size = 5))) +
        labs(x = "K", y = "Cross\nEntropy") +
        theme_bw() +
        theme(
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            legend.position = c(0.98, 0.98),
            legend.justification = c("right", "top"),
            legend.background = element_rect(fill = "white", colour = NA),
            legend.key = element_rect(fill = "white", colour = NA),
            axis.title.y = element_text(angle = 0, vjust = 0.5)  # <-- horizontal y title
        )
    print(p)
    dev.off()
    cat(sprintf("INFO [%s] CE vs K figure saved to: %s\n", Sys.time(), figname))
    
    return(list(proj = proj, bestK = bestK, best_run_idx = best_run_idx))
}

make_ancestry_plot <- function(file_basename, proj, K, run){
    #################################################################
    #
    # Create a color blind-friendly ancestry plot from snmf output
    #
    # Parameters
    # ----------
    # filename : /path/to/save.pdf
    # proj : snmfProject class object
    # K : best K determined from cross-entropy
    # run : best run index where the best K was determined
    #################################################################
    colors <- c("#56B4E9", "#ECE237", "#949494", "#FBAFF6", "#CA9161", "#CC78BC",
                "#D55E00", "#029E73", "#DE8F05", "#0373B2", "black", "white")

    filename <- sprintf("%s.pdf", file_basename)
    pdf(filename, height=4, width=8)
    barchart(
        proj,
        K = K,
        run = run,
        border = NA,
        space = 0,
        col = colors,
        xlab = "Individuals",
        ylab = "Ancestry proportions",
        main = sprintf("Ancestry matrix\n%s", file_basename)
    ) -> bp
    dev.off()
    cat(sprintf('\nINFO [%s] ancestry pdf saved to: %s\n', Sys.time(), filename))
}

                     
# 2. CONVERT VCF TO GENO FILE, THEN TO LFMM
cat(sprintf('\nINFO [%s] converting vcf to lfmm\n', Sys.time()))
geno_file = sprintf("%s.geno", name)
lfmm_file = sprintf("%s.lfmm", name)

vcf2geno(vcf, geno_file)

## chromosome, position, and ID of each snp - basename.vcfsnp has the first 9 columns of the vcf for each line of the .geno file
snps <- scan(
    sprintf("%s.vcfsnp", name),
    what = list(CHROM = '', POS = 0, ID = '', NULL, NULL, NULL, NULL, NULL, NULL),
    quiet = TRUE
)
snps <- data.frame(CHROM = snps$CHROM, POS = snps$POS, ID = snps$ID, stringsAsFactors = FALSE)
snps$ID[snps$ID == '.'] <- paste(snps$CHROM, snps$POS, sep = ':')[snps$ID == '.']  # name snps without an ID CHROM:POS
cat(sprintf('\nINFO [%s] %s snps\n', Sys.time(), nrow(snps)))

write_lfmm(geno_file, lfmm_file, length(samples), nrow(snps))


# 3. RUN SNMF - PLOT ANCESTRY PROPORTIONS
cat(sprintf('\nINFO [%s] running snmf on unimputed snps\n', Sys.time()))
proj_and_best_k_results <- choose_k(lfmm_file, project='new', CPU=cpus)
make_ancestry_plot(
    file_basename = sprintf('%s_ancestry_unimputed', name),
    proj = proj_and_best_k_results$proj,
    K = proj_and_best_k_results$bestK,
    run = proj_and_best_k_results$best_run_idx
)


# 4. IMPUTE, FILTER MAF AND MAC (FULL SNP DATASET)
cat(sprintf('\nINFO [%s] imputing snps\n', Sys.time()))
x <- impute(  # returns NULL
    object = proj_and_best_k_results$proj,
    K = proj_and_best_k_results$bestK,
    run = proj_and_best_k_results$best_run_idx,
    input.file = lfmm_file
)

## rename output
imputed_file = sprintf("%s_imputed.lfmm", name)
cat(sprintf('\nINFO [%s] renaming imputed output file: %s\n', Sys.time(), imputed_file))
file.rename(
    sprintf("%s.lfmm_imputed.lfmm", name),
    imputed_file
)

## filter for MAF and MAC and save
X <- read.lfmm(imputed_file)
stopifnot(nrow(X) == length(samples), ncol(X) == nrow(snps))  # assert data matches metadata
row.names(X) <- samples    # add sample names to rows of X
colnames(X) <- snps$ID     # add locus names to cols of X
stopifnot(sum(is.na(X)) == 0)  # check nothing is NA
stopifnot(all(X %in% 0:2))     # check good genotypes

af <- colMeans(X, na.rm = TRUE) / 2
ac <- colSums(X)  # count of the allele coded as 1 in .lfmm
mac <- pmin(ac, 2 * nrow(X) - ac)  # minor allele count - imputation fills missing calls only, so this is >= the observed MAC
keep_loci <- af >= min_maf & af <= (1 - min_maf) & mac >= min_mac  # min_maf and min_mac sourced from LEA_config.R
cat(sprintf('\nINFO [%s] kept %s of %s loci with MAF >= %s and MAC >= %s\n', Sys.time(), sum(keep_loci), length(keep_loci), min_maf, min_mac))
X_filtered <- X[, keep_loci]
rm(X)  # avoid accidental re-use
filtered_file <- sprintf("%s_imputed_maf-filtered.txt", name)
write.table(X_filtered, filtered_file, sep='\t', row.names=TRUE, col.names=TRUE)
cat(sprintf('\nINFO [%s] wrote full snp data file to: %s\n', Sys.time(), filtered_file))

## save chromosome and position of filtered loci (same order as columns of filtered_file)
filtered_snps <- snps[keep_loci, ]  # same row order as columns of X_filtered
snp_info <- filtered_snps
snp_info_file <- sprintf("%s_imputed_maf-filtered_snp_info.txt", name)
write.table(snp_info, snp_info_file, sep='\t', row.names=FALSE, col.names=TRUE, quote=FALSE)
cat(sprintf('\nINFO [%s] wrote chromosome and position of filtered loci to: %s\n', Sys.time(), snp_info_file))


# 5. BIGSNPR
cat(sprintf('\nINFO [%s] starting bigsnpr\n', Sys.time()))

## create big snp class object
bk <- sprintf("%s_imputed_maf-filtered", name)
if (file.exists(sprintf('%s.bk', bk))){
    # avoid error about an existing backing file
    null <- file.remove(sprintf('%s.bk', bk))
}
G <- bigstatsr::FBM.code256(nrow(X_filtered), ncol(X_filtered), backingfile = bk, code = CODE_IMPUTE_PRED)
G[] <- X_filtered

## run snp_autoSVD on imputed data
cat(sprintf('\nINFO [%s] running snp_autoSVD on full snp data\n', Sys.time()))
big_svd <- snp_autoSVD(
    G,
    infos.chr=filtered_snps$CHROM,
    infos.pos=filtered_snps$POS,
    thr.r2=thr_r2,        # sourced from LEA_config.R
    size=size,            # sourced from LEA_config.R
    min.maf=min_maf,      # sourced from LEA_config.R - redundant with MAF/MAC filtering of imputed loci
    min.mac=min_mac,      # sourced from LEA_config.R - redundant with MAF/MAC filtering of imputed loci (default here is 10)
    #roll.size=10,  # sourced from LEA_config.R - for debugging
)


# 6. ESTIMATE PCs FOR THINNED SNP DATA
pcs <- predict(big_svd)
colnames(pcs) <- paste0("PC", seq_len(ncol(pcs)))
row.names(pcs) <- samples  # add sample names to rows of PC scores
                     
pcs_file <- sprintf("%s_imputed_maf-filtered_thinned_pcs.txt", name)
write.table(pcs, pcs_file, sep = "\t")
cat(sprintf('\nINFO [%s] wrote PC scores of thinned snp data to : %s\n', Sys.time(), pcs_file))


# 7. ISOLATE THINNED SNP SET - PLOT AND SAVE ANCESTRY PROPORTIONS
thinned_indices = attr(big_svd, 'subset')
thinned_snps = X_filtered[, thinned_indices]
                     
thinned_file = sprintf("%s_imputed_maf-filtered_thinned.txt", name)
write.table(thinned_snps, thinned_file, sep='\t', row.names=TRUE, col.names=TRUE)
                    
thinned_lfmm = sprintf("%s_imputed_maf-filtered_thinned.lfmm", name)
write.lfmm(thinned_snps, thinned_lfmm)

## also write .geno - LEA::snmf then uses it instead of converting the .lfmm with LEA::lfmm2geno (see Notes)
thinned_geno = sprintf("%s_imputed_maf-filtered_thinned.geno", name)
write.geno(thinned_snps, thinned_geno)
cat(sprintf('\nINFO [%s] wrote thinned snp data to : %s\n', Sys.time(), thinned_file))

## thinned snps without imputation - missing genotypes as NA
thinned_geno_idx <- which(keep_loci)[thinned_indices]  # lines of geno_file for thinned snps
thinned_unimputed <- read_geno_snps(geno_file, thinned_geno_idx, length(samples))
thinned_unimputed[thinned_unimputed == 9] <- NA
row.names(thinned_unimputed) <- samples
colnames(thinned_unimputed) <- snps$ID[thinned_geno_idx]
stopifnot(all(colnames(thinned_unimputed) == colnames(thinned_snps)))  # assert same snps as imputed thinned snps

thinned_unimputed_file = sprintf("%s_maf-filtered_thinned_unimputed.txt", name)
write.table(thinned_unimputed, thinned_unimputed_file, sep='\t', row.names=TRUE, col.names=TRUE)
cat(sprintf('\nINFO [%s] wrote thinned snp data without imputation to : %s\n', Sys.time(), thinned_unimputed_file))


# 8. ADMIXTURE ANALYSIS ON THIN SNP DATASET - PLOT AND SAVE ANCESTRY PROPORTIONS
cat(sprintf('\nINFO [%s] running smnf on thinned imputed snps\n', Sys.time()))

thinimp_proj_and_best_k_results <- choose_k(thinned_lfmm, project='new', CPU=cpus)

## plot ancestry proportions
# ancestry_pdf <- sprintf("%s_imputed_maf-filtered_thinned_ancestry.pdf", name)
                 
make_ancestry_plot(
    file_basename = sprintf("%s_imputed_maf-filtered_thinned_ancestry", name),
    proj = thinimp_proj_and_best_k_results$proj,
    K = thinimp_proj_and_best_k_results$bestK,
    run = thinimp_proj_and_best_k_results$best_run_idx
)

## save final ancestry proportions
anc_props <- Q(
    thinimp_proj_and_best_k_results$proj,
    K = thinimp_proj_and_best_k_results$bestK,
    run = thinimp_proj_and_best_k_results$best_run_idx
)
row.names(anc_props) <- samples  # add sample names to rows of ancestry proportions

props_file <- sprintf("%s_imputed_maf-filtered_thinned_ancestry_proportions.txt", name)
write.table(anc_props, props_file, sep='\t', row.names=T, col.names=T)
cat(sprintf('\nINFO [%s] ancestry proportions saved to: %s\n', Sys.time(), props_file))

                     
print('DONE!')
