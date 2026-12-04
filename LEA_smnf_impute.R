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
#     the number of cpus for parallelization of snmf and snp_autoSVD
# 
# Notes
# -----
# - if run manually, direct output to a file : Rscript LEA_smnf_impute.R vcf_path output_path cpus > output
# - after running, cat either the slurm.out file or manually created output file for useful information:
#     cat output | grep INFO
# - admixture figures are available for before and after thinning
# - this script will explore K up to 12 - if this needs adjustment, the colors in make_ancestry_plot also need to be updated
# - K is chosen, and ancestry (Q) is estimated for imputation, using snmf on a subset of SNPs spread across the genome
#     (basename_subset.geno from select_snp_subset.py)
# - all SNPs are then imputed in batches, as in LEA::impute(method = 'mode'), with Q held fixed:
#     - genotype frequencies of each ancestral population (G) are estimated for each SNP with the update used by sNMF
#       (update_F and normalize_F in LEA src/sNMF/als_F.c), after filling missing genotypes at random from the observed
#       genotype frequencies at the SNP, as sNMF does before fitting (LEA src/bituint/io_geno_bituint.c)
#     - missing genotypes are set to the most likely genotype given Q and G
#     - this avoids LEA::vcf2geno, LEA::geno2lfmm, and LEA::impute, which fail (integer overflow, line buffers, memory)
#       for large numbers of SNPs x samples
# - files in .geno format have one line per SNP, one character per individual (0/1/2 ALT allele count, 9 = missing),
#     and each prefix.geno file has a matching prefix_snps.txt file with CHROM, POS, ID for each line
# 
# Assumed
# -------
# files created in output_path by PopStruct_02_impute_filter_thin.py and select_snp_subset.py:
#    basename.geno, basename_snps.txt - all SNPs in the vcf
#    basename_subset.geno, basename_subset_snps.txt - SNP subset for snmf
#    basename_samples.txt - sample names, in the order of individuals in the .geno files
# LEA_config.R
#    this file contains adjustable variables for input to snp_autoSVD (thr_r2, size, min_maf, min_mac), and for
#    imputation (batch_genotypes, seed)
#    min_maf and min_mac are also used to filter imputed loci before snp_autoSVD
#
# After running
# -------------
# double check the ce_vs_k.pdf figure for the snp subset (k used for imputation) and imputed/maf-filtered/thinned snps
#    (k used for ancestry proportions)
#
# Outline
# -------
# 1. GET INPUT ARGUMENTS, METADATA, AND FUNCTIONS
# 2. RUN SNMF ON SNP SUBSET - CHOOSE K FOR IMPUTATION, PLOT ANCESTRY PROPORTIONS
# 3. IMPUTE, FILTER MAF AND MAC (FULL SNP DATASET, IN BATCHES)
# 4. BIGSNPR
# 5. ESTIMATE PCs FOR THINNED SNP DATA
# 6. ISOLATE THINNED SNP SET
# 7. ADMIXTURE ANALYSIS ON THINNED SNP DATASET - PLOT AND SAVE ANCESTRY PROPORTIONS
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

## metadata
samples <- readLines(sprintf('%s_samples.txt', name))  # sample names, in the order of individuals in .geno files
n_samples <- length(samples)
batch_size <- max(1, floor(batch_genotypes / n_samples))  # number of snps per batch - batch_genotypes sourced from LEA_config.R
cat(sprintf('\nINFO [%s] %s samples, %s snps per batch\n', Sys.time(), n_samples, batch_size))

## functions
choose_k <- function(geno_file, Kvals=1:12, reps=10, project="new", CPU=1){
    ################################################################################################
    # 
    # Estimate individual ancestry coefficients and ancestral allele frequencies.
    #
    # Parameters
    # ----------
    # geno_file : path
    #    path to data in .geno format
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
    proj <- snmf(geno_file, K = Kvals, repetitions = reps, entropy = TRUE, project = project, CPU=CPU)
    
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
    figname <- sprintf('%s_ce_vs_k.pdf', sub("\\.geno$", "", geno_file))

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

                     
read_geno_lines <- function(lines, n_samples){
    ##########################################################################################
    # Convert lines of a .geno file to an individuals x SNPs integer matrix (0/1/2, 9 = missing)
    ##########################################################################################
    stopifnot(all(nchar(lines) == n_samples))  # assert one genotype for each individual on each line
    matrix(as.integer(charToRaw(paste(lines, collapse = ''))) - 48L, nrow = n_samples)
}

geno_lines <- function(X){
    ##########################################################################################
    # Convert an individuals x SNPs matrix of genotypes (0/1/2/9) to lines of a .geno file
    ##########################################################################################
    vapply(seq_len(ncol(X)), function(j) rawToChar(as.raw(X[, j] + 48L)), character(1))
}

pinv <- function(A){
    # Moore-Penrose pseudoinverse, in case t(Q) %*% Q is singular
    s <- svd(A)
    d <- ifelse(s$d > max(s$d) * 1e-10, 1 / s$d, 0)
    s$v %*% (d * t(s$u))
}

impute_batch <- function(X, Q, Q_proj){
    ##########################################################################################
    #
    # Impute missing genotypes of a batch of SNPs with ancestry proportions (Q) held fixed.
    #
    # Parameters
    # ----------
    # X : individuals x SNPs integer matrix of genotypes (0/1/2, 9 = missing)
    # Q : individuals x K matrix of ancestry proportions
    # Q_proj : K x individuals matrix - inverse(t(Q) %*% Q) %*% t(Q)
    #
    # Returns
    # -------
    # X with missing genotypes set to the most likely genotype given Q and G, as LEA::impute(method = 'mode')
    #
    # Notes
    # -----
    # - G is estimated as in LEA src/sNMF/als_F.c (update_F, normalize_F), after missing genotypes are filled at
    #     random from the observed genotype frequencies at each SNP, as in LEA src/bituint/io_geno_bituint.c
    ##########################################################################################
    missing <- X == 9
    if (!any(missing)) return(X)
    n_snps <- ncol(X)

    ## fill missing genotypes at random from the observed genotype frequencies at each snp
    counts <- rbind(colSums(X == 0), colSums(X == 1), colSums(X == 2))  # 3 x SNPs
    freqs <- sweep(counts, 2, colSums(counts), '/')
    snp_of_missing <- col(X)[missing]
    u <- runif(length(snp_of_missing))
    X_filled <- X
    X_filled[missing] <- ifelse(
        u < freqs[1, snp_of_missing], 0L,
        ifelse(u < freqs[1, snp_of_missing] + freqs[2, snp_of_missing], 1L, 2L)
    )

    ## genotype indicators - individuals x (3 * SNPs), three columns (genotypes 0/1/2) per SNP
    Y <- matrix(0, nrow(X), 3 * n_snps)
    Y[cbind(as.vector(row(X)), as.vector(3 * (col(X) - 1) + X_filled + 1))] <- 1

    ## genotype frequencies of each ancestral population (G) with Q fixed - sNMF update_F, then normalize_F
    Ft <- Q_proj %*% Y  # K x (3 * SNPs)
    Ft[Ft < 0] <- 0
    i0 <- seq(1, 3 * n_snps, 3)
    sums <- Ft[, i0, drop = FALSE] + Ft[, i0 + 1, drop = FALSE] + Ft[, i0 + 2, drop = FALSE]  # K x SNPs
    sums[sums == 0] <- 1  # as normalize_F - leave frequencies at 0 if they sum to 0
    Ft <- Ft / sums[, rep(seq_len(n_snps), each = 3), drop = FALSE]

    ## most likely genotype of each individual - first maximum, as which.max in LEA::impute
    P <- Q %*% Ft  # individuals x (3 * SNPs) genotype probabilities
    p0 <- P[, i0, drop = FALSE]
    p1 <- P[, i0 + 1, drop = FALSE]
    p2 <- P[, i0 + 2, drop = FALSE]
    mode <- ifelse(p0 >= p1 & p0 >= p2, 0L, ifelse(p1 >= p2, 1L, 2L))
    X[missing] <- mode[missing]

    X
}

write_geno_subset <- function(in_prefix, idx, out_prefix, batch_size){
    ##########################################################################################
    # Write the lines of in_prefix.geno and in_prefix_snps.txt at idx (1-based, sorted) to
    #    out_prefix.geno and out_prefix_snps.txt
    ##########################################################################################
    in_geno <- file(sprintf('%s.geno', in_prefix), 'r')
    in_snps <- file(sprintf('%s_snps.txt', in_prefix), 'r')
    out_geno <- file(sprintf('%s.geno', out_prefix), 'w')
    out_snps <- file(sprintf('%s_snps.txt', out_prefix), 'w')
    writeLines(readLines(in_snps, n = 1), out_snps)  # header

    offset <- 0
    repeat {
        lines <- readLines(in_geno, n = batch_size)
        if (length(lines) == 0) break
        snp_lines <- readLines(in_snps, n = length(lines))
        stopifnot(length(snp_lines) == length(lines))  # assert one line of snp info for each snp

        # indices of idx within this batch
        lo <- findInterval(offset, idx) + 1
        hi <- findInterval(offset + length(lines), idx)
        if (hi >= lo) {
            sel <- idx[lo:hi] - offset
            writeLines(lines[sel], out_geno)
            writeLines(snp_lines[sel], out_snps)
        }
        offset <- offset + length(lines)
    }
    for (con in list(in_geno, in_snps, out_geno, out_snps)) close(con)
    cat(sprintf('\nINFO [%s] wrote %s snps to: %s.geno\n', Sys.time(), length(idx), out_prefix))
}

# 2. RUN SNMF ON SNP SUBSET - CHOOSE K FOR IMPUTATION, PLOT ANCESTRY PROPORTIONS
geno_prefix <- name  # basename.geno, basename_snps.txt - all snps
subset_geno_file <- sprintf("%s_subset.geno", name)  # from select_snp_subset.py

cat(sprintf('\nINFO [%s] running snmf on unimputed snp subset\n', Sys.time()))
proj_and_best_k_results <- choose_k(subset_geno_file, project='new', CPU=cpus)
make_ancestry_plot(
    file_basename = sprintf('%s_subset_ancestry_unimputed', name),
    proj = proj_and_best_k_results$proj,
    K = proj_and_best_k_results$bestK,
    run = proj_and_best_k_results$best_run_idx
)


# 3. IMPUTE, FILTER MAF AND MAC (FULL SNP DATASET, IN BATCHES)
cat(sprintf('\nINFO [%s] imputing snps in batches\n', Sys.time()))
Q_mat <- Q(
    proj_and_best_k_results$proj,
    K = proj_and_best_k_results$bestK,
    run = proj_and_best_k_results$best_run_idx
)
stopifnot(nrow(Q_mat) == n_samples)
QtQ <- crossprod(Q_mat)
Q_proj <- tryCatch(solve(QtQ), error = function(e) pinv(QtQ)) %*% t(Q_mat)
set.seed(seed)  # sourced from LEA_config.R

filtered_prefix <- sprintf("%s_imputed_maf-filtered", name)
geno_con <- file(sprintf('%s.geno', geno_prefix), 'r')
snps_con <- file(sprintf('%s_snps.txt', geno_prefix), 'r')
filt_geno_con <- file(sprintf('%s.geno', filtered_prefix), 'w')
filt_snps_con <- file(sprintf('%s_snps.txt', filtered_prefix), 'w')
writeLines(readLines(snps_con, n = 1), filt_snps_con)  # header

n_total <- 0
n_missing <- 0
kept_list <- list()
repeat {
    lines <- readLines(geno_con, n = batch_size)
    if (length(lines) == 0) break
    snp_lines <- readLines(snps_con, n = length(lines))
    stopifnot(length(snp_lines) == length(lines))  # assert one line of snp info for each snp

    X <- read_geno_lines(lines, n_samples)
    n_missing <- n_missing + sum(X == 9)
    X <- impute_batch(X, Q_mat, Q_proj)
    stopifnot(all(X %in% 0:2))  # check good genotypes

    ## filter for MAF and MAC
    ac <- colSums(X)  # count of the ALT allele
    af <- ac / (2 * n_samples)
    mac <- pmin(ac, 2 * n_samples - ac)  # minor allele count - imputation fills missing calls only, so this is >= the observed MAC
    keep <- af >= min_maf & af <= (1 - min_maf) & mac >= min_mac  # min_maf and min_mac sourced from LEA_config.R
    if (any(keep)) {
        writeLines(geno_lines(X[, keep, drop = FALSE]), filt_geno_con)
        writeLines(snp_lines[keep], filt_snps_con)
    }
    kept_list[[length(kept_list) + 1]] <- n_total + which(keep)  # indices of kept snps in basename.geno
    n_total <- n_total + length(lines)
    cat(sprintf('INFO [%s] imputed %s snps\n', Sys.time(), n_total))
}
stopifnot(length(readLines(snps_con, n = 1)) == 0)  # assert no extra lines of snp info
for (con in list(geno_con, snps_con, filt_geno_con, filt_snps_con)) close(con)

kept_idx <- unlist(kept_list)
n_kept <- length(kept_idx)
cat(sprintf('\nINFO [%s] imputed %s of %s genotypes (%s snps)\n', Sys.time(), n_missing, n_total * n_samples, n_total))
cat(sprintf('\nINFO [%s] kept %s of %s loci with MAF >= %s and MAC >= %s\n', Sys.time(), n_kept, n_total, min_maf, min_mac))
cat(sprintf('\nINFO [%s] wrote full snp data file to: %s.geno\n', Sys.time(), filtered_prefix))


# 4. BIGSNPR
cat(sprintf('\nINFO [%s] starting bigsnpr\n', Sys.time()))

## chromosome and position of filtered snps - from the vcf
filtered_snps <- data.table::fread(
    sprintf('%s_snps.txt', filtered_prefix),
    select = c('CHROM', 'POS'),
    colClasses = c(CHROM = 'character', POS = 'numeric'),
    data.table = FALSE
)
stopifnot(nrow(filtered_snps) == n_kept)

## create big snp class object from the filtered snps, in batches
bk <- filtered_prefix
if (file.exists(sprintf('%s.bk', bk))){
    # avoid error about an existing backing file
    null <- file.remove(sprintf('%s.bk', bk))
}
G <- bigstatsr::FBM.code256(n_samples, n_kept, backingfile = bk, code = CODE_IMPUTE_PRED)
con <- file(sprintf('%s.geno', filtered_prefix), 'r')
n_read <- 0
repeat {
    lines <- readLines(con, n = batch_size)
    if (length(lines) == 0) break
    G[, n_read + seq_along(lines)] <- read_geno_lines(lines, n_samples)
    n_read <- n_read + length(lines)
}
close(con)
stopifnot(n_read == n_kept)

## run snp_autoSVD on imputed data
cat(sprintf('\nINFO [%s] running snp_autoSVD on full snp data\n', Sys.time()))
run_autosvd <- function(roll_size){
    snp_autoSVD(
        G,
        infos.chr=filtered_snps$CHROM,
        infos.pos=filtered_snps$POS,
        thr.r2=thr_r2,        # sourced from LEA_config.R
        size=size,            # sourced from LEA_config.R
        min.maf=min_maf,      # sourced from LEA_config.R - redundant with MAF/MAC filtering of imputed loci
        min.mac=min_mac,      # sourced from LEA_config.R - redundant with MAF/MAC filtering of imputed loci (default here is 10)
        roll.size=roll_size,
        ncores=cpus
    )
}
big_svd <- tryCatch(
    run_autosvd(50),  # snp_autoSVD default
    error = function(e){
        # eg chromosomes/contigs with too few snps for the rolling window used to detect long-range LD regions
        cat(sprintf('\nINFO [%s] snp_autoSVD failed (%s) - rerunning with roll.size = 0 (no smoothing when detecting long-range LD regions)\n',
                    Sys.time(), conditionMessage(e)))
        run_autosvd(0)
    }
)


# 5. ESTIMATE PCs FOR THINNED SNP DATA
pcs <- predict(big_svd)
colnames(pcs) <- paste0("PC", seq_len(ncol(pcs)))
row.names(pcs) <- samples  # add sample names to rows of PC scores
                     
pcs_file <- sprintf("%s_imputed_maf-filtered_thinned_pcs.txt", name)
write.table(pcs, pcs_file, sep = "\t")
cat(sprintf('\nINFO [%s] wrote PC scores of thinned snp data to : %s\n', Sys.time(), pcs_file))


# 6. ISOLATE THINNED SNP SET
thinned_indices <- sort(attr(big_svd, 'subset'))  # indices of thinned snps among filtered snps
cat(sprintf('\nINFO [%s] %s thinned snps\n', Sys.time(), length(thinned_indices)))

## thinned imputed snps - used for snmf below
thinned_prefix <- sprintf("%s_imputed_maf-filtered_thinned", name)
write_geno_subset(filtered_prefix, thinned_indices, thinned_prefix, batch_size)

## thinned unimputed snps - used by hierfstat.R
write_geno_subset(geno_prefix, kept_idx[thinned_indices], sprintf("%s_maf-filtered_thinned_unimputed", name), batch_size)


# 7. ADMIXTURE ANALYSIS ON THIN SNP DATASET - PLOT AND SAVE ANCESTRY PROPORTIONS
cat(sprintf('\nINFO [%s] running smnf on thinned imputed snps\n', Sys.time()))

thinimp_proj_and_best_k_results <- choose_k(sprintf('%s.geno', thinned_prefix), project='new', CPU=cpus)

## plot ancestry proportions
make_ancestry_plot(
    file_basename = sprintf("%s_ancestry", thinned_prefix),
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
