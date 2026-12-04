# RepAdapt Population Structure pipeline
For any questions - contact Brandon Lind - lind.brandon.m@gmail.com

# Outline

After starting the pipeline (see Usage), the following will be executed (submitted to slurm)
1. VCF filtering using bcftools (via a bash script created by PopStruct_01_filter_vcf.py)
    1. The proportion of missing data for each sample is saved (suffix: sample_missingness.txt)
    1. Then, loci are removed with > 10% missing data (threshold hard-coded) or a minor allele count < min_mac among called genotypes (min_mac set in LEA_config.R)
1. Population structure is estimated (across several scripts, via a bash script created by PopStruct_02_impute_filter_thin.py)
    1. Genotypes are written from the filtered VCF to .geno format (one line per SNP, one character per individual - count of ALT alleles 0/1/2, 9 = missing)
        1. genotypes (suffix: .geno), CHROM/POS/ID of each SNP (suffix: _snps.txt), sample names (suffix: _samples.txt), and contig lengths from the VCF header (suffix: _contigs.txt)
        1. chromosome/contig names are kept as they are in the VCF (ie the reference used for mapping)
        1. each X.geno file written by the pipeline has a matching X_snps.txt file with CHROM, POS, ID of each line
    1. select_snp_subset.py - a subset of SNPs spread across the genome is selected to choose K and estimate ancestry for imputation
        1. the genome is split into fixed-width windows within each chromosome/contig, and one random SNP is kept from each window
            1. windows shorter than the window width (eg at the end of a contig, or on short contigs) are kept with probability window length / window width
            1. window width is chosen so that the expected number of SNPs is min(subset_snps, subset_max_genotypes / n_samples) (set in LEA_config.R)
        1. the subset is saved (suffix: _subset.geno, _subset_snps.txt)
    1. LEA_smnf_impute.R
        1. R^2 threshold (default = 0.2), SNP window size (default = 100 / thr.r2 = 500 if thr.r2 = 0.2), MAF threshold (default = 0.01), and minor allele count (MAC) threshold (default = 5) can be edited in the LEA_config.R file
        1. Dynamically choose K (explore K = 1-12) based on minimum cross-entropy via LEA::snmf using the SNP subset
            1. a K vs. CE plot is generated/saved for post hoc evaluation (suffix: subset_ce_vs_k.pdf)
            1. an ancestry plot with the chosen K is generated/saved (suffix: subset_ancestry_unimputed.pdf)
        1. Impute missing data for all SNPs, in batches, using ancestry proportions (Q) of the best K from the previous step
            1. Q is held fixed, genotype frequencies of each ancestral population are estimated for each SNP as in sNMF, and missing genotypes are set to the most likely genotype (as in LEA::impute with method = 'mode')
            1. batch size is set by batch_genotypes in LEA_config.R
        1. Loci with MAF < 0.01 or MAC < 5 are removed
            1. imputed genotypes of these loci are saved (suffix: imputed_maf-filtered.geno, imputed_maf-filtered_snps.txt)
        1. bigsnpr::snp_autoSVD is used to LD prune loci (including long-range LD)
            1. PCA coordinates are estimated and saved with rownames for samples and column names for PC (suffix: imputed_maf-filtered_thinned_pcs.txt)
            1. imputed genotypes of thinned loci are saved (suffix: imputed_maf-filtered_thinned.geno, imputed_maf-filtered_thinned_snps.txt)
            1. unimputed genotypes of thinned loci are saved (suffix: maf-filtered_thinned_unimputed.geno, maf-filtered_thinned_unimputed_snps.txt)
            1. A new K is dynamically chosen for the imputed/thinned SNP set
                1. a K vs. CE plot is generated saved for post hoc evaluation (suffix: imputed_maf-filtered_thinned_ce_vs_k.pdf)
            1. Ancestry proportions are estimated/saved using the output from LD pruned loci and K chosen in previous step
                1. Proportions saved (suffix: imputed_maf-filtered_thinned_ancestry_proportions.txt)
                1. A corresponding ancestry plot is generated (suffix: imputed_maf-filtered_thinned_ancestry.pdf)
    1. hierfstat.R - run twice, using thinned loci without imputation, and thinned imputed loci (if populations are designated as discrete)
        1. estimates/saves overall stats (suffix: hierfstat_overall_stats.txt)
        2. estimates/saves WC pairwise FST (suffix: hierfstat_pw_fst.txt)
        3. estimates/saves Ho He and Fis (suffix: hierfstat_mean_Ho_Hs_Fis.txt)
        4. output files are prefixed with the name of the input file (maf-filtered_thinned_unimputed or imputed_maf-filtered_thinned)
    1. Text files in the output directory are gzipped at the end of the job (except slurm .out files and files in OUTDIR/shfiles)
        1. the sample missingness file from step 1 is gzipped after the job for step 2 is submitted
        1. binary files (eg .bk, .rds, .pdf) are not gzipped
        1. snmf project directories (suffix: .snmf) are saved as .snmf.tar.gz (extract with `tar -xzf basename.snmf.tar.gz`)

# Installation

1. Clone this repo on your file system: `git clone git@github.com:RepAdapt/population_structure.git`

    1. symlink the repo to your home directory: `ln -s /path/to/population_structure $HOME/pop_struct`

1. Pull the environment container from apptainer

    1. Set working directory to the pop_struct repo then load an apptainer module: `cd $HOME/pop_struct && module load apptainer`
    1. If you have not previously pulled or pushed with apptainer, you need to register.
        1. First create a personal access token from GitHub: https://github.com/settings/tokens
        1. Then `apptainer registry login --username [your github username] oras://ghcr.io`
    1. Then pull the container into the pop_struct repo folder
        1. `apptainer pull population-structure.sif oras://ghcr.io/brandonlind/pop_struct_container:latest`

1. If your slurm system requires specialized #SBATCH flags (like `--partition` etc), add them to `slurm_header_config.txt`
    1. **this includes email for alerts and specific alert types** - see slurm_header_config.txt for template

1. If populations are discrete, create a file with two columns - the first is sample names (same as in the unfiltered VCF), the second is a **numerical** population ID that will be used for hierfstat. Column names are arbitrary but must be included. In these cases use the --discrete flag to point to the file when starting the pipeline. Sample order does not matter - these are reorganized within the hierstat.R script to match genetic data. There are also several sanity checks (`stopifnot`) in the hierfstat.R script regarding sample set and order.

1. See Usage below to start the pipeline

    The pipeline will:

       1) filter out loci that have > 10% missing data and save missing data for each sample (see docstring at top of PopStruct_01_filter_vcf.py)

       2) Impute, filter for MAF and MAC, and thin input VCF (see docstring at the top of PopStruct_02_impute_filter_thin.py)

           - this calls on select_snp_subset.py, LEA_smnf_impute.R, hierfstat.R

                - for more information and usage, see the docstrings of these files

                - to alter variables used for filtering and thinning, edit LEA_config.R

     Note that even if not run on a slurm system, the script will still create the commands needed to run in the OUTDIR/shfiles directory.

1. Time and memory requests
    1. PopStruct_01_filter_vcf.py: set by the `#SBATCH --time` and `#SBATCH --mem` lines in the job template (12:00:00, 5000M)
    1. PopStruct_02_impute_filter_thin.py: set by the `#SBATCH --time` and `#SBATCH --mem` lines in the job template (3-00:00:00, 50000M)
        1. this job is submitted at the end of the job from PopStruct_01_filter_vcf.py
    1. requests can also be set when submitting a job file manually, which overrides the values in the file: `sbatch --time=5-00:00:00 --mem=100000M $jobfile`

1. At the end of each job, you can cat the slurm.out file for more information regarding outputs. See also Notes in docstring of hierfstat.R.

    `cat slurm_jobid.out | grep INFO`


# Usage

```
usage (see this section for more info about binding directories: To start the pipeline run the following):
    
    module load apptainer

    unset PYTHONPATH
    unset CONDA_PREFIX
    unset CONDA_DEFAULT_ENV
    unset CONDA_SHLVL

    sif=$HOME/pop_struct/population-structure.sif

    OUTDIR=/path/to/output/directory
    VCF=/path/to/vcf[.gz]
      
    jobfile=$(
        apptainer exec --cleanenv --env PYTHONPATH=/pythonimports -B "$HOME,$OUTDIR:$OUTDIR" $sif \
          conda run -n pop_struct \
          python $HOME/pop_struct/PopStruct_00_start_pipeline.py \
            --vcf $VCF \
            --output_directory $OUTDIR \
            [--discrete SAMP_TO_POP]\
    )
    
    cd $(dirname $jobfile) && sbatch $jobfile

RepAdapt population structure pipeline.

options:
  -h, --help            Show this help message and exit.
  --discrete SAMP_TO_POP
                        If populations are discrete, use this flag and point to file that maps sample names (column 1)
                        to **numeric** population IDs (column 2). Column names are arbitrary but must be included. This will be used to run hierfstat.

required arguments:
  --vcf VCF             Path to an unfiltered VCF. Assumed to be gzip-formatted. (Note downstream scripts assume unzipped vcf) 
  -o OUTDIR, --output_directory OUTDIR
                        Path to the directory for pipeline output.
```
