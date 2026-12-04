"""Impute, filter for MAF and MAC, and thin input VCF.

Input VCF assumed to be filtered for missing data.

Usage
-----
In the following command, "/scratch:/scratch" is an upper directory relative to outdir
    module load apptainer
    
    sif=$HOME/pop_struct/population-structure.sif
    
    jobfile=$(
        apptainer exec --cleanenv -B "$HOME/pop_struct,/scratch:/scratch" $sif \
            conda run -n pop_struct \
            python PopStruct_02_impute_filter_thin.py vcf outdir is_discrete
    )
    
    cd $(dirname $jobfile) && sbatch $jobfile
    
Paramters
---------
vcf : Path
    path to uncompressed (.vcf) filtered vcf
outdir : Path
    path to output directory
is_discrete : 'not_discrete' | Path
    If populations are considered discrete, a path is specified to a file with the first column as the individual ID, and
    second column as the **numeric** population ID - Column names are arbitrary but must be included.
    Otherwise, hierfstat is not run - if not a path the default should be 'not_discrete'.

Notes
-----
the basename of the vcf file (eg basename.vcf) is used as a prefix for output files
"""
from pythonimports import *

def main(vcf, outdir, is_discrete, threads=32):
    outdir = op.abspath(outdir)  # in case it's a relative path

    if not vcf.endswith('.vcf'):
        raise Exception('Input VCF must be uncompressed (and end with .vcf)')

    sbatch_header = '\n'.join([line for line in read(f'%s/pop_struct/slurm_header_config.txt' % os.environ['HOME']) if line.startswith('#SBATCH')])
    
    basename = op.basename(vcf).split('.vcf')[0]

    job = f'{basename}_impute_filter_thin'

    hierfstat_text = ''
    if is_discrete != 'not_discrete':
        # bind the directory with the samp_to_pop file if it is not within $HOME or outdir
        binds = f'$HOME,{outdir}:{outdir}'
        samp_to_pop_dir = op.dirname(op.abspath(is_discrete))
        if not any([op.commonpath([d, samp_to_pop_dir]) == d for d in [os.environ['HOME'], outdir]]):
            binds += f',{samp_to_pop_dir}'

        # thinned snps (snp_autoSVD) with and without imputation
        for thinned_file in [f'{basename}_imputed_maf-filtered_thinned.txt', f'{basename}_maf-filtered_thinned_unimputed.txt']:
            hierfstat_text += f'''echo HIERFSTAT {thinned_file}

#conda activate hierfstat
#Rscript $HOME/pop_struct/hierfstat.R {thinned_file} {is_discrete}
cd {outdir}
apptainer exec --cleanenv -B "{binds}" $sif \
    env R_LIBS_USER="" R_LIBS="" \
    conda run -n hierfstat \
    Rscript $HOME/pop_struct/hierfstat.R {thinned_file} {is_discrete}

date


'''

    text = fr'''#!/bin/bash
#SBATCH --job-name={job}
#SBATCH --time=7-00:00:00
#SBATCH --mem=100000M
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={threads}
#SBATCH -o %x_%j.out
{sbatch_header}

set -e  # stop at the first failed command

hostname
date

unset PYTHONPATH
unset CONDA_PREFIX
unset CONDA_DEFAULT_ENV
unset CONDA_SHLVL
unset CONDA_EXE
unset CONDA_PREFIX
unset CONDA_PREFIX_1

cd {outdir}

module load apptainer

sif=$HOME/pop_struct/population-structure.sif


echo IMPUTE

#Rscript $HOME/pop_struct/LEA_smnf_impute.R {vcf} {outdir} {threads}
apptainer exec --cleanenv -B "$HOME/pop_struct,{outdir}:{outdir}" $sif \
    env R_LIBS_USER="" R_LIBS="" \
    conda run --no-capture-output -n lea_bigsnpr \
    Rscript $HOME/pop_struct/LEA_smnf_impute.R {vcf} {outdir} {threads}

date


{hierfstat_text}
echo GZIPPING

cd {outdir}

# tar each snmf project directory (written by LEA::snmf), then remove the directory if tar succeeded
for snmf_dir in {outdir}/*.snmf; do
    [ -d "$snmf_dir" ] || continue
    (tar -czf $snmf_dir.tar.gz -C {outdir} $(basename $snmf_dir) && rm -r $snmf_dir) &
done

# gzip text files in outdir - skip binary files (eg .bk, .rds, .pdf), slurm .out files, snmf directories, and outdir/shfiles
find {outdir} -type f ! -name "*.gz" ! -name "*.out" ! -name "*.pdf" ! -name "*.bk" ! -name "*.rds" ! -path "*.snmf/*" ! -path "{outdir}/shfiles/*" -print0 \
    | xargs -0 -P {threads} -I FILE sh -c 'grep -qI . "$1" && gzip -f "$1" || true' _ FILE

# wait for tar of snmf directories
wait

date

'''
    shfile = f'{outdir}/shfiles/{job}.sh'
    with open(shfile, 'w') as o:
        o.write(text)
    # sbatch(shfile)
    print(shfile)

    pass

if __name__ == '__main__':
    latest_commit(html=False)
    session_info.show(html=False)
    
    thisfile, vcf, outdir, is_discrete = sys.argv
    main(vcf, outdir, is_discrete)
    pass
