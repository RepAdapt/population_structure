"""Filter the VCF.

This will:
    1) save the proportion of missing data for each individual across sites (basename_sample_missingness.txt), then
    2) keep only biallelic SNPs, remove SNPs with >10% missing data across individuals, and remove SNPs with a minor
       allele count < min_mac (read from LEA_config.R) among called genotypes
    3) create and submit the job from PopStruct_02_impute_filter_thin.py, then gzip basename_sample_missingness.txt

Usage
-----
In the following command, "/scratch:/scratch" is an upper directory relative to OUTDIR
    module load apptainer
    
    sif=$HOME/pop_struct/population-structure.sif
    
    jobfile=$(
        apptainer exec --cleanenv --env PYTHONPATH=/pythonimports -B "$HOME,/scratch:/scratch" $sif \
            conda run -n pop_struct \
            python $HOME/pop_struct/PopStruct_01_filter_vcf.py vcf outdir is_discrete
    )
    
    cd $(dirname $jobfile) && sbatch $jobfile

Parameters
----------
vcf : Path
    Path to vcf file
outdir : Path
    Path to the output directory specified in PopStruct_00_start_pipeline.py
is_discrete : 'not_discrete' | Path
    If populations are considered discrete, a path is specified to a file with the first column as the individual ID, and
    second column as the **numeric** population ID - this will run hierfstat in PopStruct_02_impute_filter_thin.py. Column
    names are arbitrary but must be included in the file.
    If is_discrete is set to 'not_discrete' : hierfstat is not run/

Notes
-----
- "bcftools annotate -x INFO/F_MISSING -Ou" is used to avoid an error if the vcf already has the F_MISSING field.
    - this removes the F_MISSING field right before readding it. If the field is missing from input vcf, trying to
      remove it does not trigger an error
- INFO/AC and INFO/AN are recalculated before filtering on minor allele count ("-c min_mac:minor")
- only FORMAT/GT is kept in the filtered vcf
"""
from pythonimports import *
import re


def get_min_mac():
    """Read min_mac from LEA_config.R."""
    for line in read('%s/pop_struct/LEA_config.R' % os.environ['HOME']):
        match = re.match(r'^\s*min_mac\s*(?:=|<-)\s*([0-9]+)', line)
        if match:
            return int(match.group(1))

    raise Exception('min_mac was not found in LEA_config.R')


def main(vcf, outdir, is_discrete):
    outdir = op.abspath(outdir)  # in case it's a relative path
    
    basename = op.basename(vcf).split('.vcf')[0]

    job = f'{basename}_filtered'

    min_mac = get_min_mac()

    shdir = makedir(f'{outdir}/shfiles')

    sbatch_header = '\n'.join([line for line in read(f'%s/pop_struct/slurm_header_config.txt' % os.environ['HOME']) if line.startswith('#SBATCH')])

    text = fr'''#!/bin/bash
#SBATCH --job-name={job}
#SBATCH --time=12:00:00
#SBATCH --mem=5000M
#SBATCH --ntasks=1
#SBATCH -o %x_%j.out
{sbatch_header}

set -e  # stop at the first failed command

hostname
date

unset PYTHONPATH
unset CONDA_SHLVL
unset CONDA_EXE
unset CONDA_PREFIX
unset CONDA_PREFIX_1

module load apptainer

sif=$HOME/pop_struct/population-structure.sif

cd {outdir}

echo COMPUTE_IND_MISSINGNESS

apptainer exec --cleanenv -B "$HOME,{outdir}:{outdir}" $sif \
    conda run -n bcftools \
    bcftools stats -s - {vcf} \
    | awk 'BEGIN {{print "sample\tmissing"}} /^PSC/ {{nMissing=$14; total=$4+$5+$6+$14; miss=(total? nMissing/total : 0); print $3"\t"miss}}' \
    > {basename}_sample_missingness.txt

date


echo FILTER_SNPS

# keep only SNPs with a min and max number of alleles = 2, <= 10% missing data, and minor allele count >= {min_mac}
apptainer exec --cleanenv -B "$HOME,{outdir}:{outdir}" $sif \
    bash -c '
    source /opt/conda/etc/profile.d/conda.sh
    conda activate bcftools
    
    bcftools view -m2 -M2 -v snps -Ou {vcf} \
    | bcftools annotate -x INFO/F_MISSING -Ou \
    | bcftools +fill-tags -Ou -- -t F_MISSING,AC,AN \
    | bcftools view -i "F_MISSING<=0.10" -c {min_mac}:minor -Ou \
    | bcftools annotate --no-version -x INFO,^FORMAT/GT -Ov \
    | grep -v "^##bcftools_" > {job}.vcf
'

# tabix -p vcf {job}.vcf

date


echo SUBMIT_IMPUTATION

jobfile=$(
  apptainer exec --cleanenv --env PYTHONPATH=/pythonimports -B "$HOME/pop_struct,{outdir}:{outdir}" $sif \
    conda run -n pop_struct \
    python $HOME/pop_struct/PopStruct_02_impute_filter_thin.py {job}.vcf {outdir} {is_discrete} | grep '\.sh$' | tail -n1
)

echo "jobfile=$jobfile"

date


echo SBATCHING

cd $(dirname $jobfile) && sbatch $jobfile

date


echo GZIPPING

# the filtered vcf is used by the job above and is gzipped at the end of that job
cd {outdir}
gzip -f {basename}_sample_missingness.txt

date
'''
    shfile = f'{shdir}/{job}.sh'
    with open(shfile, 'w') as o:
        o.write(text)
    # sbatch(shfile)
    print(shfile)

    pass



if __name__ == '__main__':
    latest_commit(html=False)
    session_info.show(html=False)

    thisfile, vcf, outdir, is_discrete = sys.argv

    pipeline_args = pklload(f'{outdir}/pipeline_args.pkl')

    main(vcf, outdir, is_discrete)
