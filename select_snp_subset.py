"""Select a subset of SNPs spread across the genome to choose K and estimate ancestry with sNMF.

One SNP is chosen at random within each window of a fixed width along each contig. A SNP from a window that is shorter
than the full width (the end of a contig, or a contig shorter than the width) is kept with probability
window length / width, so that each contig contributes SNPs in proportion to its length regardless of how fragmented
the reference assembly is. The width is chosen so that the expected number of selected SNPs matches the target.

Usage
-----
python select_snp_subset.py basename outdir

Parameters
----------
basename : str
    prefix of the following files in outdir (written by PopStruct_02_impute_filter_thin.py)
        basename.geno - one line per SNP, one character per individual (0/1/2 ALT allele count, 9 = missing)
        basename_snps.txt - tab-separated CHROM, POS, ID (with header) for each line of basename.geno
        basename_contigs.txt - tab-separated CHROM, LENGTH (no header) from the ##contig lines of the vcf header
        basename_samples.txt - one sample name per line
outdir : Path
    path to output directory

Notes
-----
- the target number of SNPs is min(subset_snps, subset_max_genotypes / n_samples), read from LEA_config.R
    - if there are no more SNPs than the target, all SNPs are used
- the random seed is read from LEA_config.R (seed)
- contigs without a length in the vcf header are given the position of their last SNP as length
- writes basename_subset.geno and basename_subset_snps.txt (same formats as basename.geno and basename_snps.txt)
"""
from pythonimports import *
import re


def read_config(config_file):
    """Read numeric variables (eg `subset_snps = 1e6`) from LEA_config.R."""
    config = {}
    for line in read(config_file):
        match = re.match(r'^\s*(\w+)\s*(?:=|<-)\s*([0-9.eE+-]+)\s*(?:#.*)?$', line)
        if match:
            config[match.group(1)] = float(match.group(2))

    return config


def get_windows(contig_idx, pos, contig_lengths, width):
    """Find the windows of `width` bp that contain at least one SNP.

    Windows are [1, width], [width + 1, 2 * width], ... along each contig, so the last window of a contig can be
    shorter than `width`. SNPs must be sorted by position within each contig, and each contig must be in one block.

    Returns
    -------
    window_starts : np.array
        index of the first SNP in each window
    window_sizes : np.array
        number of SNPs in each window
    window_lengths : np.array
        length (bp) of each window
    """
    win_idx = (pos - 1) // width  # window of each SNP within its contig

    new_window = np.ones(len(pos), dtype=bool)
    new_window[1:] = (contig_idx[1:] != contig_idx[:-1]) | (win_idx[1:] != win_idx[:-1])

    window_starts = np.flatnonzero(new_window)
    window_sizes = np.diff(np.append(window_starts, len(pos)))
    start_bp = win_idx[window_starts] * width  # bp before the start of each window
    window_lengths = np.minimum(width, contig_lengths[contig_idx[window_starts]] - start_bp)

    return window_starts, window_sizes, window_lengths


def expected_count(contig_idx, pos, contig_lengths, width):
    """Expected number of SNPs selected with windows of `width` bp."""
    _, _, window_lengths = get_windows(contig_idx, pos, contig_lengths, width)

    return np.sum(window_lengths / width)


def choose_width(contig_idx, pos, contig_lengths, target):
    """Find the smallest window width (bp) where the expected number of selected SNPs is <= target."""
    lo, hi = 1, int(contig_lengths.max())
    while lo < hi:
        mid = (lo + hi) // 2
        if expected_count(contig_idx, pos, contig_lengths, mid) > target:
            lo = mid + 1
        else:
            hi = mid

    return lo


def write_subset(selected, in_file, out_file, header=False):
    """Write the lines of `in_file` at the (sorted, 0-based) indices in `selected` to `out_file`.

    Returns
    -------
    int
        number of lines read from `in_file` (excluding any header)
    """
    selected = selected.tolist()
    n_selected = len(selected)
    k = 0
    n_lines = 0
    with open(in_file) as i, open(out_file, 'w') as o:
        if header is True:
            o.write(i.readline())
        for n_lines, line in enumerate(i, start=1):
            if k < n_selected and n_lines - 1 == selected[k]:
                o.write(line)
                k += 1
    assert k == n_selected, (k, n_selected)

    return n_lines


def main(basename, outdir):
    os.chdir(outdir)

    config = read_config('%s/pop_struct/LEA_config.R' % os.environ['HOME'])

    n_samples = len(read(f'{basename}_samples.txt', ignore_blank=True))

    # read snp positions
    print(ColorText(f'\nreading {basename}_snps.txt').bold(), flush=True)
    snps = pd.read_table(f'{basename}_snps.txt', usecols=['CHROM', 'POS'], dtype={'CHROM': 'category', 'POS': np.int64})
    contig_idx = snps['CHROM'].cat.codes.to_numpy()
    pos = snps['POS'].to_numpy()
    contigs = snps['CHROM'].cat.categories
    n_snps = len(snps)
    del snps

    # assert snps are sorted by position within contigs, and each contig is in one block (as in a sorted vcf)
    contig_change = np.flatnonzero(contig_idx[1:] != contig_idx[:-1])
    assert len(contig_change) + 1 == len(np.unique(contig_idx)), 'contigs are not in contiguous blocks in the vcf'
    same_contig = contig_idx[1:] == contig_idx[:-1]
    assert np.all(np.diff(pos)[same_contig] >= 0), 'snps are not sorted by position within contigs in the vcf'

    # contig lengths from the vcf header - otherwise the position of the last snp
    max_pos = np.zeros(len(contigs), dtype=np.int64)
    np.maximum.at(max_pos, contig_idx, pos)
    header_lengths = {}
    if op.getsize(f'{basename}_contigs.txt') > 0:
        header = pd.read_table(f'{basename}_contigs.txt', header=None, names=['CHROM', 'LENGTH'], dtype={'CHROM': str})
        header_lengths = dict(zip(header['CHROM'], header['LENGTH']))
    contig_lengths = np.array([header_lengths.get(contig, 0) for contig in contigs], dtype=np.int64)
    n_missing_length = np.sum(contig_lengths[np.unique(contig_idx)] == 0)
    contig_lengths = np.maximum(contig_lengths, max_pos)  # in case of missing or too-short header lengths

    target = int(min(config['subset_snps'], config['subset_max_genotypes'] // n_samples))
    print(f'{n_samples = }\n{n_snps = }\n{target = }\ncontigs with snps = {len(np.unique(contig_idx))}', flush=True)
    print(f'contigs with snps but without a length in the vcf header = {n_missing_length}', flush=True)

    if n_snps <= target:
        print('number of snps is <= target - using all snps', flush=True)
        selected = np.arange(n_snps)
    else:
        # window width that gives the target number of snps
        width = choose_width(contig_idx, pos, contig_lengths, target)
        print(f'window width = {width} bp', flush=True)

        # one random snp per window - keep snps from windows shorter than width with probability window length / width
        rng = np.random.default_rng(int(config['seed']))
        window_starts, window_sizes, window_lengths = get_windows(contig_idx, pos, contig_lengths, width)
        picked = window_starts + (rng.random(len(window_starts)) * window_sizes).astype(np.int64)
        keep = rng.random(len(window_starts)) < (window_lengths / width)
        selected = picked[keep]

    print(f'selected snps = {len(selected)}', flush=True)

    # write subset files
    print(ColorText(f'\nwriting {basename}_subset.geno and {basename}_subset_snps.txt').bold(), flush=True)
    n_geno_lines = write_subset(selected, f'{basename}.geno', f'{basename}_subset.geno')
    n_snp_lines = write_subset(selected, f'{basename}_snps.txt', f'{basename}_subset_snps.txt', header=True)
    assert n_geno_lines == n_snp_lines == n_snps, (n_geno_lines, n_snp_lines, n_snps)

    print(ColorText('\nDONE!').bold().green(), flush=True)

    pass


if __name__ == '__main__':
    latest_commit(html=False)
    session_info.show(html=False)

    thisfile, basename, outdir = sys.argv

    main(basename, outdir)
