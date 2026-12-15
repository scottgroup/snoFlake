#!/usr/bin/env python

import os
import sys
from collections import Counter
import pandas as pd

sys.path.insert(0, 'workflow/scripts')
from gene_overlap import annotate_genes, exclude_loci


COLUMNS = ['chrom', 'start', 'end', 'strand', 'RBP', 'cell_line', 'ENCODE_log2FC', 'ENCODE_log_pval',
           'target_gene_id', 'target_gene_name', 'target_gene_biotype']


def main():
    log = open(snakemake.log[0], 'w')
    os.dup2(log.fileno(), 2)
    order = list(snakemake.params.cell_lines)

    cols = ['chrom', 'start', 'end', 'RBP', 'score', 'strand', 'cells', 'pvals', 'fcs']
    merged = pd.read_csv(snakemake.input.sites, sep='\t', header=None, names=cols, dtype={'chrom': str, 'cells': str, 'pvals': str, 'fcs': str}) \
        if os.path.getsize(snakemake.input.sites) > 0 else pd.DataFrame(columns=cols)
    rows = []
    peaks = Counter()
    for chrom, start, end, strand, cells, pvals, fcs in merged[['chrom', 'start', 'end', 'strand', 'cells', 'pvals', 'fcs']].itertuples(index=False):
        cells, pvals, fcs = cells.split(','), [float(x) for x in pvals.split(',')], [float(x) for x in fcs.split(',')]
        peaks.update(cells)
        best = max(range(len(fcs)), key=lambda i: (fcs[i], pvals[i]))
        rows.append((chrom, int(start), int(end), strand, ','.join(c for c in order if c in set(cells)), fcs[best], pvals[best]))
    sites = pd.DataFrame(rows, columns=['chrom', 'start', 'end', 'strand', 'cell_line', 'ENCODE_log2FC', 'ENCODE_log_pval'])

    log.write(f'{snakemake.wildcards.rbp}: {sum(peaks.values())} peaks passing the ENCODE thresholds ('
              + ', '.join(f'{c} {peaks[c]}' for c in order if c in peaks) + f'), merged into {len(sites)} binding sites\n')
    kept = exclude_loci(sites, snakemake.input.loci)
    n_loci = len(kept)
    df = annotate_genes(kept, snakemake.input.genes).assign(RBP=snakemake.wildcards.rbp).reindex(columns=COLUMNS)
    genes = df['target_gene_id'].str.split(',').explode().nunique()
    log.write(f'{len(sites) - n_loci} sites on snoRNA genes and {n_loci - len(df)} outside the expressed target genes removed; '
              f'{len(df)} kept, in {genes} target genes\n')
    df = df.sort_values(['chrom', 'start', 'end', 'strand'])
    df.to_csv(snakemake.output[0], sep='\t', index=False, na_rep='NA')


if __name__ == '__main__':
    main()
