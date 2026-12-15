#!/usr/bin/env python

import os
import sys
import pandas as pd

sys.path.insert(0, 'workflow/scripts')
from intervals import merge_strands, read_gtf, to_bed

"""
snoRNA and scaRNA gene coordinates (GTF and snoDB), merged per strand.
"""

COLUMNS = ['chrom', 'start', 'end', 'strand']


def read_snodb(path):
    df = pd.read_csv(path, sep='\t', dtype=str)
    missing = [c for c in ['chr', 'start', 'end', 'strand'] if c not in df.columns]
    if missing:
        raise ValueError(f'{path}: missing column(s) {", ".join(missing)}')
    # snoDB: 1-based, inclusive end, chromosomes with the chr prefix
    return pd.DataFrame({'chrom': df['chr'].str.replace('^chr', '', regex=True).replace('M', 'MT'),
                         'start': df['start'].astype(int) - 1, 'end': df['end'].astype(int), 'strand': df['strand']})


def main():
    log = open(snakemake.log[0], 'w')
    os.dup2(log.fileno(), 2)

    genes = read_gtf(snakemake.input.gtf, 'gene')
    genes = genes[genes['gene_biotype'].isin(['snoRNA', 'scaRNA'])]
    snodb = read_snodb(snakemake.input.snodb)
    loci = merge_strands(to_bed(pd.concat([genes[COLUMNS], snodb[COLUMNS]], ignore_index=True), 'snoRNA'), 'snoRNA')
    loci.saveas(snakemake.output[0])
    log.write(f'{len(genes)} GTF genes and {len(snodb)} snoDB entries merged into {len(loci)} loci\n')


if __name__ == '__main__':
    main()
