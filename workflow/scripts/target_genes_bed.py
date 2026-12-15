#!/usr/bin/env python

import pandas as pd

"""
Convert the expressed target gene list to BED6.
"""

REQUIRED = ['Chromosome', 'Start', 'End', 'gene_id', 'Strand']


def main():
    path = snakemake.input[0]
    df = pd.read_csv(path, sep='\t', dtype={'Chromosome': str})
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f'{path}: missing column(s) {", ".join(missing)} (required: {", ".join(REQUIRED)})')
    name = df['gene_name'].fillna(df['gene_id']) if 'gene_name' in df.columns else df['gene_id']
    biotype = df['gene_biotype'].fillna('NA') if 'gene_biotype' in df.columns else 'NA'
    bed = pd.DataFrame({'chrom': df['Chromosome'], 'start': df['Start'], 'end': df['End'],
                        'name': df['gene_id'] + '|' + name + '|' + biotype, 'score': 0, 'strand': df['Strand']})
    bed.to_csv(snakemake.output[0], sep='\t', header=False, index=False)


if __name__ == '__main__':
    main()
