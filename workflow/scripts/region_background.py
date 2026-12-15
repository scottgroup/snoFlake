#!/usr/bin/env python

import os
import sys
import pandas as pd
from pybedtools import BedTool

sys.path.insert(0, 'workflow/scripts')
from intervals import BED6, merge_strands, read_gtf, to_bed

"""
Split the expressed gene background into exons and introns, with the total length per chromosome of each region
(genome file of bedtools fisher).
"""


def write_region(bed, name, bed_path, genome_path):
    df = bed.to_dataframe(names=BED6, dtype={'chrom': str}).assign(name=name)
    df.to_csv(bed_path, sep='\t', header=False, index=False)
    (df['end'] - df['start']).groupby(df['chrom']).sum().to_csv(genome_path, sep='\t', header=False)


def main():
    log = open(snakemake.log[0], 'w')
    os.dup2(log.fileno(), 2)

    mask = BedTool(snakemake.input.mask)
    genes = pd.read_csv(snakemake.input.genes, sep='\t', header=None, names=BED6, dtype={'chrom': str})
    gene_ids = set(genes['name'].str.split('|').str[0])

    # exons of the expressed target genes, within the background
    exons = read_gtf(snakemake.input.gtf, 'exon')
    exons = merge_strands(to_bed(exons[exons['gene_id'].isin(gene_ids)], 'exon'), 'exon')
    exons = merge_strands(exons.intersect(mask, s=True), 'exon')
    # introns: rest of the background
    introns = mask.subtract(exons, s=True)

    write_region(exons, 'exon', snakemake.output.exon, snakemake.output.exon_genome)
    write_region(introns, 'intron', snakemake.output.intron, snakemake.output.intron_genome)


if __name__ == '__main__':
    main()
