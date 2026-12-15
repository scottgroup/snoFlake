#!/usr/bin/env python

import sys
import pandas as pd
from pybedtools import BedTool

sys.path.insert(0, 'workflow/scripts')
from gene_overlap import exclude_loci

"""
snoRNA targets of one snoRNA from one snoRNA target source (snoGloBe or HTRRI) for the snoRNA-RBP target overlap test.
"""


def filter_htrri(file,sno,support_thres,samples_thres,biotypes,annotate=False):
    """
    HTRRI targets of a snoRNA: predicted pairing site on the target partner.
    With annotate, the number of samples and the protocols are added.
    """
    cols = ['left_id','left_type','left_chrom','left_start','left_end','left_strand',
            'right_id','right_type','right_chrom','right_start','right_end','right_strand','n_reads','n_samples','protocols',
            'left_site_start','left_site_end','right_site_start','right_site_end']
    df = pd.read_csv(file, sep='\t', usecols=cols, dtype={'left_chrom':str,'right_chrom':str})
    # merged snoRNAs (e.g. ENSG1-ENSG2) are annotated under one of their gene ids in HTRRI
    snoRNA_ids = sno.split('-') if sno.startswith('ENSG') else [sno]
    # only want snoRNA-mRNA pairs supported by enough reads and detected in enough samples (across all protocols)
    df = df[(df['n_reads']>=int(support_thres)) & (df['n_samples']>=int(samples_thres))]
    # target region = duplex site predicted (DuplexDiscoverer + IntaRNA) within the chimeric read arm, so that all protocols
    # are compared at a similar resolution
    biotypes = [b.strip() for b in biotypes.split(',')] if isinstance(biotypes,str) else list(biotypes)
    sides = []
    for snoRNA_side, target_side in [('left','right'),('right','left')]:
        df_side = df[(df[snoRNA_side+'_id'].isin(snoRNA_ids)) & (df[target_side+'_type'].isin(biotypes))]
        df_side = df_side[[target_side+'_chrom',target_side+'_site_start',target_side+'_site_end','n_reads',target_side+'_strand',
                           'n_samples','protocols']]
        df_side.columns = ['chrom','start','end','score','strand','n_samples','protocols']
        sides.append(df_side)
    df = pd.concat(sides,ignore_index=True)
    df['start'] = df['start'] - 1 # HTRRI coordinates are 1-based
    df.insert(3,'name',sno)
    return df if annotate else df[['chrom','start','end','name','score','strand']]


def filter_snoglobe(file,snoglobe_thres):
    snoglobe_thres = float(snoglobe_thres)
    df = pd.read_csv(file, sep='\t', dtype={'target_chromo':str})
    df = df[df['min_score']>=snoglobe_thres]
    df = df[['target_chromo','target_window_start','target_window_end','sno_id','min_score','target_strand']]
    df.rename(columns={"target_chromo": "chrom", "target_window_start": "start", "target_window_end": "end", "sno_id": "name",
                        "min_score": "score", "target_strand": "strand"},inplace=True)
    # snoGloBe coordinates are shifted by +1 relative to BED
    df['start'] = df['start'] - 1
    df['end'] = df['end'] - 1
    return df


def main():
    source = snakemake.wildcards.source # snoGloBe or HTRRI
    sno = snakemake.wildcards.sno
    if source == 'snoGloBe':
        # no prediction file for this snoRNA in the snoRNA sheet: no targets
        df = filter_snoglobe(snakemake.input.snoglobe, snakemake.params.snoglobe_thres) if snakemake.input.snoglobe else pd.DataFrame()
    else:
        df = filter_htrri(snakemake.input.htrri, sno, snakemake.params.support_thres, snakemake.params.samples_thres,
                          snakemake.params.biotypes)
    df = exclude_loci(df, snakemake.input.loci) # before merging, so that the same sites are kept as in the snoRNA target table

    if len(df) == 0: # no targets for this snoRNA from this source
        open(snakemake.output[0], 'w').close()
        return
    df = BedTool.from_dataframe(df).sort().merge(s=True, c=[4, 5, 6], o=['distinct', 'max', 'distinct']).to_dataframe()
    df.to_csv(snakemake.output[0], sep='\t', index=None, header=None)


if __name__ == '__main__':
    main()
