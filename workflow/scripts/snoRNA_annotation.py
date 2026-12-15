#!/usr/bin/env python

import pandas as pd


def snodb_ids(snoRNAs, snodb):
    ensembl = snodb.assign(id=snodb['ensembl_id'].str.split(';')).explode('id')[['id', 'snodb_id']]
    lookup = dict(zip(ensembl['id'], ensembl['snodb_id']))
    lookup.update(zip(snodb['snodb_id'], snodb['snodb_id']))

    def match(snoRNA_id):
        for part in snoRNA_id.split('-'):
            if part in lookup:
                return lookup[part]
        return None

    return snoRNAs['snoRNA_id'].map(match)


def rRNA_sites(df, rRNA):
    rRNA = rRNA[rRNA['Type'] == 'Nm'].drop_duplicates(['snoDB_id', 'rRNA', 'Site'])
    rRNA = rRNA.assign(site=rRNA['rRNA'] + ':' + rRNA['Site'])
    sites = rRNA.groupby('snoDB_id')['site'].agg(';'.join)
    return df['snodb_id'].map(sites)


def snRNA_sites(df, snRNA, snodb):
    targets = snRNA.drop_duplicates(['sno_id', 'target']).groupby('sno_id')['target'].agg(';'.join)
    ensembl = dict(zip(snodb['snodb_id'], snodb['ensembl_id'].fillna('')))

    def match(row):
        ids = row['snoRNA_id'].split('-') + ensembl.get(row['snodb_id'], '').split(';')
        found = [targets[i] for i in dict.fromkeys(ids) if i in targets.index]
        return ';'.join(found) if found else None

    return df.apply(match, axis=1)


def main():

    columns = list(snakemake.params.columns)
    snoRNAs = pd.read_csv(snakemake.input.snoRNAs, sep='\t', usecols=['snoRNA_id'])
    snodb = pd.read_csv(snakemake.input.snodb, sep='\t', usecols=['snodb_id', 'ensembl_id', 'rfam_id'], dtype=str)

    df = snoRNAs.drop_duplicates().copy()
    df['snodb_id'] = snodb_ids(df, snodb)
    log = ['snoRNAs: ' + str(len(df)),
           'not found in snoDB: ' + str(df['snodb_id'].isna().sum()) +
           (' (' + ', '.join(df.loc[df['snodb_id'].isna(), 'snoRNA_id']) + ')' if df['snodb_id'].isna().any() else '')]
    if 'rfam_id' in columns:
        df['rfam_id'] = df['snodb_id'].map(dict(zip(snodb['snodb_id'], snodb['rfam_id'])))
        log.append('with Rfam id: ' + str(df['rfam_id'].notna().sum()))
    if 'canonical_target' in columns:
        # canonical target (1 = known rRNA or snRNA target, 0 = none)
        rRNA = pd.read_csv(snakemake.input.rRNA_targets, sep='\t', usecols=['snoDB_id', 'Site', 'Type', 'rRNA'])
        snRNA = pd.read_csv(snakemake.input.snRNA_targets, sep='\t', usecols=['sno_id', 'target'])
        rRNA_found = rRNA_sites(df, rRNA).notna()
        snRNA_found = snRNA_sites(df, snRNA, snodb).notna()
        df['canonical_target'] = (rRNA_found | snRNA_found).astype(int)
        log.append('with canonical target: ' + str(df['canonical_target'].sum()) +
                   ' (rRNA: ' + str(rRNA_found.sum()) + ', snRNA: ' + str(snRNA_found.sum()) + ')')

    out = ['snoRNA_id'] + [c for c in ('snodb_id', 'rfam_id', 'canonical_target') if c in columns]
    df[out].to_csv(snakemake.output[0], sep='\t', index=None)
    with open(snakemake.log[0], 'w') as f:
        f.write('annotations: ' + ', '.join(out[1:]) + '\n' + '\n'.join(log) + '\n')


if __name__ == '__main__':
    main()
