#!/usr/bin/env python


"""
RBP-RBP physical interactions from STRING between the RBPs of the RBP sheet.
RBPs are matched to STRING proteins by their STRING preferred name; RBPs not found in STRING
are listed in the log and get no RBP_binds_RBP edges. If a name matches several STRING proteins, all of them are used.
"""

import pandas as pd


def main():
    rbps = list(dict.fromkeys(snakemake.params.RBP_list))

    info = pd.read_csv(snakemake.input.info, sep='\t', usecols=['#string_protein_id', 'preferred_name'])
    info = info[info['preferred_name'].isin(rbps)]
    id_to_name = dict(zip(info['#string_protein_id'], info['preferred_name']))
    missing = [r for r in rbps if r not in set(info['preferred_name'])]
    multiple = info['preferred_name'].value_counts()
    multiple = multiple[multiple > 1]

    df = pd.read_csv(snakemake.input.interactions, sep=r'\s+', usecols=['protein1', 'protein2', 'combined_score'])
    df = df.assign(source=df['protein1'].map(id_to_name), target=df['protein2'].map(id_to_name)).dropna(subset=['source', 'target'])
    df = df[df['source'] != df['target']]
    pair = df[['source', 'target']].apply(sorted, axis=1, result_type='expand')
    df = df.assign(source=pair[0], target=pair[1]).groupby(['source', 'target'], as_index=False)['combined_score'].max()
    df = df.rename(columns={'combined_score': 'STRING_score'}).assign(interaction='RBP_binds_RBP')
    df[['source', 'target', 'interaction', 'STRING_score']].to_csv(snakemake.output[0], sep='\t', index=False)

    with open(snakemake.log[0], 'w') as log:
        log.write(f'RBPs found in STRING: {len(rbps) - len(missing)}/{len(rbps)}\n')
        if missing:
            log.write(f'Not found in STRING (no RBP_binds_RBP edges; check their names against STRING preferred names): {", ".join(missing)}\n')
        for name, n in multiple.items():
            log.write(f'{name} matches {n} STRING proteins: all are used\n')
        log.write(f'RBP_binds_RBP edges: {len(df)}\n')


if __name__ == '__main__':
    main()
