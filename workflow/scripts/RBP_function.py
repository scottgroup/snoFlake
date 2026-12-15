#!/usr/bin/env python

import pandas as pd

"""
RBP function groups for the RBP nodes.

1. ENCORE function categories are collapsed into groups.
2. Manual annotations replace the groups of the RBPs they list:
   'fill' rows for RBPs without an ENCORE function, 'override' rows for RBPs whose ENCORE groups were revised.
3. RBPs left without a group get 'Other'.
"""

OTHER = 'Other'
ENCORE_GROUPS = {
    'Splicing regulation':          'Splicing',
    'Spliceosome':                  'Splicing',
    'Exon Junction Complex':        'Splicing',
    'RNA stability & decay':        'RNA stability & decay',
    'P-body / stress granules':     'RNA stability & decay',
    'Translation regulation':       'Translation',
    'Ribosome & basic translation': 'Translation',
    'RNA localization':             'RNA transport',
    'RNA export':                   'RNA transport',
    'rRNA processing':              'rRNA processing',
    'RNA modification':             'RNA modification',
    'snoRNA / snRNA / telomerase':  'snoRNA/snRNA/telomerase',
    "3' end processing":            'Other RNA processing',
    'microRNA processing':          'Other RNA processing',
    'tRNA regulation':              'Other RNA processing',
    'mitochondrial RNA regulation': 'Other RNA processing',
    'Viral RNA regulation':         'Other',
    'Other':                        'Other',
}
# ENCORE gene names that differ from the RBP names of the RBP sheet
ENCORE_RENAME = {'AARS': 'AARS1', 'GARS': 'GARS1', 'TROVE2': 'RO60'}


def encore_groups(encore):
    df = encore.assign(RBP=encore['RBP'].replace(ENCORE_RENAME)).set_index('RBP')[list(ENCORE_GROUPS)].fillna(0)
    return {rbp: {g for c, g in ENCORE_GROUPS.items() if row[c] == 1} for rbp, row in df.iterrows()}


def read_manual(path, valid_groups):
    manual = pd.read_csv(path, sep='\t', keep_default_na=False)
    dup = manual['RBP'][manual['RBP'].duplicated()].tolist()
    if dup:
        raise ValueError(f'RBPs listed more than once in {path}: {", ".join(dup)}')
    out = {}
    for rbp, typ, groups in zip(manual['RBP'], manual['type'], manual['groups']):
        groups = {g.strip() for g in groups.split(';') if g.strip()}
        unknown = groups - set(valid_groups)
        if unknown:
            raise ValueError(f'{rbp}: unknown group(s) {", ".join(sorted(unknown))} in {path}; valid groups: {", ".join(valid_groups)}')
        if typ not in ('fill', 'override'):
            raise ValueError(f'{rbp}: type must be fill or override, not {typ!r}')
        out[rbp] = (typ, groups)
    return out


def main():
    rbps = pd.read_csv(snakemake.input.RBPs, sep='\t', usecols=['RBP'])['RBP'].drop_duplicates().tolist()
    groups = list(dict.fromkeys(g for g in ENCORE_GROUPS.values() if g != OTHER)) + [OTHER]
    encore = encore_groups(pd.read_csv(snakemake.input.encore_matrix, usecols=['RBP'] + list(ENCORE_GROUPS)))
    manual = read_manual(snakemake.input.manual, groups)

    rows, log = [], []
    for rbp in rbps:
        if rbp in manual:
            typ, assigned = manual[rbp]
            source = 'manual ' + typ
            if typ == 'fill' and encore.get(rbp, set()) - {OTHER}:
                log.append(f'{rbp}: manual fill row, but ENCORE has a function ({"; ".join(sorted(encore[rbp]))}); the manual groups are used')
        elif rbp in encore:
            assigned, source = encore[rbp], 'ENCORE'
        else:
            assigned, source = set(), 'none'
        if assigned - {OTHER}:
            assigned = assigned - {OTHER} # Other only when there is no other group
        else:
            assigned = {OTHER}
        rows.append({'gene_id': rbp, **{g: int(g in assigned) for g in groups},
                     'function_groups': '; '.join(g for g in groups if g in assigned), 'function_source': source})
    out = pd.DataFrame(rows, columns=['gene_id'] + groups + ['function_groups', 'function_source'])
    out.to_csv(snakemake.output.RBP_anno, sep='\t', index=False)

    with open(snakemake.log[0], 'w') as f:
        f.write(f'RBP nodes: {len(out)}\n')
        for source, n in out['function_source'].value_counts().items():
            f.write(f'  function from {source}: {n}\n')
        missing = out.loc[out['function_source'] == 'none', 'gene_id'].tolist()
        if missing:
            f.write(f'Not in ENCORE and not annotated manually (Other): {", ".join(missing)}\n')
        unused = sorted(set(manual) - set(rbps))
        if unused:
            f.write(f'Manual annotations for RBPs that are not network nodes (ignored): {", ".join(unused)}\n')
        f.write('RBPs per group:\n')
        for g in groups:
            f.write(f'  {g}: {int(out[g].sum())}\n')
        for line in log:
            f.write(line + '\n')


if __name__ == '__main__':
    main()
