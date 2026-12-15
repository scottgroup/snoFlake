#############################
## Load and check input sheets
#############################

import os
import sys
import pandas as pd


def read_sheet(path, required, optional=()):
    """
    Read input sheet and check that the required columns are present.
    """
    df = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing column(s) {', '.join(missing)} (required: {', '.join(required)}; optional: {', '.join(optional)})")
    return df


def check_files(df, col, path):
    """
    Check that every file listed in a column of an input sheet exists (empty values are allowed).
    """
    absent = [f for f in df[col] if f and not os.path.exists(f)]
    if absent:
        raise FileNotFoundError(f"{path}: {len(absent)} file(s) in column {col} not found, e.g. {absent[0]}")


#### snoRNA sheet: one row per snoRNA ####
# snoGloBe (path to its snoGloBe predictions) may be left empty for a snoRNA; it is read only if snoGloBe is a target
# source (config snoRNA_target_sources both or snoGloBe); max_TPM sets node size.
snoRNA_sheet = read_sheet(config["snoRNAs"], ['snoRNA_id','snoRNA_name','chrom','start','end','strand'], ['snoGloBe','max_TPM'])
if snoRNA_sheet['snoRNA_id'].duplicated().any():
    raise ValueError(f"{config['snoRNAs']}: duplicated snoRNA_id(s): {', '.join(snoRNA_sheet.loc[snoRNA_sheet['snoRNA_id'].duplicated(),'snoRNA_id'])}")
if not snoRNA_sheet['strand'].isin(['+','-']).all():
    raise ValueError(f"{config['snoRNAs']}: strand must be + or -")
if 'snoGloBe' not in snoRNA_sheet.columns:
    snoRNA_sheet['snoGloBe'] = ''

#### RBP sheet: one row per eCLIP peak file ####
# BED narrowPeak, gzipped or not; several rows per RBP for replicates and cell lines.
rbp_sheet = read_sheet(config["RBPs"], ['RBP','cell_line','eCLIP'], ['replicate','max_TPM'])
for col in ['RBP','cell_line']:
    if rbp_sheet[col].str.contains(r'[\s/]').any():
        raise ValueError(f"{config['RBPs']}: values in column {col} cannot contain spaces or '/'")
check_files(rbp_sheet, 'eCLIP', config["RBPs"])

#### Node lists ####
snoRNA_list = snoRNA_sheet['snoRNA_id'].tolist()
rbp_list = rbp_sheet['RBP'].drop_duplicates().tolist()
snoglobe_path = dict(zip(snoRNA_sheet['snoRNA_id'], snoRNA_sheet['snoGloBe']))
snoRNA_name = dict(zip(snoRNA_sheet['snoRNA_id'], snoRNA_sheet['snoRNA_name']))
cell_lines = rbp_sheet['cell_line'].drop_duplicates().tolist()

def flag(key, default=True):
    """
    On/off option of config.yaml (true/false), also when given on the command line (--config cytoscape=false).
    """
    value = config.get(key, default)
    if isinstance(value, str):
        if value.strip().lower() not in ('true', 'false', 'yes', 'no', '1', '0'):
            raise ValueError(f"config {key}: '{value}' (must be true or false)")
        return value.strip().lower() in ('true', 'yes', '1')
    return bool(value)


#### Optional node annotations ####
node_TPM = flag("node_TPM")
snoRNA_annotations = [col for key, col in (('snoDB_id', 'snodb_id'), ('rfam_id', 'rfam_id'), ('canonical_target', 'canonical_target'))
                   if flag(key)]
snoRNA_annotation_on = bool(snoRNA_annotations)
RBP_function_on = flag("RBP_function")

# files required by the optional annotations that are on
for option, on, keys in (('canonical_target', 'canonical_target' in snoRNA_annotations, ('rRNA_targets', 'snRNA_targets')),
                         ('RBP_function', RBP_function_on, ('ENCORE', 'RBP_manual_annotations'))):
    for key in keys if on else ():
        if not config.get(key) or not os.path.exists(config[key]):
            raise FileNotFoundError(f"config {key}: file '{config.get(key, '')}' not found (required when {option} is true)")

#### Optional network steps ####
network_motifs_on = flag("network_motifs")
cytoscape_on = flag("cytoscape")

#### snoRNA target sources tested separately for snoRNA-RBP target overlap ####
# both: snoGloBe predictions and the HTRRI file are required; snoGloBe: only snoGloBe predictions;
# HTRRI: only the HTRRI file
target_sources = config["snoRNA_target_sources"]
if target_sources not in ('both', 'snoGloBe', 'HTRRI'):
    raise ValueError(f"config snoRNA_target_sources: '{target_sources}' (must be both, snoGloBe or HTRRI)")
overlap_sources = ['snoGloBe','HTRRI'] if target_sources == 'both' else [target_sources]
if 'snoGloBe' in overlap_sources:
    if (snoRNA_sheet['snoGloBe'] == '').all():
        raise ValueError(f"{config['snoRNAs']}: no snoGloBe prediction file in column snoGloBe (required when snoRNA_target_sources is {target_sources})")
    check_files(snoRNA_sheet, 'snoGloBe', config["snoRNAs"])
    no_snoglobe = snoRNA_sheet.loc[snoRNA_sheet['snoGloBe'] == '', 'snoRNA_id'].tolist()
    if no_snoglobe:
        print(f"WARNING: {len(no_snoglobe)} snoRNA(s) without a snoGloBe prediction file, no snoGloBe targets: {', '.join(no_snoglobe)}", file=sys.stderr)

htrri_file = config.get("HTRRI") or ''
if 'HTRRI' in overlap_sources and not os.path.exists(htrri_file):
    raise FileNotFoundError(f"config HTRRI: file '{htrri_file}' not found (required when snoRNA_target_sources is {target_sources})")


#### Shell helpers (genome_size, fisher_counts), sourced by the overlap test rules ####
bed_utils = "workflow/scripts/bed_utils.sh"


#### Input functions ####
def snoglobe_input(wildcards):
    source = getattr(wildcards, 'source', None)
    needed = source == 'snoGloBe' if source else 'snoGloBe' in overlap_sources
    return (snoglobe_path[wildcards.sno] or []) if needed else []


def htrri_input(wildcards):
    source = getattr(wildcards, 'source', None)
    needed = source == 'HTRRI' if source else 'HTRRI' in overlap_sources
    return htrri_file if needed else []


def eclip_input(wildcards):
    return rbp_sheet.loc[rbp_sheet['RBP'] == wildcards.rbp, 'eCLIP'].tolist()


def eclip_cell_lines(wildcards):
    return ' '.join(rbp_sheet.loc[rbp_sheet['RBP'] == wildcards.rbp, 'cell_line'])
