#############################
## Annotations (OPTIONAL): snoRNA nodes (snoDB id, Rfam id, canonical target) and RBP nodes (function groups)
#############################

rule snoRNA_annotation:
    input:
        snoRNAs = config["snoRNAs"],
        snodb = config["snoDB"],
        rRNA_targets = (config.get("rRNA_targets") or []) if 'canonical_target' in snoRNA_annotations else [],
        snRNA_targets = (config.get("snRNA_targets") or []) if 'canonical_target' in snoRNA_annotations else []
    output:
        temp("results/networks/intermediate/snoRNA_annotation.tsv")
    params:
        columns = snoRNA_annotations
    log:
        "results/logs/snoRNA_annotation.log"
    conda:
        "../envs/python.yaml"
    message:
        "Annotate snoRNA nodes ({params.columns})."
    script:
        "../scripts/snoRNA_annotation.py"


rule RBP_function:
    input:
        RBPs = config['RBPs'],
        encore_matrix = config.get('ENCORE') or [],
        manual = config.get('RBP_manual_annotations') or []
    output:
        RBP_anno = temp("results/networks/intermediate/RBP_function.tsv")
    log:
        "results/logs/RBP_function.log"
    conda:
        "../envs/python.yaml"
    message:
        "Assign function groups to RBP nodes (ENCORE and manual annotations)."
    script:
        "../scripts/RBP_function.py"
