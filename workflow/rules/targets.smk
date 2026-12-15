#############################
## Targets: filtered eCLIP peaks (RBP targets), snoRNA targets per source, snoRNA loci excluded from both,
## expressed target genes (BED), and the processed target tables for users
#############################

rule filter_ENCODE:
    input:
        eclip_input
    output:
        temp("results/interactions/intermediate/ENCODE_peaks/{rbp}.bed")
    params:
        cell_lines = eclip_cell_lines,
        log2FC_thres = config["ENCODE_log2FC"], # col 7: log2 fold enrichment
        log10p_thres = config["ENCODE_log10p"] # col 8: -log10(p-value)
    log:
        "results/logs/filter_ENCODE/{rbp}.log"
    conda:
        "../envs/python.yaml"
    message:
        "Filter raw ENCODE {wildcards.rbp} data by log2 fold enrichment >= {params.log2FC_thres} and -log10(p-value) >= {params.log10p_thres}, labeling each peak with its cell line."
    script:
        "../scripts/filter_ENCODE.py"


rule bedtools_merge_ENCODE:
    # Merge peaks across replicates and cell lines into one binding site set per RBP (per strand).
    input:
        rules.filter_ENCODE.output
    output:
        temp("results/interactions/intermediate/ENCODE/{rbp}.bed")
    log:
        "results/logs/bedtools_merge_ENCODE/{rbp}.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Bedtools merge ENCODE {wildcards.rbp} interactions."
    shell:
        "exec 2> {log}; bedtools merge -s -c 6,4,5,7 -o distinct,collapse,collapse,collapse -i {input} | "
        "awk -F'\\t' -v OFS='\\t' -v rbp=\"{wildcards.rbp}\" '{{ n=split($6, p, \",\"); m=p[1]+0; for (i=2; i<=n; i++) if (p[i]+0>m) m=p[i]+0; "
        "print $1, $2, $3, rbp, sprintf(\"%.10g\", m), $4, $5, $6, $7 }}' | sort -k1,1 -k2,2n -k6,6 > {output}"


rule snoRNA_loci:
    # snoRNA and scaRNA genes per strand. eCLIP reads and snoRNA targets on these genes cannot be
    # told apart from the mature snoRNA, so they are excluded from the expressed gene background,
    # the snoRNA targets and the RBP peaks of the overlap test.
    input:
        gtf = config['gtf'],
        snodb = config['snoDB']
    output:
        "results/interactions/intermediate/snoRNA_RBP_target_overlap/background/snoRNA_loci.bed"
    log:
        "results/logs/snoRNA_loci.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Collect snoRNA and scaRNA gene coordinates (GTF and snoDB) to exclude from the snoRNA-RBP target overlap test."
    script:
        "../scripts/snoRNA_loci.py"


rule target_genes_bed:
    input:
        config['target_genes']
    output:
        "results/interactions/intermediate/target_genes.bed"
    log:
        "results/logs/target_genes_bed.log"
    conda:
        "../envs/python.yaml"
    message:
        "Convert the expressed target genes to BED."
    script:
        "../scripts/target_genes_bed.py"


rule RBP_target_table:
    input:
        sites = rules.bedtools_merge_ENCODE.output[0],
        genes = rules.target_genes_bed.output[0],
        loci = rules.snoRNA_loci.output[0]
    output:
        "results/interactions/RBP_targets/{rbp}.tsv"
    params:
        cell_lines = cell_lines
    log:
        "results/logs/RBP_target_table/{rbp}.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Write processed RBP-target interactions of {wildcards.rbp}."
    script:
        "../scripts/RBP_target_table.py"


rule snoRNA_target_table:
    input:
        snoglobe = snoglobe_input,
        htrri = htrri_input,
        genes = rules.target_genes_bed.output[0],
        loci = rules.snoRNA_loci.output[0]
    output:
        "results/interactions/snoRNA_targets/{sno}.tsv"
    params:
        snoRNA_name = lambda w: snoRNA_name[w.sno],
        snoglobe_thres = config["snoGloBe_score"],
        support_thres = config["HTRRI_reads"],
        samples_thres = config["HTRRI_samples"],
        biotypes = config["target_biotypes"],
        sources = overlap_sources
    resources:
        mem_mb = 1000
    log:
        "results/logs/snoRNA_target_table/{sno}.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Write processed snoRNA-target interactions of {wildcards.sno} ({params.sources})."
    script:
        "../scripts/snoRNA_target_table.py"


rule snoRNA_targets_by_source:
    input:
        snoglobe = snoglobe_input,
        htrri = htrri_input,
        loci = rules.snoRNA_loci.output[0]
    output:
        "results/interactions/intermediate/snoRNA_targets/{source}/{sno}.bed"
    wildcard_constraints:
        source = "snoGloBe|HTRRI"
    params:
        snoglobe_thres = config["snoGloBe_score"],
        support_thres = config["HTRRI_reads"],
        samples_thres = config["HTRRI_samples"],
        biotypes = config["target_biotypes"]
    resources:
        mem_mb = 1000
    log:
        "results/logs/snoRNA_targets_by_source/{source}/{sno}.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Format {wildcards.source} snoRNA interactions for {wildcards.sno} to test snoRNA-RBP target overlap separately per source."
    script:
        "../scripts/snoRNA_targets_by_source.py"
