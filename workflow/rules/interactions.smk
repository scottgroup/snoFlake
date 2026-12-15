#############################
## Interactions
## 1. RBP binds snoRNA
## 2. snoRNA-RBP target overlap
## 3. RBP-RBP physical interactions
#############################

rule expressed_background:
    input:
        genes = rules.target_genes_bed.output[0],
        loci = rules.snoRNA_loci.output[0],
        utils = bed_utils
    output:
        mask = "results/interactions/intermediate/snoRNA_RBP_target_overlap/background/expressed_pc_genes.bed",
        genome = "results/interactions/intermediate/snoRNA_RBP_target_overlap/background/expressed_pc_genes.genome"
    log:
        "results/logs/expressed_background.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Build the strand-specific expressed target gene background for the snoRNA-RBP target overlap test."
    shell:
        # merge per strand so shared bases are counted once; snoRNA genes are removed
        "exec 2> {log}; source {input.utils}; "
        "sort -k1,1 -k2,2n {input.genes} | "
        "bedtools merge -s -c 6 -o distinct | awk -v OFS='\\t' '{{print $1,$2,$3,\"background\",0,$4}}' | "
        "bedtools subtract -a stdin -b {input.loci} -s > {output.mask} && "
        "genome_size {output.mask} > {output.genome}"


rule ENCODE_background:
    input:
        rbp = rules.bedtools_merge_ENCODE.output,
        mask = rules.expressed_background.output.mask,
        loci = rules.snoRNA_loci.output[0]
    output:
        temp("results/interactions/intermediate/snoRNA_RBP_target_overlap/background/ENCODE/{rbp}.bed")
    log:
        "results/logs/ENCODE_background/{rbp}.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Restrict ENCODE {wildcards.rbp} interactions to the expressed gene background, excluding peaks on snoRNA genes."
    shell:
        # BED6 only (the peak values after column 6 are for the RBP target table)
        "exec 2> {log}; bedtools intersect -a {input.rbp} -b {input.mask} -s -u | bedtools intersect -a stdin -b {input.loci} -s -v | cut -f1-6 > {output}"


rule snoRNA_RBP_overlap_significance:
    # Each snoRNA target source (snoGloBe, HTRRI) is tested separately;
    # with snoRNA_target_sources: both, a snoRNA-RBP pair is tested once per source
    # and the results are combined in bh_snoRNA_RBP_overlap
    input:
        sno = rules.snoRNA_targets_by_source.output,
        rbp = expand(rules.ENCODE_background.output, rbp=rbp_list),
        mask = rules.expressed_background.output.mask,
        genome = rules.expressed_background.output.genome,
        utils = bed_utils
    output:
        snoRNA_bg = temp("results/interactions/intermediate/snoRNA_RBP_target_overlap/significance/{source}/{sno}_background.bed"),
        counts = "results/interactions/intermediate/snoRNA_RBP_target_overlap/significance/{source}/{sno}_RBP.tsv"
    wildcard_constraints:
        source = "snoGloBe|HTRRI"
    params:
        rbps = rbp_list
    log:
        "results/logs/snoRNA_RBP_overlap_significance/{source}/{sno}.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Compute contingency tables for {wildcards.sno}-RBP target overlap ({wildcards.source} targets) against the expressed gene background."
    shell:
        # fisher_counts (scripts/bed_utils.sh): bedtools fisher contingency table with each target counted once
        "exec 2> {log}; source {input.utils}; "
        "bedtools intersect -a {input.sno} -b {input.mask} -s -u > {output.snoRNA_bg} && "
        "echo -e \"snoRNA\tRBP\tsnoRNA_target_source\tn11\tn12\tn21\tn22\" > {output.counts} && "
        "beds=({input.rbp}); rbps=({params.rbps}); "
        "for i in ${{!beds[@]}}; do "
        "fisher_counts {output.snoRNA_bg} ${{beds[$i]}} {input.genome} {wildcards.sno} ${{rbps[$i]}} {wildcards.source} >> {output.counts}; "
        "done"


rule bh_snoRNA_RBP_overlap:
    input:
        all = expand(rules.snoRNA_RBP_overlap_significance.output.counts, sno=snoRNA_list, source=overlap_sources)
    output:
        tests = "results/interactions/snoRNA_RBP_target_overlap/all_snoRNA_RBP_overlap_tests.tsv",
        bh = temp("results/interactions/snoRNA_RBP_target_overlap/bh_snoRNA_RBP_overlap.tsv")
    params:
        fdr = config['snoRNA_RBP_overlap_fdr']
    log:
        "results/logs/bh_snoRNA_RBP_overlap.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Compute exact one-sided Fisher p-values, apply the Benjamini–Hochberg procedure jointly to all snoRNA_RBP_overlap tests."
    script:
        "../scripts/bh_snoRNA_RBP_overlap.py"


rule snoRNA_RBP_shared_genes:
    input:
        edges = rules.bh_snoRNA_RBP_overlap.output.bh,
        sno = expand(rules.snoRNA_targets_by_source.output, sno=snoRNA_list, source=overlap_sources),
        rbp = expand(rules.ENCODE_background.output, rbp=rbp_list),
        mask = rules.expressed_background.output.mask,
        genes = rules.target_genes_bed.output[0]
    output:
        edges = "results/interactions/snoRNA_RBP_target_overlap/snoRNA_RBP_target_overlap.tsv",
        genes = "results/interactions/snoRNA_RBP_target_overlap/snoRNA_RBP_shared_genes.tsv"
    params:
        sources = overlap_sources
    resources:
        mem_mb = 1000
    log:
        "results/logs/snoRNA_RBP_shared_genes.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Count the target genes shared by each significant snoRNA-RBP pair, per snoRNA target source."
    script:
        "../scripts/snoRNA_RBP_shared_genes.py"


#### Exon/intron labels of snoRNA_RBP_target_overlap edges (annotation only, in a separate file: edges are unchanged) ####
# The overlap test is repeated separately in the exons and in the introns of the expressed gene background, to show
# where the shared targets of a snoRNA-RBP pair are enriched. Each snoRNA target is assigned to one region by its
# midpoint; an RBP peak is kept in every region it overlaps, so no target-peak overlap is lost at exon-intron boundaries.


rule region_background:
    input:
        mask = rules.expressed_background.output.mask,
        genes = rules.target_genes_bed.output[0],
        gtf = config['gtf'],
        utils = bed_utils
    output:
        exon = "results/interactions/intermediate/snoRNA_RBP_target_overlap/background/exon.bed",
        intron = "results/interactions/intermediate/snoRNA_RBP_target_overlap/background/intron.bed",
        exon_genome = "results/interactions/intermediate/snoRNA_RBP_target_overlap/background/exon.genome",
        intron_genome = "results/interactions/intermediate/snoRNA_RBP_target_overlap/background/intron.genome"
    log:
        "results/logs/region_background.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Split the expressed gene background into exons and introns."
    shell:
        # exons of the expressed target genes, merged per strand
        "exec 2> {log}; source {input.utils}; "
        "awk -F'\\t' -v OFS='\\t' 'NR==FNR {{ split($4, n, \"|\"); g[n[1]]=1; next }} $3==\"exon\" {{ match($9, /gene_id \"[^\"]+\"/); id=substr($9, RSTART+9, RLENGTH-10); "
        "if (id in g) print $1, $4-1, $5, \"exon\", 0, $7 }}' {input.genes} {input.gtf} | sort -k1,1 -k2,2n | "
        "bedtools merge -s -c 6 -o distinct | awk -v OFS='\\t' '{{print $1,$2,$3,\"exon\",0,$4}}' | "
        "bedtools intersect -a stdin -b {input.mask} -s | sort -k1,1 -k2,2n | "
        "bedtools merge -s -c 6 -o distinct | awk -v OFS='\\t' '{{print $1,$2,$3,\"exon\",0,$4}}' > {output.exon} && "
        # introns: rest of the background
        "bedtools subtract -a {input.mask} -b {output.exon} -s | awk -v OFS='\\t' '{{print $1,$2,$3,\"intron\",0,$6}}' > {output.intron} && "
        "genome_size {output.exon} > {output.exon_genome} && "
        "genome_size {output.intron} > {output.intron_genome}"


rule ENCODE_region:
    input:
        rbp = rules.ENCODE_background.output,
        exon = rules.region_background.output.exon,
        intron = rules.region_background.output.intron
    output:
        exon = temp("results/interactions/intermediate/snoRNA_RBP_target_overlap/region/ENCODE/{rbp}_exon.bed"),
        intron = temp("results/interactions/intermediate/snoRNA_RBP_target_overlap/region/ENCODE/{rbp}_intron.bed")
    log:
        "results/logs/ENCODE_region/{rbp}.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Split ENCODE {wildcards.rbp} peaks by exon and intron (a peak overlapping both is kept in both)."
    shell:
        "exec 2> {log}; bedtools intersect -a {input.rbp} -b {input.exon} -s -u > {output.exon} && "
        "bedtools intersect -a {input.rbp} -b {input.intron} -s -u > {output.intron}"


rule snoRNA_RBP_region_significance:
    input:
        sno = rules.snoRNA_targets_by_source.output,
        mask = rules.expressed_background.output.mask,
        exon = rules.region_background.output.exon,
        intron = rules.region_background.output.intron,
        exon_genome = rules.region_background.output.exon_genome,
        intron_genome = rules.region_background.output.intron_genome,
        rbp_exon = expand(rules.ENCODE_region.output.exon, rbp=rbp_list),
        rbp_intron = expand(rules.ENCODE_region.output.intron, rbp=rbp_list),
        utils = bed_utils
    output:
        exon = temp("results/interactions/intermediate/snoRNA_RBP_target_overlap/region/{source}/{sno}_exon.bed"),
        intron = temp("results/interactions/intermediate/snoRNA_RBP_target_overlap/region/{source}/{sno}_intron.bed"),
        counts = "results/interactions/intermediate/snoRNA_RBP_target_overlap/region/{source}/{sno}_RBP.tsv"
    wildcard_constraints:
        source = "snoGloBe|HTRRI"
    params:
        rbps = rbp_list
    log:
        "results/logs/snoRNA_RBP_region_significance/{source}/{sno}.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Compute exon and intron contingency tables for {wildcards.sno}-RBP target overlap ({wildcards.source} targets)."
    shell:
        "exec 2> {log}; source {input.utils}; "
        "declare -A region=([exon]={input.exon} [intron]={input.intron}) targets=([exon]={output.exon} [intron]={output.intron}) "
        "genome=([exon]={input.exon_genome} [intron]={input.intron_genome}); "
        "declare -A peaks=([exon]=\"{input.rbp_exon}\" [intron]=\"{input.rbp_intron}\"); "
        "rbps=({params.rbps}); "
        # targets in the background, assigned to the region containing their midpoint (each target counted once)
        "bedtools intersect -a {input.sno} -b {input.mask} -s -u | "
        "awk -v OFS='\\t' '{{m=int(($2+$3)/2); print $1,m,m+1,$1\":\"$2\":\"$3\":\"$6,0,$6}}' > {output.counts}.mid && "
        "for r in exon intron; do "
        "bedtools intersect -a {output.counts}.mid -b ${{region[$r]}} -s -u | cut -f4 | "
        "awk -F: -v OFS='\\t' '{{print $1,$2,$3,\"{wildcards.sno}\",0,$4}}' | sort -k1,1 -k2,2n > ${{targets[$r]}}; "
        "done && rm -f {output.counts}.mid && "
        "echo -e \"snoRNA\tRBP\tsnoRNA_target_source\tregion\tn11\tn12\tn21\tn22\" > {output.counts} && "
        "for r in exon intron; do "
        "[ -s ${{targets[$r]}} ] || continue; " # no target of this snoRNA in this region: not testable
        "beds=(${{peaks[$r]}}); "
        "for i in ${{!beds[@]}}; do "
        "[ -s ${{beds[$i]}} ] || continue; "
        "fisher_counts ${{targets[$r]}} ${{beds[$i]}} ${{genome[$r]}} {wildcards.sno} ${{rbps[$i]}} {wildcards.source} $r >> {output.counts}; "
        "done; done"


rule snoRNA_RBP_region:
    input:
        all = expand(rules.snoRNA_RBP_region_significance.output.counts, sno=snoRNA_list, source=overlap_sources),
        edges = rules.bh_snoRNA_RBP_overlap.output.bh
    output:
        labels = "results/interactions/snoRNA_RBP_target_overlap/snoRNA_RBP_region.tsv"
    params:
        fdr = config['snoRNA_RBP_region_fdr'],
        sources = overlap_sources
    log:
        "results/logs/snoRNA_RBP_region.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Test exon and intron target overlap and label snoRNA_RBP_target_overlap edges by region."
    script:
        "../scripts/snoRNA_RBP_region.py"


rule filter_STRING:
    input:
        interactions = config['STRING_interactions'],
        info = config['STRING_info']
    output:
        interactions = temp("results/interactions/intermediate/STRING/protein_physical_interactions.tsv"),
        info = temp("results/interactions/intermediate/STRING/protein_info.tsv")
    params:
        score_thres = config["STRING"]
    log:
        "results/logs/filter_STRING.log"
    message:
        "Extract STRING physical binding interactions that are above the combined score threshold {params.score_thres}."
    shell:
        "exec 2> {log}; echo -e \"protein1\tprotein2\tcombined_score\" > {output.interactions} && "
        "gunzip -c {input.interactions} | awk \'(NR>1 && $3>={params.score_thres}) {{print}}\' >> {output.interactions} && "
        "gunzip -c {input.info} > {output.info}"


rule RBP_binds_RBP:
    input:
        interactions = rules.filter_STRING.output.interactions,
        info = rules.filter_STRING.output.info
    output:
        "results/interactions/RBP_binds_RBP/RBP_binds_RBP.tsv"
    params:
        RBP_list = rbp_list
    log:
        "results/logs/RBP_binds_RBP.log"
    conda:
        "../envs/bedtools.yaml"
    message:
        "Extract RBP-RBP physical binding interactions of interest."
    script:
        "../scripts/RBP_binds_RBP.py"


rule RBP_binds_snoRNA:
    input:
        peaks = expand(rules.filter_ENCODE.output, rbp=rbp_list),
        snoRNAs = config['snoRNAs'],
        fasta = config['fasta']
    output:
        edges = "results/interactions/RBP_binds_snoRNA/RBP_binds_snoRNA.tsv",
        peaks = "results/interactions/RBP_binds_snoRNA/RBP_binds_snoRNA_peaks.tsv"
    params:
        cell_lines = cell_lines
    conda:
        "../envs/bedtools.yaml"
    log:
        "results/logs/RBP_binds_snoRNA.log"
    message:
        "Find ENCODE RBPs that bind to snoRNAs, with the cell lines supporting each interaction."
    script:
        "../scripts/RBP_binds_snoRNA.py"
