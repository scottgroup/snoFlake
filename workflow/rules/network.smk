#############################
## Network: node and edge tables
## OPTIONAL: network motifs, Cytoscape session
#############################

rule network_data:
    input:
        RBP_binds_snoRNA = rules.RBP_binds_snoRNA.output.edges,
        RBP_binds_RBP = rules.RBP_binds_RBP.output[0],
        snoRNA_RBP_target_overlap = rules.snoRNA_RBP_shared_genes.output.edges,
        snoRNA = config["snoRNAs"],
        RBP = config["RBPs"],
        snoRNA_annotation = rules.snoRNA_annotation.output if snoRNA_annotation_on else [], # OPTIONAL
        RBP_function = rules.RBP_function.output if RBP_function_on else [] # OPTIONAL
    output:
        nodes = "results/networks/nodes.tsv",
        edges = "results/networks/edges.tsv"
    params:
        node_TPM = node_TPM
    log:
        "results/logs/network_data.log"
    conda:
        "../envs/python.yaml"
    message:
        "Gather node and edge data of the snoRNA-RBP interaction network."
    script:
        "../scripts/network_data.py"


rule network_motifs:
    input:
        edges = rules.network_data.output.edges,
        snoRNAs = config["snoRNAs"]
    output:
        network_motifs = "results/networks/network_motifs.tsv"
    log:
        "results/logs/network_motifs.log"
    conda:
        "../envs/python.yaml"
    message:
        "Search for double-edged network motifs."
    script:
        "../scripts/network_motifs.py"


rule build_network:
    input:
        nodes = rules.network_data.output.nodes,
        edges = rules.network_data.output.edges,
        motifs = rules.network_motifs.output if network_motifs_on else [] # OPTIONAL
    output:
        network = "results/networks/snoFlake.cys"
    log:
        "results/logs/build_network.log"
    conda:
        "../envs/cytoscape.yaml"
    message:
        "Build the snoRNA-RBP interaction network via Cytoscape."
    script:
        "../scripts/build_network.py"
