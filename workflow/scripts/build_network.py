#!/usr/bin/env python

import os
import time
import pandas as pd
import py4cytoscape as p4c


MOTIF_ZOOM = 1.5 # zoom of every motif view; larger values may cut off the motifs with the most RBPs


def same_zoom(networks, zoom=MOTIF_ZOOM, max_tries=10):
    """
    Center each network view and give all of them the same zoom, so that node sizes are comparable between motifs.
    Cytoscape fits a view to its window some time after the layout, which can undo the zoom or leave the view blank if the
    session is saved first: the zoom is checked after a pause and set again until it holds.
    """
    todo = list(networks)
    for _ in range(max_tries):
        for net in todo:
            pos = p4c.get_node_position(network=net).astype(float)
            x, y = [(pos[c].min() + pos[c].max()) / 2 for c in ['x', 'y']]
            p4c.set_network_zoom_bypass(zoom, bypass=False, network=net)
            p4c.set_network_center_bypass(x, y, bypass=False, network=net)
        time.sleep(2)
        todo = [net for net in networks if abs(float(p4c.get_network_zoom(network=net)) - zoom) > 0.01]
        if not todo:
            return
    raise RuntimeError(f"Could not set the zoom of: {', '.join(todo)}")


def search_network_motifs(motifs):
    """
    Extract double-edged network motifs using Cytoscape.
    """
    motif_names = []
    for i in range(len(motifs)):
        nodes_list = [motifs.loc[i,'snoRNA_id']] + motifs.loc[i,'RBPs'].split(',')
        motif_name = motifs.loc[i,'snoRNA_name'] + '_' + motifs.loc[i,'RBPs'].replace(',', '_')
        p4c.create_subnetwork(nodes=nodes_list, nodes_by_col='id', network="all_interactions", subnetwork_name=motif_name)
        p4c.clear_edge_bends(network=motif_name)
        p4c.layout_network('degree-circle', network=motif_name)
        motif_names.append(motif_name)

    same_zoom(motif_names)

    return


def build_network(nodes,edges,motifs,smk_network):
    p4c.create_network_from_data_frames(nodes, edges, title="original", collection="snoFlake")

    # Create style
    style_name = "snoFlake Style"
    defaults = {'NODE_SHAPE':"ELLIPSE", 'NODE_TRANSPARENCY':255, 'NODE_BORDER_COLOR':"#252525", 'NODE_BORDER_WIDTH':3}
    nodeLabels = p4c.map_visual_property('node label', 'name', 'p')
    p4c.create_visual_style(style_name, defaults, [nodeLabels])
    p4c.set_visual_style(style_name)
    p4c.set_background_color_default('white', style_name='snoFlake Style')

    # Node design
    p4c.set_node_color_mapping('group', ['snoRNA', 'RBP'], ['#0C2C84', '#FECD87'], 'd', style_name='snoFlake Style')
    p4c.set_node_size_mapping('score', ['1','10','100','1000'], [40,60,80,100], 'd', style_name='snoFlake Style')
    p4c.set_node_label_color_mapping('group', ['snoRNA', 'RBP'], ['#0CE7D9', '#252525'], 'd', style_name='snoFlake Style')
    p4c.set_node_font_size_mapping('group', ['snoRNA', 'RBP'], [15, 12], 'd', style_name='snoFlake Style')

    # Edge design
    p4c.set_edge_color_mapping('interaction', ['RBP_binds_snoRNA', 'RBP_binds_RBP', 'snoRNA_RBP_target_overlap'], ['#01665E', '#FEC55F', '#9F9F9F'], 'd', style_name='snoFlake Style')
    p4c.set_edge_opacity_mapping('weight', ['1','10','100','1000'], [140,160,180,200], 'd', style_name='snoFlake Style')
    p4c.set_edge_line_width_mapping('weight', ['1','10','100','1000'], [2,4,6,8], 'd', style_name='snoFlake Style')

    # Network layout
    p4c.layout_network('degree-circle')

    # Filter out nodes with 0 edges
    p4c.create_degree_filter('degree filter', [1,5000], network="original")
    p4c.create_subnetwork(subnetwork_name='all_interactions')
    p4c.bundle_edges(network='all_interactions')
    p4c.clear_selection(network="original")

    # Find network motifs (OPTIONAL)
    if motifs is not None:
        search_network_motifs(motifs)

    p4c.hide_panel('SOUTH')
    p4c.save_session(smk_network)

    return


def network_build(smk):
    nodes = pd.read_csv(smk.input.nodes,sep='\t')
    nodes.rename(columns={"node_id":"id","node_name":"name","node_type":"group","weight":"score"},inplace=True)
    edges = pd.read_csv(smk.input.edges,sep='\t')
    motifs = pd.read_csv(smk.input.motifs[0],sep='\t') if smk.input.motifs else None

    build_network(nodes,edges,motifs,smk.output.network)


if __name__ == '__main__':
    log = open(snakemake.log[0], 'w')
    os.dup2(log.fileno(), 2)
    network_build(snakemake)
