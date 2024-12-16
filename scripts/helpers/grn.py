import networkx as nx
import numpy as np
import pydot
from copy import deepcopy
from collections import defaultdict
from .genome import DEFAULT_GENE_COLOR_MAP
from matplotlib import colors

def grn_from_chromosome(
    chromosome: dict,
    gene_color_map: list[(float, float, float)] = None) -> nx.MultiDiGraph:
    """Create a networkx DiGraph from a GRN.

    Args:
        chromosome: Chromosome dict

    Returns:
        GRN as networkx MultiDiGraph
    """
    if gene_color_map is None:
        gene_color_map = DEFAULT_GENE_COLOR_MAP

    G = nx.MultiDiGraph()

    # Track indices of genes with the same gene type
    gene_id_copies_idxs = defaultdict(list)

    # Ensure the nodes are in consistent order by their gene id
    sorted_chromosome = sorted(chromosome, key=lambda gene: gene["id"])

    # Initially add all genes as nodes in the graph
    for i, gene in enumerate(sorted_chromosome):
        gene_id_copies_idxs[gene["id"]].append(i)

        color = colors.to_hex(gene_color_map[gene["id"]])
        G.add_node(i, **gene, color=color)

    # Then add the edges
    for i, gene in enumerate(sorted_chromosome):
        for tfbs in gene["tfbss"]:
            gene_copies = gene_id_copies_idxs.get(tfbs["gene_id"])

            if gene_copies:
                # Gene of TFBS is in genome, draw edges from all genes
                edge_color = "green" if tfbs["weight"] == 1.0 else "red"

                for gene_copy in gene_copies:
                    G.add_edge(gene_copy, i, edge_color=edge_color, **tfbs)

    return G

def grn_from_chromosome_compact(
    chromosome: dict,
    gene_color_map: list[(float, float, float)] = None) -> nx.MultiDiGraph:
    """Create a networkx DiGraph from a GRN.

    Args:
        chromosome: Chromosome dict

    Returns:
        Compact GRN as networkx MultiDiGraph
    """
    if gene_color_map is None:
        gene_color_map = DEFAULT_GENE_COLOR_MAP

    G = nx.MultiDiGraph()

    # Track indices of genes with the same gene type
    gene_id_copies_idxs = defaultdict(list)

    # Ensure the nodes are in consistent order by their gene id
    sorted_chromosome = sorted(chromosome, key=lambda gene: gene["id"])

    # Initially add all genes as nodes in the graph
    for gene in sorted_chromosome:
        color = colors.to_hex(gene_color_map[gene["id"]])
        G.add_node(gene["id"], **gene, color=color)

    # Then add the edges
    for gene in sorted_chromosome:
        for tfbs in gene["tfbss"]:
            if G.has_node(tfbs["gene_id"]):
                # Gene of TFBS is in genome, draw edges from all genes
                edge_color = "green" if tfbs["weight"] == 1.0 else "red"

                G.add_edge(tfbs["gene_id"], gene["id"], edge_color=edge_color, **tfbs)

    return G

def grn_to_graphviz(grn: nx.MultiDiGraph, color_map: dict[int, str] = None) -> pydot.core.Dot:
    grn_clean = deepcopy(grn)

    for node, data in grn_clean.nodes(data=True):
        node_id = data["id"]

        keys = list(data.keys())
        for k in keys:
            del grn_clean.nodes[node][k]

        grn_clean.nodes[node]["id"] = str(node_id)

    G = nx.nx_pydot.to_pydot(grn_clean)

    for i, node in enumerate(G.get_node_list()):
        gene_id = int(node.get("id"))

        node.set("style", "filled")
        node.set_shape("circle")
        node.set_label(node.get("id"))
        node.set("fixedsize", "true")
        node.set("width", 0.6)
        node.set("fontname", "Sans")
        node.set("fontsize", 18)
        node.set("fontcolor", "white")

        if color_map is not None:
            color = color_map[i]
            node.set("color", f"{color}")
            node.set("fillcolor", f"{color}")
            node.set("fontcolor", "grey")
        else:
            if gene_id == 0:
                node.set("color", "#E65C5C")
                node.set("fillcolor", "#E65C5C")
            elif gene_id == 7:
                node.set("color", "#800080")
                node.set("fillcolor", "#800080")
            elif gene_id == 8:
                node.set("color", "#FFE699")
                node.set("fillcolor", "#FFE699")
                node.set("fontcolor", "black")
            else:
                if 0 < gene_id <= 2:
                    # diffusing
                    node.set("color", "#045893")
                    node.set("fillcolor", "#045893")
                elif 2 < gene_id <= 5:
                    # signal
                    node.set("color", "#DB6100")
                    node.set("fillcolor", "#DB6100")
                else:
                    # immobile
                    node.set("color", "#318E2D")
                    node.set("fillcolor", '#318E2D')

    for edge in G.get_edge_list():
        edge.set("penwidth", 1.7)
        edge.set("arrowsize", 1)

        weight = float(edge.get("weight"))
        if weight == -1.0:
            edge.set("arrowhead", "tee")
            edge.set("color", "#b01313")
        else:
            edge.set("color", "#2b8c23")

    return G

def highlight_conserved_graphviz(G, conserved_adj):
    nonzeros = np.nonzero(conserved_adj)
    nonzero_genes = set()
    for dim_nz in nonzeros:
        nonzero_genes.update(set(dim_nz))

    nonzero_edges = list(zip(*nonzeros))

    for node in G.get_node_list():
        gene_id = int(node.get("id"))

        if gene_id not in nonzero_genes:
            node_color = node.get("fillcolor")

            node.set("color", f"{node_color}40")
            node.set("fillcolor", f"{node_color}40")

    for edge in G.get_edge_list():
        src = int(G.get_node(edge.get_source())[0].get("id"))
        dest = int(G.get_node(edge.get_destination())[0].get("id"))
        edge_idx = (src, dest)

        if edge_idx not in nonzero_edges:
            edge_color = edge.get("color")
            edge_penwidth = edge.get("penwidth")

            edge.set("color", f"{edge_color}40")
            edge.set("penwidth", edge_penwidth / 2.0)

    return G

def adjacency_divergence(adj_A, adj_B):
    nnzs = np.count_nonzero(adj_A) + np.count_nonzero(adj_B)

    return np.count_nonzero(adj_A - adj_B) / nnzs

def highlight_conserved_graphviz(G, conserved_adj):
    nonzeros = np.nonzero(conserved_adj)
    nonzero_genes = set()
    for dim_nz in nonzeros:
        nonzero_genes.update(set(dim_nz))

    nonzero_edges = list(zip(*nonzeros))

    for node in G.get_node_list():
        gene_id = int(node.get("id"))

        if gene_id not in nonzero_genes:
            node_color = node.get("fillcolor")

            node.set("color", f"{node_color}40")
            node.set("fillcolor", f"{node_color}40")

    for edge in G.get_edge_list():
        src = int(G.get_node(edge.get_source())[0].get("id"))
        dest = int(G.get_node(edge.get_destination())[0].get("id"))
        edge_idx = (src, dest)

        if edge_idx not in nonzero_edges:
            edge_color = edge.get("color")
            edge_penwidth = edge.get("penwidth")

            edge.set("color", f"{edge_color}40")
            edge.set("penwidth", edge_penwidth / 2.0)

    return G
