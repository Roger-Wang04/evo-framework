import networkx as nx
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

    # Initially add all genes as nodes in the graph
    for i, gene in enumerate(chromosome):
        gene_id_copies_idxs[gene["id"]].append(i)

        color = colors.to_hex(gene_color_map[gene["id"]])
        G.add_node(i, **gene, color=color)

    # Then add the edges
    for i, gene in enumerate(chromosome):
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

    # Initially add all genes as nodes in the graph
    for gene in chromosome:
        color = colors.to_hex(gene_color_map[gene["id"]])
        G.add_node(gene["id"], **gene, color=color)

    # Then add the edges
    for gene in chromosome:
        for tfbs in gene["tfbss"]:
            if G.has_node(tfbs["gene_id"]):
                # Gene of TFBS is in genome, draw edges from all genes
                edge_color = "green" if tfbs["weight"] == 1.0 else "red"

                G.add_edge(tfbs["gene_id"], gene["id"], edge_color=edge_color, **tfbs)

    return G
