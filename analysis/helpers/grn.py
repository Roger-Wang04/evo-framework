import networkx as nx
from collections import defaultdict
from .genome import DEFAULT_GENE_COLOR_MAP
from matplotlib import colors

def create_grn(grn: dict, gene_color_map: list[(float, float, float)] = None) -> nx.DiGraph:
    """Create a networkx DiGraph from a GRN.

    Args:
        grn: GRN in dict style

    Returns:
        GRN as networkx DiGraph
    """
    if gene_color_map is None:
        gene_color_map = DEFAULT_GENE_COLOR_MAP

    G = nx.MultiDiGraph()

    # First loop to add genes as nodes
    for i, gene in enumerate(grn["vertices"]):
        gene_id = gene["gene_id"]
        color = colors.to_hex(gene_color_map[gene_id])

        G.add_node(i, **gene, color=color)

    # Second loop to add edges
    for i, gene_edges in enumerate(grn["edges"]):
        for edge in gene_edges:
            edge_color = "green" if edge["weight"] == 1.0 else "red"

            G.add_edge(
                edge["vertex_from"]["label"],
                i,
                weight=edge["weight"],
                binding_affinity=edge["binding_affinity"],
                edge_color=edge_color
            )

    return G

def create_compact_grn(grn: dict, gene_color_map: list[(float, float, float)] = None) -> nx.DiGraph:
    """Create a compact networkx DiGraph from a GRN.

    Args:
        grn: GRN in dict style

    Returns:
        GRN as networkx DiGraph
    """
    if gene_color_map is None:
        gene_color_map = DEFAULT_GENE_COLOR_MAP

    G = nx.MultiDiGraph()

    idx_to_gene_map = defaultdict(int)

    # First loop to add genes as nodes
    for i, gene in enumerate(grn["vertices"]):
        gene_id = gene["gene_id"]
        idx_to_gene_map[i] = gene_id
        color = colors.to_hex(gene_color_map[gene_id])

        G.add_node(gene_id, **gene, color=color)

    # Second loop to add edges
    for i, gene_edges in enumerate(grn["edges"]):
        for edge in gene_edges:
            from_gene_id = edge["vertex_from"]["gene_id"]
            to_gene_id = idx_to_gene_map[i]

            edge_color = "green" if edge["weight"] == 1.0 else "red"

            G.add_edge(
                from_gene_id,
                to_gene_id,
                weight=edge["weight"],
                binding_affinity=edge["binding_affinity"],
                edge_color=edge_color
            )

    return G
