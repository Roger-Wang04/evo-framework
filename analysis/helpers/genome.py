import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

DEFAULT_GENE_COLOR_MAP = list(mpl.cm.datad["Set1"]["listed"] + mpl.cm.datad["Set2"]["listed"])

def draw_genome(chromosome: list[dict], gene_color_map: list[(float, float, float)] = None):
    """Visualize a linear genome using matplotlib.

    Args:
        chromosome: An agen't genome
        gene_color_map: Color map to use for coloring genes and TFBSs

    Returns:
        Matplotlib figure and axes
    """
    if gene_color_map is None:
        gene_color_map = DEFAULT_GENE_COLOR_MAP

    #  for i in (0, 1, 2, 3, 4, 5, 6, 9, 10, 11, 12):
        #  gene_color_map[i] = "grey"

    height = 1
    fig, ax = plt.subplots(figsize=(25, 10), dpi=150)
    def draw_tfbs(offset, t, weight):
        width = 0.4
        if weight == -1:
            pts = np.array([[offset + width , height], [offset + width, 0], [offset, height/2]])
        else:
            pts = np.array([[offset, height], [offset, 0], [offset + width, height/2]])
        p = mpl.patches.Polygon(pts, closed=True, linewidth=0.5, ec="black", fc=gene_color_map[t])
        ax.add_patch(p)
        return width

    def draw_gene(offset, t):
        width = 1.25
        r = mpl.patches.FancyBboxPatch((offset, 0), width, height, linewidth=0.5, ec="black", fc=gene_color_map[t], boxstyle="round,pad=0,rounding_size=0.2")
        ax.add_patch(r)
        rx, ry = r.get_x(), r.get_y()
        ax.annotate(t, ((offset + rx + r.get_width())/2, (ry + r.get_height())/2.25), color="black", weight="bold", fontsize=14,
                    ha="center", va="center")

        return width

    offset = 0
    for gene in chromosome:
        for tfbs in gene["tfbss"]:
            offset += draw_tfbs(offset, tfbs["gene_id"], tfbs["weight"])
            offset += 0.05

        offset += draw_gene(offset, gene["id"])
        offset += 0.1 # padding between genes

    ax.axis("scaled")
    ax.set_xlim(0, offset)
    ax.set_aspect('equal')

    plt.axis("off")

    return fig, ax
