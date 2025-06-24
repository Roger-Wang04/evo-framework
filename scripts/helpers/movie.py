import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import sys
from matplotlib.patches import Polygon
import tempfile
import math
import os
from matplotlib.collections import PatchCollection
from matplotlib.colors import LinearSegmentedColormap
from mpl_toolkits.axes_grid1 import make_axes_locatable

def make_movie(development, cells, output_path, cmap=mpl.cm.magma, n_genes=12,
               every_frame=1):
    fig, axs = plt.subplots(nrows=3, ncols=5, figsize=(10.5, 2.0833333333333335*3), dpi=300)

    artists = []
    collections = []
    for i in range(n_genes):
        ax = axs.flat[i]
        ax.set_xlim(-5, 85)
        ax.set_ylim(3, 93)

        prot_artists = []
        for cell in cells:
            prot_artists.append(Polygon(cell["edges"]))

        p = PatchCollection(prot_artists)
        collections.append(p)
        ax.add_collection(p)
        p.set_cmap(cmap)

        # Axes titles
        if i in (7, 8):
            ax.set_title(f"[{i}]", color="red", fontweight="bold", fontsize=15)
        elif i in (0, 1, 2):
            ax.set_title(f"{i}", color="blue", fontsize=15)
        elif i in (3, 4, 5):
            ax.set_title(f"{i}", color="orange", fontsize=15)
        else:
            ax.set_title(f"{i}", fontsize=15)

    for ax in axs.flat:
        ax.axis("off")

    sample_frames = development["samples"][::every_frame]

    max_protein_concs = []
    for i in range(n_genes):
        max_protein = 0.0
        for _, sample in sample_frames:
            max_protein = max(max_protein, np.max(sample["protein_states"][i]))

        max_protein_concs.append(max_protein)

    with tempfile.TemporaryDirectory() as tmp_dir:
        for t, sample in sample_frames:
            for i in range(n_genes):
                ax = axs.flat[i]
                p_min = 0
                p_max = max_protein_concs[i]

                norm = mpl.colors.Normalize(vmin=p_min, vmax=p_max)

                protein_concs = sample["protein_states"][i]
                collections[i].set_facecolor(cmap(norm(protein_concs)))

            filename = f"{tmp_dir}/{t:04}.png"
            plt.savefig(filename, dpi=300)

        os.system(f"ffmpeg -y -framerate 14 -pattern_type glob -i '{tmp_dir}/*.png' -vf 'tpad=stop_mode=clone:stop_duration=1,pad=ceil(iw/2)*2:ceil(ih/2)*2' -c:v libx264 -pix_fmt yuv420p {output_path}")

# https://matplotlib.org/2.0.2/users/colormapnorms.html
class MidpointNormalize(mpl.colors.Normalize):
    def __init__(self, vmin=None, vmax=None, midpoint=None, clip=False):
        self.midpoint = midpoint
        mpl.colors.Normalize.__init__(self, vmin, vmax, clip)

    def __call__(self, value, clip=None):
        # I'm ignoring masked values and all kinds of edge cases to make a
        # simple example...
        x, y = [self.vmin, self.midpoint, self.vmax], [0, 0.5, 1]
        return np.ma.masked_array(np.interp(value, x, y))

def min_max_W(samples, jac_shape, cells, jac_key="jac", magnitude=False):
    tot_minW, tot_maxW = sys.float_info.max, sys.float_info.min

    for sample in samples:
        if len(sample[1][jac_key]) == 0:
            continue

        W = jact_matrix(sample[1][jac_key], jac_shape)
        for j in range(W.shape[2]):
            if magnitude:
                vs_j = np.sum(np.abs(W[:,:,j,:]), axis=(2, 1))
            else:
                vs_j = np.sum(W[:,:,j,:], axis=(2, 1))

            minW, maxW = min(vs_j), max(vs_j)
            tot_minW = min(minW, tot_minW)
            tot_maxW = max(maxW, tot_maxW)

    if magnitude:
        tot_minW = 0.0

    return tot_minW, tot_maxW

def min_max_W_inds(samples, jac_shape, cells, jac_key="jac", magnitude=False):
    tot_minW, tot_maxW = [], []

    for sample in samples:
        if len(sample[1][jac_key]) == 0:
            continue

        W = jact_matrix(sample[1][jac_key], jac_shape)
        for j in range(W.shape[2]):
            if magnitude:
                vs_j = np.sum(np.abs(W[:,:,j,:]), axis=(2, 1))
            else:
                vs_j = np.sum(W[:,:,j,:], axis=(2, 1))

            minW, maxW = min(vs_j), max(vs_j)
            if magnitude:
                tot_minW.append(0.0)
            else:
                tot_minW.append(minW)
            tot_maxW.append(maxW)

    return tot_minW, tot_maxW

def jact_matrix(jac, shape):
    m = np.zeros(shape)

    for *s, v in jac:
        m[tuple(s)] = v

    return m

def make_jac_movie(development, jac, jac_shape, run_params, cells, output_path,
                   n_genes=12, cmap=mpl.cm.magma, jac_cmap_neg=None,
                   jac_cmap_pos=None,
                   jac_key="jac", magnitude=False):
    if jac_cmap_neg is None:
        jac_cmap_neg = LinearSegmentedColormap.from_list("Custom", ["#9c9cdb00", "#0000dbff"], N=1000)
    if jac_cmap_pos is None:
        jac_cmap_pos = LinearSegmentedColormap.from_list("Custom", ["#db626200", "#db0000ff"], N=1000)

    fig, axs = plt.subplots(ncols=3 * 2, nrows=4, figsize=(5 * 3 * 2.2, 5.4 * 4.0),
                            dpi=100)

    axs_dev = axs[:,:3]
    axs_jac = axs[:,3:]

    # protein, positive jac, negative jac
    collections = ([], [], [])

    for i in range(n_genes):
        axs_l = [axs_dev.flat[i], axs_jac.flat[i]]

        for ti, ax in enumerate(axs_l):
            ax.set_xlim(-5, 85)
            ax.set_ylim(3, 93)

            if ti == 0:
                prot_artists = []
                for cell in cells:
                    prot_artists.append(Polygon(cell["edges"]))

                p = PatchCollection(prot_artists)
                collections[ti].append(p)
                ax.add_collection(p)
            else:
                pos_artists = []
                neg_artists = []

                for cell in cells:
                    pos_artists.append(Polygon(cell["edges"]))
                    neg_artists.append(Polygon(cell["edges"]))

                pos_p = PatchCollection(pos_artists)
                neg_p = PatchCollection(neg_artists)
                collections[ti].append(pos_p)
                collections[ti + 1].append(neg_p)
                ax.add_collection(pos_p)
                ax.add_collection(neg_p)

            # Axes titles
            if i in (7, 8):
                ax.set_title(f"[{i}]", color="red", fontweight="bold", fontsize=15)
            elif i in (0, 1, 2):
                ax.set_title(f"{i}", color="blue", fontsize=15)
            elif i in (3, 4, 5):
                ax.set_title(f"{i}", color="orange", fontsize=15)
            else:
                ax.set_title(f"{i}", fontsize=15)

    for ax in axs.flat:
        ax.axis("off")

    max_protein_concs = []
    for i in range(n_genes):
        max_protein = 0.0
        for _, sample in development:
            max_protein = max(max_protein, np.max(sample["protein_states"][i]))

        max_protein_concs.append(max_protein)

    # minW, maxW = min_max_W(jac, jac_shape, cells, jac_key=jac_key, magnitude=magnitude)
    minWs, maxWs = min_max_W_inds(jac, jac_shape, cells, jac_key=jac_key, magnitude=magnitude)

    for j in range(n_genes):
        ax = axs_jac.flat[j]
        if magnitude:
            norm = mpl.colors.Normalize(vmin=0, vmax=maxWs[j])

            divider = make_axes_locatable(ax)
            cax = divider.append_axes('bottom', size='5%', pad=0.05)

            fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=mpl.cm.coolwarm), cax=cax, orientation='horizontal')
        else:
            max_all = max(abs(minWs[j]), maxWs[j])
            norm = mpl.colors.Normalize(vmin=0, vmax=max_all)

            divider = make_axes_locatable(ax)
            cax1 = divider.append_axes('bottom', size='5%', pad=0.05)
            # cax2 = divider.append_axes('bottom', size='5%', pad=0.05)

            fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=jac_cmap_pos), cax=cax1, orientation='horizontal')
            # fig.colorbar(mpl.cm.ScalarMappable(norm=norm_neg, cmap=jac_cmap_neg), cax=cax2, orientation='horizontal')

    with tempfile.TemporaryDirectory() as tmp_dir:
        for t, (dev_sample, jac_sample) in enumerate(zip(development, jac)):
            # development first
            protein_states = np.array(dev_sample[1]["protein_states"]).T

            for j in range(n_genes):
                ax = axs_dev.flat[j]

                p_min = 0.0
                p_max = max_protein_concs[j]

                norm = mpl.colors.Normalize(vmin=p_min, vmax=p_max)

                protein_concs = dev_sample[1]["protein_states"][j]
                collections[0][j].set_facecolor(cmap(norm(protein_concs)))

            # jac next to development
            W_i = jact_matrix(jac_sample[1][jac_key], jac_shape)

            for j in range(n_genes):
                ax = axs_jac.flat[j]
                if magnitude:
                    norm = mpl.colors.Normalize(vmin=0, vmax=maxWs[j])
                    vs_j = np.sum(np.abs(W_i[:,:,j,:]), axis=(2, 1))
                    collections[1][j].set_facecolor(mpl.cm.coolwarm(norm(vs_j)))
                else:
                    max_all = max(abs(minWs[j]), maxWs[j])
                    norm_neg = mpl.colors.Normalize(vmin=0, vmax=max_all)
                    norm_pos = mpl.colors.Normalize(vmin=0, vmax=max_all)
                    vs_j = W_i[:,:,j,:]
                    vs_j_neg = np.sum(np.abs(np.where(vs_j < 0, vs_j, 0)), axis=(2, 1))
                    vs_j_pos = np.sum(np.where(vs_j > 0, vs_j, 0), axis=(2, 1))

                    collections[1][j].set_facecolor(jac_cmap_pos(norm_pos(vs_j_pos)))
                    collections[2][j].set_facecolor(jac_cmap_neg(norm_neg(vs_j_neg)))

            filename = f"{tmp_dir}/{t:04}.png"
            plt.savefig(filename, dpi=100)

        os.system(f"ffmpeg -y -framerate 7 -pattern_type glob -i '{tmp_dir}/*.png' -threads 1 {output_path}")

def make_dmrna_movie(development, jac, cells, output_path, cmap=mpl.cm.magma, cmap_mrna=mpl.cm.bwr):
    agent = jac["agent"]

    mrna_idxs = list(range(jac["agent"]["genotype"]["n_genes"]))
    all_gene_types = list(map(lambda g: g["id"], jac["agent"]["genotype"]["chromosome"]))
    unique_gene_types = list(set(all_gene_types))

    sorted_gene_types_idxs = np.argsort(all_gene_types)
    all_gene_types = np.array(all_gene_types)[sorted_gene_types_idxs]
    mrna_idxs = np.array(mrna_idxs)[sorted_gene_types_idxs]

    n_cols = 3
    n_rows = math.ceil(len(all_gene_types) / 3)

    fig, axs = plt.subplots(ncols=2 * n_cols, nrows=n_rows, figsize=(5 * n_cols * 1.05 * 2, 5.4 * n_rows),
                            dpi=100)
    axs_dev = axs[:,:3]
    axs_mrna = axs[:,3:]

    collections = [[], []]

    for i in range(len(unique_gene_types)):
        protein_i = unique_gene_types[i]
        ax = axs_dev.flat[i]

        ax.set_xlim(-5, 85)
        ax.set_ylim(3, 93)

        prot_artists = []
        for cell in cells:
            prot_artists.append(Polygon(cell["edges"]))

        p = PatchCollection(prot_artists)
        collections[0].append(p)
        ax.add_collection(p)

        # Axes titles
        if protein_i in (7, 8):
            ax.set_title(f"[{protein_i}]", color="red", fontweight="bold", fontsize=15)
        elif protein_i in (0, 1, 2):
            ax.set_title(f"{protein_i}", color="blue", fontsize=15)
        elif protein_i in (3, 4, 5):
            ax.set_title(f"{protein_i}", color="orange", fontsize=15)
        else:
            ax.set_title(f"{protein_i}", fontsize=15)

    for i in range(len(all_gene_types)):
        ax = axs_mrna.flat[i]
        ax.set_xlim(-5, 85)
        ax.set_ylim(3, 93)

        prot_artists = []
        for cell in cells:
            prot_artists.append(Polygon(cell["edges"]))

        p = PatchCollection(prot_artists)
        collections[1].append(p)
        ax.add_collection(p)

        protein_i = all_gene_types[i]

        # Axes titles
        if protein_i in (7, 8):
            ax.set_title(f"[{protein_i}]", color="red", fontweight="bold", fontsize=15)
        elif protein_i in (0, 1, 2):
            ax.set_title(f"{protein_i}", color="blue", fontsize=15)
        elif protein_i in (3, 4, 5):
            ax.set_title(f"{protein_i}", color="orange", fontsize=15)
        else:
            ax.set_title(f"{protein_i}", fontsize=15)

    for ax in axs.flat:
        ax.axis("off")

    max_protein_concs = []
    for i in range(len(unique_gene_types)):
        protein_i = unique_gene_types[i]

        max_protein = 0.0
        for _, sample in development["samples"]:
            max_protein = max(max_protein, np.max(sample["protein_states"][protein_i]))

        max_protein_concs.append(max_protein)

    max_dmrnas = []
    min_dmrnas = []
    for i in range(jac["agent"]["genotype"]["n_genes"]):
        mrna_i = mrna_idxs[i]
        max_dmrna = -1e10
        min_dmrna = 1e10

        for _, sample in jac["jac_samples"]:
            max_dmrna = max(max_dmrna, np.max(sample["dmrna_dt"][mrna_i]))
            min_dmrna = min(min_dmrna, np.min(sample["dmrna_dt"][mrna_i]))

        max_dmrnas.append(max_dmrna)
        min_dmrnas.append(min_dmrna)

    with tempfile.TemporaryDirectory() as tmp_dir:
        for t, (dev_sample, jac_sample) in enumerate(zip(development["samples"], jac["jac_samples"])):
            # proteins
            for i in range(len(unique_gene_types)):
                protein_i = unique_gene_types[i]

                p_min = 0.0
                p_max = max_protein_concs[i]

                norm = mpl.colors.Normalize(vmin=p_min, vmax=p_max)

                protein_concs = dev_sample[1]["protein_states"][protein_i]
                collections[0][i].set_facecolor(cmap(norm(protein_concs)))

            # mRNA
            for i in range(len(all_gene_types)):
                mrna_i = mrna_idxs[i]

                norm = MidpointNormalize(midpoint=0.0, vmin=min_dmrnas[i], vmax=max_dmrnas[i])

                mrna_concs = jac_sample[1]["dmrna_dt"][mrna_i]
                collections[1][i].set_facecolor(cmap_mrna(norm(mrna_concs)))

            plt.tight_layout()

            filename = f"{tmp_dir}/{t:04}.png"
            plt.savefig(filename, dpi=100)

        os.system(f"ffmpeg -y -framerate 7 -pattern_type glob -i '{tmp_dir}/*.png' -threads 1 {output_path}")

cm_antho = LinearSegmentedColormap.from_list("Custom", ["#80018000", "#800180ff"], N=1000)
cm_flavo = LinearSegmentedColormap.from_list("Custom", ["#FFE28700", "#FFE287ff"], N=1000)

def viz_phenotype(sample, cells, vmax=200):
    fig, ax = plt.subplots(dpi=300)

    base_artists = []
    antho_artists = []
    flavo_artists = []

    for cell in cells:
        base_artists.append(Polygon(cell["edges"], fill=True, facecolor="white",
                        linewidth=0))
        antho_artists.append(Polygon(cell["edges"], fill=True, facecolor="white",
                        linewidth=0))
        flavo_artists.append(Polygon(cell["edges"], fill=True, facecolor="white",
                        linewidth=0))

    base_p = PatchCollection(base_artists)
    ax.add_collection(base_p)

    antho_p = PatchCollection(antho_artists)
    ax.add_collection(antho_p)

    flavo_p = PatchCollection(flavo_artists)
    ax.add_collection(flavo_p)

    antho_p.set_cmap(cm_antho)
    flavo_p.set_cmap(cm_flavo)

    ax.set_xlim(-5*1, 85*1)
    ax.set_ylim(3*1, 93*1)
    ax.set_aspect("equal")
    ax.axis("off")

    norm = mpl.colors.Normalize(vmin=0, vmax=vmax)

    antho_concs = sample["protein_states"][7]
    flavo_concs = sample["protein_states"][8]

    base_p.set_facecolor("#c2d1a1")
    antho_p.set_facecolor(cm_antho(norm(antho_concs)))
    flavo_p.set_facecolor(cm_flavo(norm(flavo_concs)))
