from helpers import \
    load_best_agent_at_gen, load_population_at_gen, load_run_params, \
    draw_genome, grn_from_chromosome, grn_from_chromosome_compact, \
    grn_to_graphviz, load_json, make_movie, \
    trace_ancestry, cell_pca, cell_cluster, get_last_generation, adjacency_divergence, \
    highlight_conserved_graphviz
from pathlib import Path
import os
import json
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.gridspec import GridSpec
from mpl_toolkits.axes_grid1 import make_axes_locatable
import pandas as pd
import seaborn as sns
import subprocess
import argparse
from functools import partial
from math import prod
import networkx as nx
from adjustText import adjust_text
from multiprocessing import Pool
import PIL
import io
import umap
import hdbscan
from sklearn.preprocessing import StandardScaler
from matplotlib.patches import Polygon
from matplotlib.collections import PatchCollection
from matplotlib.colors import ListedColormap
from scipy.cluster.hierarchy import linkage, leaves_list


CURRENT_DIR = Path(os.path.dirname(os.path.realpath(__file__)))
PROJECT_ROOT = Path(CURRENT_DIR / "..").resolve()
DEFAULT_ANALYSE_BIN = PROJECT_ROOT / "build" / "analyse"

HDBSCAN_MIN_SAMPLES = 15
HDBSCAN_MIN_CLUSTER_SIZE = 20

CLUSTER_CMAP = ListedColormap([
    (0.61960784313725492, 0.003921568627450980, 0.25882352941176473),
    (0.83529411764705885, 0.24313725490196078 , 0.30980392156862746),
    (0.95686274509803926, 0.42745098039215684 , 0.2627450980392157 ),
    (0.99215686274509807, 0.68235294117647061 , 0.38039215686274508),

#     (0.6705882352941176 , 0.8666666666666667  , 0.64313725490196083),
    (0.4                , 0.76078431372549016 , 0.6470588235294118 ),
    (0.19607843137254902, 0.53333333333333333 , 0.74117647058823533),
    (0.36862745098039218, 0.30980392156862746 , 0.63529411764705879)
])

def visualize_proteins_plot(protein_states, cells, proteins_viz=list(range(12)), cmap=mpl.colormaps["magma"]):
    fig, axs = plt.subplots(ncols=len(proteins_viz) // 2, nrows=2, figsize=(
        5 * len(proteins_viz) / 2.0, 5.4 * 2.0), dpi=150)

    for j, protein_viz in enumerate(proteins_viz):
        ax = axs.flat[j]
        max_protein = np.max(protein_states[:, protein_viz])
        norm = mpl.colors.Normalize(vmin=0, vmax=max_protein)

        for _, (cell, proteins) in enumerate(zip(cells, protein_states)):
            linewidth = 0.3

            ax.fill(*zip(*cell["edges"]), fc=cmap(norm(proteins[protein_viz])), ec="white",
                    linewidth=linewidth, alpha=1, zorder=3)

        ax.set_aspect('equal')
        ax.set_title(f"{protein_viz}")
        ax.axis("off")

        divider = make_axes_locatable(ax)
        cax = divider.append_axes('bottom', size='5%', pad=0.05)

        fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal')

    plt.tight_layout()

    return fig, axs


def visualize_development_1d_plot(development, cells, proteins_viz=list(range(12)), cmap=mpl.colormaps["magma"]):
    devs = [s[1]["protein_states"] for s in development["samples"]]
    protein_timeseries = [
        np.array([dev[i] for dev in devs])
        for i in range(12)
    ]

    fig, axs = plt.subplots(ncols=6, nrows=2, figsize=(5, 6), dpi=150)

    for j, timeseries in enumerate(protein_timeseries):
        ax = axs.flat[j]
        max_protein = np.max(timeseries)
        if max_protein == 0.0:
            max_protein = 1.0

        norm = mpl.colors.Normalize(vmin=0, vmax=max_protein)

        ax.imshow(timeseries, origin="lower", cmap=mpl.colormaps["magma"], norm=norm, aspect="auto",
                  interpolation='none')


        ax.set_title(f"{j}")
        ax.axis("off")

        divider = make_axes_locatable(ax)
        cax = divider.append_axes('bottom', size='5%', pad=0.05)

        fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal')

    plt.tight_layout()

    return fig, axs


def pca_cluster_plot(protein_states, cells, noise=0.0):
    proteins_df = pd.DataFrame(protein_states)
    pca, df_pca = cell_pca(proteins_df, proteins_df)
    label_colours = cell_cluster(df_pca, noise)[1]
    percPC1 = round(list(pca.explained_variance_ratio_)[0] * 100, 2)
    percPC2 = round(list(pca.explained_variance_ratio_)[1] * 100, 2)

    fig, axs = plt.subplots(nrows=1, ncols=2, figsize=(6.2, 2.8), dpi=300)

    ax = axs[0]

    ax.set_xlabel(f"PC1 ({percPC1}%)")
    ax.set_ylabel(f"PC2 ({percPC2}%)")
    ax.grid(True, alpha=0.5)
    ax.scatter(df_pca["PC1"], df_pca["PC2"],
               color=label_colours, zorder=55, s=2)

    ax_petal = axs.flat[1]

    for i, cell in enumerate(cells):
        linewidth = 0.1

        ax_petal.fill(*zip(*cell["edges"]), fc=label_colours[i], ec="white",
                      linewidth=linewidth, alpha=1, zorder=3)

    ax_petal.set_xlim(-5, 85)
    ax_petal.set_ylim(-5, 85)
    ax_petal.axis("off")

    return fig, axs


def cluster_heatmap(proteins_df, labels, ax, norm):
    proteins_df = proteins_df[proteins_df.columns[proteins_df.sum(axis=0) > 10.0]]
    proteins_df_clustered = pd.DataFrame(StandardScaler().fit_transform(proteins_df),
                                         columns=proteins_df.columns)
    proteins_df_clustered["label"] = labels
    # remove noise label
    proteins_df_clustered = proteins_df_clustered[proteins_df_clustered["label"] != -1]

    proteins_df_clustered = proteins_df_clustered.groupby("label").mean()
    # remove all zero columns
    proteins_df_clustered = proteins_df_clustered.loc[:, (proteins_df_clustered != 0).any(axis=0)]

    cluster_order = leaves_list(linkage(proteins_df_clustered, optimal_ordering=True)).tolist()
    gene_order = leaves_list(linkage(proteins_df_clustered.transpose(), optimal_ordering=True)).tolist()
    gene_order_cols = proteins_df_clustered.columns.values[gene_order]
    cluster_order = [proteins_df_clustered.index[x] for x in cluster_order]
    proteins_df_clustered = proteins_df_clustered[gene_order_cols].reindex(cluster_order)

    unique_labels = set(np.unique(labels))
    unique_labels = unique_labels - set([-1])

    sns.heatmap(proteins_df_clustered, cmap="coolwarm", center=0, ax=ax)
    plt.ylabel("Cluster")
    plt.xlabel("Gene")

    for ylabel in ax.get_yticklabels():
        label = int(ylabel.get_text())
        ylabel.set_color(CLUSTER_CMAP(norm(label)))

    for xlabel in ax.get_xticklabels():
        gene_id = int(xlabel.get_text())

        facecolor = "grey"
        textcolor = "white"

        if gene_id == 0:
            facecolor = "#E65C5C"
        elif gene_id == 7:
            facecolor = "#800080"
        elif gene_id == 8:
            facecolor = "#FFE699"
            textcolor = "black"
        else:
            if 0 < gene_id <= 2:
                # diffusing
                facecolor = "#045893"
            elif 2 < gene_id <= 5:
                # signal
                facecolor = "#DB6100"
            else:
                # immobile
                facecolor = "#318E2D"

        xlabel.set_color(textcolor)
        xlabel.set_bbox(dict(facecolor=facecolor, edgecolor=facecolor,
                             boxstyle="circle", pad=0.3))


    ax.set_yticklabels(["██████"] * len(unique_labels))


def umap_heatmap_cluster_plot(protein_states, cells, random_state=555):
    proteins_df = pd.DataFrame(protein_states)
    proteins_df = proteins_df[proteins_df.columns[proteins_df.sum(axis=0) > 10.0]]

    scaled_proteins = pd.DataFrame(StandardScaler().fit_transform(proteins_df),
                                   columns=proteins_df.columns)

    standard_embedding = umap.UMAP(random_state=random_state).fit_transform(scaled_proteins)

    clusterable_embedding = umap.UMAP(
        n_neighbors=30,
        min_dist=0.0,
        n_components=2,
        random_state=random_state
    ).fit_transform(scaled_proteins)

    labels = hdbscan.HDBSCAN(
        min_samples=HDBSCAN_MIN_SAMPLES,
        min_cluster_size=HDBSCAN_MIN_CLUSTER_SIZE,
    ).fit_predict(clusterable_embedding)

    fig = plt.figure(layout="constrained", dpi=300, figsize=(8, 7))

    gs = GridSpec(2, 2, figure=fig, width_ratios=[1, 1], height_ratios=[1, 1])

    ax = fig.add_subplot(gs[0, 0])

    clustered = labels >= 0

    # non-clustered
    ax.scatter(standard_embedding[~clustered, 0],
               standard_embedding[~clustered, 1],
                color=(0.5, 0.5, 0.5),
                s=5,
                alpha=0.5,
                zorder=100)

    ax.scatter(standard_embedding[clustered, 0],
               standard_embedding[clustered, 1],
                c=labels[clustered],
                s=5,
                cmap=CLUSTER_CMAP)

    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")

    ax_petal = fig.add_subplot(gs[0, 1])
    norm = mpl.colors.Normalize(vmin=0, vmax=np.max(labels))

    for i, cell in enumerate(cells):
        linewidth = 0.1

        label = labels[i]

        if label >= 0:
            color = CLUSTER_CMAP(norm(labels[i]))
        else:
            color = "grey"

        ax_petal.fill(*zip(*cell["edges"]), fc=color, ec="white",
                      linewidth=linewidth, alpha=1, zorder=3)

    ax_petal.set_xlim(-5, 85)
    ax_petal.set_ylim(-5, 85)
    ax_petal.axis("off")

    #### HEATMAP
    ax_heatmap = fig.add_subplot(gs[1, :])

    cluster_heatmap(proteins_df, labels, ax_heatmap, norm)

    return fig, gs


def pca_variable_factor_plot(protein_states):
    proteins_df = pd.DataFrame(protein_states)
    pca, df_pca = cell_pca(proteins_df, proteins_df)
    percPC1 = round(list(pca.explained_variance_ratio_)[0] * 100, 2)
    percPC2 = round(list(pca.explained_variance_ratio_)[1] * 100, 2)

    fig, ax = plt.subplots(figsize=(4, 4), dpi=200)

    an = np.linspace(0, 2 * np.pi, 100)
    plt.plot(np.cos(an), np.sin(an), color="black")

    mags = [np.sqrt(pca.components_[0][i]**2 + pca.components_[1][i]**2) for i in range(len(pca.components_[0]))]
    texts = []

    cmap = mpl.colormaps["cividis"]
    norm = mpl.colors.Normalize(vmin=np.min(mags), vmax=np.max(mags))

    for i in range(len(pca.components_[0])):
        xi = pca.components_[0][i]
        yi = pca.components_[1][i]

        if np.linalg.norm(np.array([xi, yi])) < 0.01:
            continue

        plt.arrow(0,0,
                  color=cmap(norm(mags[i])),
                  dx=xi, dy=yi,
                  head_width=0.03, head_length=0.03,
                  length_includes_head=True)

        t = plt.text(pca.components_[0, i],
                     pca.components_[1, i],
                     s=f"{i}")
        texts.append(t)

    adjust_text(texts)

    plt.hlines(0, xmin=-1.0, xmax=1.0, color="black", linestyle=":")
    plt.vlines(0, ymin=-1.0, ymax=1.0, color="black", linestyle=":")

    ax.set_xlabel(f"PC1 ({percPC1}%)")
    ax.set_ylabel(f"PC2 ({percPC2}%)")
    ax.grid(True, alpha=0.5)

    ax.axis('equal')

    plt.tight_layout()

    return fig, ax


def get_population_length_dist(pop):
    lengths = []
    n_genes = []
    n_tfbs = []
    fitness = []
    for agent in pop["agents"]:
        lengths.append(agent["genotype"]["length"])
        n_genes.append(agent["genotype"]["n_genes"])
        n_tfbs.append(agent["genotype"]["n_tfbs"])
        fitness.append(agent["phenotype"]["fitness"])

    return lengths, n_genes, n_tfbs, fitness


def fitness_genome_evolution_plot(run_path, gens=30_000, step=1000):
    data = []

    for gen in range(0, gens, step):
        population = load_population_at_gen(run_path, gen)
        lengths, n_genes, n_tfbs, fitness = get_population_length_dist(
            population)

        for i, _ in enumerate(lengths):
            data.append([gen, lengths[i], n_genes[i], n_tfbs[i], fitness[i]])

    df = pd.DataFrame(
        data, columns=["gen", "length", "n_genes", "n_tfbs", "fitness"])

    fig, axs = plt.subplots(nrows=2, ncols=1, figsize=(7, 3*2), dpi=300)

    # Genome evolution plot
    ax = axs.flat[0]

    sns.boxplot(data=df, x="gen", y="n_genes", ax=ax,
                fliersize=1.0, flierprops={"marker": "o", "markeredgecolor": "b", "linestyle": 'none', "alpha": 0.5},
                color="blue", boxprops=dict(alpha=0.75))
    sns.boxplot(data=df, x="gen", y="n_tfbs", ax=ax,
                fliersize=1.0, flierprops={"marker": "o", "markeredgecolor": "r", "linestyle": 'none', "alpha": 0.5},
                color="red", boxprops=dict(alpha=0.75))

    ax.set_xlabel("generation")
    ax.set_ylabel("length")
    ax.tick_params(axis='x', labelrotation=45)
    ax.grid(alpha=0.5)

    for label in ax.xaxis.get_ticklabels()[::2]:
        label.set_visible(False)

    # Fitness evolution plot
    ax = axs.flat[1]

    sns.boxplot(data=df, x="gen", y="fitness", ax=ax,
                fliersize=1.0, flierprops={"marker": "o", "markeredgecolor": "black", "linestyle": 'none', "alpha": 0.9},
                color="white", boxprops=dict(alpha=0.75))

    ax.set_xlabel("generation")
    ax.set_ylabel("fitness")
    ax.tick_params(axis='x', labelrotation=45)
    ax.grid(alpha=0.5)

    for label in ax.xaxis.get_ticklabels()[::2]:
        label.set_visible(False)

    plt.tight_layout()

    return fig, axs


def development_timeseries_plot(development, n_genes=12, sample_freq=5):
    mean_timeseries = {i: [] for i in range(n_genes)}
    std_timeseries = {i: [] for i in range(n_genes)}

    for (_, pheno) in development["samples"]:
        for i, proteins in enumerate(pheno["protein_states"]):
            avg_cell_protein = np.mean(proteins)
            std_cell_protein = np.std(proteins)/np.sqrt(len(proteins))

            mean_timeseries[i].append(avg_cell_protein)
            std_timeseries[i].append(std_cell_protein)

    ts = [x * sample_freq for x in range(0, len(development["samples"]))]

    n_cols = n_genes // 2
    fig, axs = plt.subplots(figsize=(5 * n_cols, 5 * 2), ncols=n_cols, nrows=2, dpi=150)

    for i, ax in enumerate(axs.flat):
        ax.errorbar(ts, mean_timeseries[i], yerr=std_timeseries[i],
                    errorevery=3, capsize=2)
        ax.grid(alpha=0.5)

    plt.tight_layout()

    return fig, axs


def development_timeseries_plot_compact(development, run_params, n_genes=12, sample_freq=5):
    mean_timeseries = {i: [] for i in range(n_genes)}
    std_timeseries = {i: [] for i in range(n_genes)}

    for (_, pheno) in development["samples"]:
        for i, proteins in enumerate(pheno["protein_states"]):
            avg_cell_protein = np.mean(proteins)
            std_cell_protein = np.std(proteins)/np.sqrt(len(proteins))

            mean_timeseries[i].append(avg_cell_protein)
            std_timeseries[i].append(std_cell_protein)

    ts = [x * sample_freq * run_params["dt"] for x in range(len(development["samples"]))]

    fig, ax = plt.subplots(figsize=(5, 4), ncols=1, nrows=1, dpi=300)

    cmap = mpl.colormaps["Greys"]
    norm = mpl.colors.Normalize(vmin=-5, vmax=12 - 3)

    for i in range(len(mean_timeseries)):
        if np.isclose(np.sum(mean_timeseries[i]), 0.0):
            continue

        color = cmap(norm(i))

        if i == 0:
            color = "#e65c5c"
        elif i == 7:
            color = "purple"
        elif i == 8:
            color = "#FFE287"

        if i not in (0, 7, 8):
            ax.plot(ts, mean_timeseries[i],
                        color=color, linewidth=1.15, alpha=0.75, zorder=10)
        else:
            ax.errorbar(ts, mean_timeseries[i], yerr=std_timeseries[i],
                        color=color, linewidth=1.5, elinewidth=1,
                        errorevery=5, capsize=1.5, zorder=20)
        ax.grid(alpha=0.5)

    sample_length = run_params["fitness_n_dev_steps"]
    rectangle = mpl.patches.Rectangle(
        ((700 - sample_length)*0.2, 0), sample_length*0.2, ax.get_ylim()[1],
        facecolor="black", alpha=0.1, linewidth=0, zorder=-1)
    ax.add_patch(rectangle)

    plt.ylabel("Concentration (C)")
    plt.xlabel("Time (t)")

    plt.tight_layout()

    return fig, ax


def development_umap_plot(development, cells, n_genes=12, sample_freq=5,
                          n_samples=10, random_state=555):
    ts = [x + (-x) % sample_freq for x in np.linspace(0, 700, n_samples, dtype=int)]
    samples = list(filter(lambda x: x[0] in ts, development["samples"]))

    init_ps = pd.DataFrame(np.array(samples[-1][1]["protein_states"]).T)
    init_ps = StandardScaler().fit_transform(init_ps)

    standard_embedding = umap.UMAP(random_state=random_state).fit(init_ps)

    clusterable_embedding = umap.UMAP(
        n_neighbors=30,
        min_dist=0.0,
        n_components=2,
        random_state=random_state
    ).fit(init_ps)

    fig, axs = plt.subplots(figsize=(4.5 * n_samples, 2 * 4.25),
                            ncols=n_samples, nrows=2, dpi=300)
    for j, (t, pheno) in enumerate(samples):
        ax = axs.flat[j]

        protein_states_t_df = pd.DataFrame(np.array(pheno["protein_states"]).T)
        scaled_proteins_t = StandardScaler().fit_transform(protein_states_t_df)

        st = standard_embedding.transform(scaled_proteins_t)
        tr = clusterable_embedding.transform(scaled_proteins_t)

        labels = hdbscan.HDBSCAN(
            min_samples=HDBSCAN_MIN_SAMPLES,
            min_cluster_size=HDBSCAN_MIN_CLUSTER_SIZE,
        ).fit_predict(tr)

        norm = mpl.colors.Normalize(vmin=0, vmax=np.max(labels))

        for i, cell in enumerate(cells):
            label = labels[i]

            if label >= 0:
                color = CLUSTER_CMAP(norm(label))
            else:
                color = "grey"

            ax.fill(*zip(*cell["edges"]), fc=color, ec="white", linewidth=0.3, alpha=1, zorder=3)

            ax.set_xlim(-5, 85)
            ax.set_ylim(-5, 85)
            ax.set_title(f"$t = {t}$")
            ax.axis("off")

        ax_pca = axs.flat[j + n_samples]

        clustered = labels >= 0

        # non-clustered
        ax_pca.scatter(st[~clustered, 0],
                       st[~clustered, 1],
                       color=(0.5, 0.5, 0.5),
                       s=20,
                       alpha=0.5)

        ax_pca.scatter(st[clustered, 0],
                       st[clustered, 1],
                       c=labels[clustered],
                       s=20,
                       cmap=CLUSTER_CMAP)

    plt.tight_layout()

    return fig, axs


def conserved_interactions_plot(gens, n_conserved, ancestry, ancestor_agents):
    fig, ax = plt.subplots(dpi=300)

    ax.plot(gens, n_conserved, marker='o')
    ax.set_ylim(0, 1.05 * max(n_conserved))

    plt.grid(alpha=0.5)

    ax.set_ylabel("Number of conserved interactions", color="tab:blue")

    ax2 = ax.twinx()

    ancestry_gens = list(reversed(ancestry.keys()))
    gen_fitnesses = list(map(lambda agent: agent["phenotype"]["fitness"], ancestor_agents))

    ax2.plot(ancestry_gens, gen_fitnesses, marker="o", ms=4, linewidth=1.4,
             linestyle="--", color="tab:orange")

    ax2.set_ylabel("Fitness", color="tab:orange")

    ax.set_xlabel("Generation")

    return fig, ax


def interaction_divergence_plot(ancestor_agents, ancestry):
    founding_grn = grn_from_chromosome_compact(ancestor_agents[0]["genotype"]["chromosome"])
    founding_adj = np.abs(nx.to_numpy_array(founding_grn, multigraph_weight=prod))

    divergences = []

    for agent in ancestor_agents:
        grn = grn_from_chromosome_compact(agent["genotype"]["chromosome"])
        adj = np.abs(nx.to_numpy_array(grn, multigraph_weight=prod))

        divergence = adjacency_divergence(founding_adj, adj)
        divergences.append(divergence)

    fig, ax = plt.subplots(figsize=(5, 3.5), dpi=300)

    plt.plot(list(reversed(ancestry.keys())), divergences, linewidth=1.2)
    plt.xlabel("Generation")
    plt.ylabel("Interaction Divergence")

    plt.grid(alpha=0.5)

    return fig, ax


def conserved_grn_evolution_plot(ancestor_agents, ancestry, gens, conserved_As, samples_range):
    fig, axs = plt.subplots(ncols=len(samples_range), nrows=1, dpi=300)

    for k, i in enumerate(samples_range):
        agent = ancestor_agents[i - 1]
        grn = grn_from_chromosome(agent["genotype"]["chromosome"])
        G = highlight_conserved_graphviz(grn_to_graphviz(grn), conserved_As[k])
        img = np.array(PIL.Image.open(io.BytesIO(G.create_png(prog='dot'))))

        ax = axs.flat[k]
        ax.imshow(img)
        ax.set_title(gens[k])

        ax.axis('off')

    plt.tight_layout()

    return fig, axs


def phenotype_evolution_plot(dev_ancestors, run_params, cmap=mpl.cm.magma,
                             random_state=555, every=2):
    evo_samples = list(dev_ancestors.items())[::every]
    n = len(evo_samples)

    fig, axs = plt.subplots(nrows=4, ncols=n,
                            figsize=(n * 3.75, 4 * 3.4), dpi=250)

    for i, (gen, dev) in enumerate(evo_samples):
        cells = load_json(
            PROJECT_ROOT / f"{run_params['morphology_database']}"
            / f"morphology_{dev['agent']['phenotype']['morphology_id']}.json")
        ax = axs.flat[i]
        ax.set_xlim(-5, 85)
        ax.set_ylim(3, 93)

        prot_artists = []

        for cell in cells:
            prot_artists.append(Polygon(cell["edges"]))

        p = PatchCollection(prot_artists)
        ax.add_collection(p)
        p.set_cmap(cmap)

        protein_states = dev["samples"][-1][1]["protein_states"][7]
        norm = mpl.colors.Normalize(vmin=0.0, vmax=np.max(protein_states))

        p.set_facecolor(cmap(norm(protein_states)))

        fitness = dev["samples"][0][1]["fitness"]
        ax.set_title(f"{gen} (f: {fitness:.1f})")
        ax.axis("off")

        proteins_df = pd.DataFrame(np.array(dev["samples"][-1][1]["protein_states"]).T)
        proteins_df = proteins_df[proteins_df.columns[proteins_df.sum(axis=0) > 10.0]]
        scaled_proteins = pd.DataFrame(StandardScaler().fit_transform(proteins_df),
                                       columns=proteins_df.columns)
        standard_embedding = umap.UMAP(random_state=random_state).fit_transform(scaled_proteins)

        clusterable_embedding = umap.UMAP(
            n_neighbors=30,
            min_dist=0.0,
            n_components=2,
            random_state=random_state
        ).fit_transform(scaled_proteins)

        labels = hdbscan.HDBSCAN(
            min_samples=HDBSCAN_MIN_SAMPLES,
            min_cluster_size=HDBSCAN_MIN_CLUSTER_SIZE,
        ).fit_predict(clusterable_embedding)

        clustered = (labels >= 0)

        ax2 = axs.flat[i + n]

        # non-clustered
        ax2.scatter(standard_embedding[~clustered, 0],
                    standard_embedding[~clustered, 1],
                    color=(0.5, 0.5, 0.5),
                    s=20,
                    alpha=0.5,
                    zorder=100)

        ax2.scatter(standard_embedding[clustered, 0],
                    standard_embedding[clustered, 1],
                    c=labels[clustered],
                    s=20,
                    cmap=CLUSTER_CMAP)

        ax3 = axs.flat[i + 2 * n]

        norm = mpl.colors.Normalize(vmin=0, vmax=np.max(labels))

        for label, cell in zip(labels, cells):
            linewidth = 0.1

            if label >= 0:
                color = CLUSTER_CMAP(norm(label))
            else:
                color = "grey"

            ax3.fill(*zip(*cell["edges"]), fc=color, ec="white",
                          linewidth=linewidth, alpha=1, zorder=3)

        ax3.set_xlim(-5, 85)
        ax3.set_ylim(-5, 85)
        ax3.axis("off")

        ax4 = axs.flat[i + 3 * n]
        cluster_heatmap(proteins_df, labels, ax4, norm)

    plt.tight_layout()

    return fig, axs


def bullseye_size_plot(ancestor_evo):
    fig, ax = plt.subplots(dpi=300)

    gens = []
    rys = []

    for anc in ancestor_evo:
        gens.append(anc["gen"])
        rys.append(anc["agent"]["phenotype"]["bp"][1])

    ax.plot(gens, rys, marker='o')

    ax.set_ylabel("$r_y$")
    ax.set_xlabel("Generation")

    return fig, ax


def get_ancestor_fitness_evolution(ancestry, ancestor_agents):
    ancestor_evo = []

    for agent, gen in zip(ancestor_agents, list(reversed(ancestry.keys()))):
        ancestor_evo.append({
            "gen": gen,
            "agent": agent
        })

    return ancestor_evo

def get_conserved_ancestry(ancestor_agents, ancestry, step=50):
    samples_range = range(step, len(ancestor_agents), step)

    gens = []
    conserved_As = []
    n_conserved = []

    for i in samples_range:
        gens.append(list(reversed(ancestry.keys()))[i])

        A = np.ones((12, 12))

        for agent in ancestor_agents[i - step:i]:
            grn = grn_from_chromosome_compact(agent["genotype"]["chromosome"])
            adj = np.abs(nx.to_numpy_array(grn, multigraph_weight=prod))

            A = np.multiply(A, adj)

        conserved_As.append(A)
        n_conserved.append(np.count_nonzero(A))

    return gens, conserved_As, n_conserved, samples_range


def get_75_fitness_gen(run_path: Path, freq_save_data: int, n_gens: int):
    first_gen = -1

    for gen in range(0, n_gens, freq_save_data):
        best_agent = load_json(run_path / f"best_agent_{gen}.json")
        if best_agent["phenotype"]["fitness"] >= 75.0:
            first_gen = gen
            break

    return first_gen

def make_plots(run_path: Path, patch_json: str = "{}", generation: int = None,
               analyse_bin: Path = DEFAULT_ANALYSE_BIN, threads: int = 12):
    run_name = run_path.stem
    run_output_path = PROJECT_ROOT / "analysis_output" / run_name
    figures_path = run_output_path / "figures"
    figures_path.mkdir(parents=True, exist_ok=True)

    # Find last generation if specific generation is not specified
    gen = generation if generation is not None else get_last_generation(run_path)

    print(f"--- {run_name} ---")
    print(f"Analysing generation {gen}")

    run_params = load_run_params(run_path)
    best_agent = load_best_agent_at_gen(run_path, gen)
    database_path = PROJECT_ROOT / run_params["morphology_database"]

    print(
        f"Best agent fitness: {best_agent['phenotype']['fitness']} ({best_agent['id']})")

    # Patch JSON
    patch_json = json.loads(patch_json)
    patch_json["morphology_database"] = str(database_path)  # fix database path
    patch_json_str = json.dumps(patch_json)

    print(f"Patch JSON: {patch_json_str}")

    # Get generation of 75% fitness
    first_75_fit_gen = get_75_fitness_gen(run_path, run_params["freq_save_data"], gen)
    (run_output_path / "75_fitness_gen.txt").write_text(str(first_75_fit_gen))

    print("DEVELOPING UNPRUNED")
    cmd = [
        analyse_bin,
        "develop",
        "-a", str(best_agent['id']),
        "-g", str(gen),
        "-R", run_path,
        "-P", patch_json_str
    ]
    print(f"Running {cmd}")
    subprocess.run(cmd, check=True)

    # Develop all morphologies on the non-pruned genome
    cmd = [
        analyse_bin,
        "develop",
        "-a", str(best_agent["id"]),
        "-g", str(gen),
        "-R", run_path,
        "-t", str(threads),
        "-P", patch_json_str,
        "-M"
    ]
    print(f"Running {cmd}")
    subprocess.run(cmd, check=True)

    print("PRUNING")
    cmd = [
        analyse_bin,
        "prune",
        "-a", str(best_agent["id"]),
        "-g", str(gen),
        "-R", run_path,
        "-t", str(threads),
        "-P", patch_json_str
    ]
    print(f"Running {cmd}")
    subprocess.run(cmd, check=True)

    pruned_best_agent_path = run_output_path / f"pruned_{best_agent['id']}.json"

    # Develop all morphologies on the single morphology pruned genome
    cmd = [
        analyse_bin,
        "develop",
        "-A", pruned_best_agent_path,
        "-R", run_path,
        "-t", f"{threads}",
        "-P", patch_json_str,
        "-M"
    ]
    print(f"Running {cmd}")
    subprocess.run(cmd, check=True)

    morph_dist = load_json(
        run_output_path / f"morphology_fitnesses_{best_agent['id']}.json")
    fitnesses = [m["fitness"] for m in morph_dist["morphologies_measures"]]
    avg_fitness = np.mean(fitnesses)

    # Prune while sampling multiple morphologies
    frac_prune_morphs = 0.97 * avg_fitness
    frac_of_orig_fitness = frac_prune_morphs / best_agent["phenotype"]["fitness"]
    n_morphs_prune = 20

    print("PRUNING MULTIPLE MORPHOLOGIES")
    cmd = [
        analyse_bin,
        "prune",
        "-a", str(best_agent["id"]),
        "-g", str(gen),
        "-R", run_path,
        "-t", str(threads),
        "-N", str(n_morphs_prune),
        "-f", str(frac_of_orig_fitness),
        "-P", patch_json_str
    ]
    print(f"Running {cmd}")
    subprocess.run(cmd, check=True)

    pruned_best_agent_morphs_path = run_output_path / f"pruned_morph{n_morphs_prune}_{best_agent['id']}.json"

    # Develop all morphologies on the multiple morphology pruned genome
    cmd = [
        analyse_bin,
        "develop",
        "-A", pruned_best_agent_morphs_path,
        "-R", run_path,
        "-t", f"{threads}",
        "-P", patch_json_str,
        "-M"
    ]
    print(f"Running {cmd}")
    subprocess.run(cmd, check=True)

    print("DEVELOPING PRUNED")
    cmd = [
        analyse_bin,
        "develop",
        "-A", pruned_best_agent_path,
        "-R", run_path,
        "-P", patch_json_str
    ]
    print(f"Running {cmd}")
    subprocess.run(cmd, check=True)

    print("DEVELOPING PRUNED MULTIPLE MORPHOLOGIES")
    cmd = [
        analyse_bin,
        "develop",
        "-A", pruned_best_agent_morphs_path,
        "-R", run_path,
        "-P", patch_json_str
    ]
    print(f"Running {cmd}")
    subprocess.run(cmd, check=True)

    print("Development and evolution plots...")
    # Visualise unpruned GRN
    grn = grn_from_chromosome(best_agent["genotype"]["chromosome"])
    G = grn_to_graphviz(grn)
    G.write_pdf(figures_path / f"network_full_{best_agent['id']}.pdf")

    # Pruned grn
    best_agent_pruned = load_json(
        run_output_path / f"pruned_{best_agent['id']}.json")
    grn = grn_from_chromosome(best_agent_pruned["genotype"]["chromosome"])
    G = grn_to_graphviz(grn)
    G.write_pdf(figures_path / f"network_pruned_{best_agent['id']}.pdf")

    # Pruned morphologies grn
    best_agent_morphs_pruned = load_json(
        run_output_path / f"pruned_morph{n_morphs_prune}_{best_agent['id']}.json")
    grn = grn_from_chromosome(best_agent_morphs_pruned["genotype"]["chromosome"])
    G = grn_to_graphviz(grn)
    G.write_pdf(figures_path / f"network_pruned_morph{n_morphs_prune}_{best_agent['id']}.pdf")

    # Unpruned agent development
    development = load_json(
        run_output_path / f"development_{best_agent['id']}.json")

    # Pruned agent protein states
    development_pruned = load_json(
        run_output_path / f"development_pruned_{best_agent['id']}.json")
    protein_states_pruned = np.array(development_pruned["samples"][-1][1]["protein_states"]).T

    # Pruned with multiple morphologies agent protein states
    development_morphs_pruned = load_json(
        run_output_path / f"development_pruned_morph{n_morphs_prune}_{best_agent['id']}.json")
    protein_states_morphs_pruned = np.array(
        development_morphs_pruned["samples"][-1][1]["protein_states"]).T

    # Unpruned protein states
    protein_states = np.array(best_agent["phenotype"]["protein_states"]).T
    morphology_id = best_agent["phenotype"]["morphology_id"]

    cells = load_json(
        PROJECT_ROOT / run_params['morphology_database'] / f"morphology_{morphology_id}.json")

    for (proteins, prefix) in (
        (protein_states, ""), (protein_states_pruned, "pruned_"),
        (protein_states_morphs_pruned, f"pruned_morph{n_morphs_prune}_")
    ):
        # Visualize 2D phenotype
        visualize_proteins_plot(proteins, cells, proteins_viz=list(range(12)))
        plt.savefig(figures_path / f"proteins_{prefix}{best_agent['id']}.png", dpi=300)

        plt.close("all")

        # Visualize umap and clusters
        if not args.phenotype_1d:
            umap_heatmap_cluster_plot(proteins, cells)
            plt.savefig(figures_path / f"umap_heatmap_cluster_{prefix}{best_agent['id']}.png", dpi=300)

    if args.phenotype_1d:
        for (dev, prefix) in (
            (development, ""), (development_pruned, "pruned_"),
            (development_morphs_pruned, f"pruned_morph{n_morphs_prune}_")
        ):
            visualize_development_1d_plot(dev, cells)
            plt.savefig(figures_path / f"development_{prefix}{best_agent['id']}.png", dpi=300)

    # development_timeseries_plot(development)
    # plt.savefig(figures_path / f"development_timeseries_{best_agent['id']}.png", dpi=300)

    development_timeseries_plot_compact(development_pruned, run_params)
    plt.savefig(figures_path / f"development_timeseries_compact_pruned_{best_agent['id']}.png", dpi=300)

    # Visualize umap and clusters over development
    # development_umap_plot(development_pruned, cells)
    # plt.savefig(figures_path / f"umap_development_pruned_{best_agent['id']}.png", dpi=300)

    # Movies
    make_movie(development, cells, figures_path / "development.mp4")
    make_movie(development_pruned, cells, figures_path / "development_pruned.mp4")
    make_movie(development_morphs_pruned, cells,
               figures_path / f"development_morph{n_morphs_prune}_pruned.mp4")

    # Plot fitness/genome evolution
    fitness_genome_evolution_plot(run_path, gens=gen, step=500)
    plt.savefig(figures_path / "genome_evolution.png", dpi=300)

    print("Tracing ancestry...")
    ancestry = trace_ancestry(best_agent["id"], gen, run_path)

    # Load ancestor agents into memory
    ancestor_agents = []
    for anc_gen, agent_id in reversed(ancestry.items()):
        pop_gen = load_population_at_gen(run_path, anc_gen)

        agent = next(
            filter(lambda agent: agent["id"] == agent_id, pop_gen["agents"]))
        ancestor_agents.append(agent)

    gens, conserved_As, n_conserved, samples_range = get_conserved_ancestry(
        ancestor_agents, ancestry)

    # Conserved GRN plot
    conserved_grn_evolution_plot(ancestor_agents, ancestry, gens, conserved_As, samples_range)
    plt.savefig(figures_path / "conserved_grns_evo.pdf", dpi=300, bbox_inches="tight")

    # Persist ancestor information
    ancestor_evo = get_ancestor_fitness_evolution(ancestry, ancestor_agents)

    with open(
        run_output_path / f"ancestry_{best_agent['id']}_evolution.json", "w", encoding="utf-8") as f:
        json.dump(ancestor_evo, f)

    # Bullseye size plot
    bullseye_size_plot(ancestor_evo)
    plt.savefig(figures_path / "bullseye_size_evolution.png", dpi=300)

    # Conserved interactions plot
    conserved_interactions_plot(gens, n_conserved, ancestry, ancestor_agents)
    plt.savefig(figures_path / "conserved_interactions_evolution.png", dpi=300)

    # Interaction divergence plot
    interaction_divergence_plot(ancestor_agents, ancestry)
    plt.savefig(figures_path / "interaction_divergence.png", dpi=300)

    ancestry_samples = reversed(list(ancestry.items())[::5])
    dev_ancestors = {}

    print("Developing ancestors...")
    for anc_gen, agent_id in ancestry_samples:
        cmd = [
            analyse_bin,
            "develop",
            "-a", str(agent_id),
            "-g", str(anc_gen),
            "-F", "700",
            "-R", run_path,
            "-P", patch_json_str
        ]
        print(f"Running {cmd}")
        subprocess.run(cmd, check=True)

        gen_ancestor = load_json(run_output_path / f"development_{agent_id}.json")
        dev_ancestors[anc_gen] = gen_ancestor

    if not args.phenotype_1d:
        print("Phenotype evolution plot...")
        phenotype_evolution_plot(dev_ancestors, run_params, every=4)
        plt.savefig(figures_path / "phenotype_evolution.png", dpi=300)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Create analysis figures of evolutionary run(s)")
    parser.add_argument("run_paths", nargs="+")
    parser.add_argument("-t", "--n-threads", type=int, default=8,
                        help="number of threads passed to analyse")
    parser.add_argument("-g", "--generation", type=int,
                        help="generation to analyse")
    parser.add_argument("-p", "--n-parallel", type=int, default=4,
                        help="number of analyses to run in parallel")
    parser.add_argument("--phenotype-1d", action="store_true")
    parser.add_argument("-P", "--overwrite-parameters", type=str,
                        default="{}",
                        help="parameters JSON patch to pass to analysis calls")
    parser.add_argument("-b", "--analyse-bin", type=str,
                        default=DEFAULT_ANALYSE_BIN,
                        help="location of analyse binary")

    args = parser.parse_args()

    run_paths = [Path(path) for path in args.run_paths]

    with Pool(args.n_parallel) as pool:
        pool.map(
            partial(make_plots, patch_json=args.overwrite_parameters,
                    generation=args.generation, analyse_bin=args.analyse_bin,
                    threads=args.n_threads),
            run_paths)
