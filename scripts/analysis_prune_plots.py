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
from multiprocessing import Pool
import umap
import hdbscan
from sklearn.preprocessing import StandardScaler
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

    morph_dist = load_json(
        run_output_path / f"morphology_fitnesses_{best_agent['id']}.json")
    fitnesses = [m["fitness"] for m in morph_dist["morphologies_measures"]]
    avg_fitness = np.mean(fitnesses)

    # Prune while sampling multiple morphologies
    frac_prune_morphs = 0.97 * avg_fitness
    frac_of_orig_fitness = frac_prune_morphs / best_agent["phenotype"]["fitness"]
    n_morphs_prune = 100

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
    # Pruned morphologies grn
    best_agent_morphs_pruned = load_json(
        run_output_path / f"pruned_morph{n_morphs_prune}_{best_agent['id']}.json")
    grn = grn_from_chromosome(best_agent_morphs_pruned["genotype"]["chromosome"])
    G = grn_to_graphviz(grn)
    G.write_pdf(figures_path / f"network_pruned_morph{n_morphs_prune}_{best_agent['id']}.pdf")

    # Pruned with multiple morphologies agent protein states
    development_morphs_pruned = load_json(
        run_output_path / f"development_pruned_morph{n_morphs_prune}_{best_agent['id']}.json")
    protein_states_morphs_pruned = np.array(
        development_morphs_pruned["samples"][-1][1]["protein_states"]).T

    morphology_id = best_agent_morphs_pruned["phenotype"]["morphology_id"]

    cells = load_json(
        PROJECT_ROOT / run_params['morphology_database'] / f"morphology_{morphology_id}.json")

    for (proteins, prefix) in (
        (protein_states_morphs_pruned, f"pruned_morph{n_morphs_prune}_"),
    ):
        # Visualize 2D phenotype
        visualize_proteins_plot(proteins, cells, proteins_viz=list(range(12)))
        plt.savefig(figures_path / f"proteins_{prefix}{best_agent['id']}.png", dpi=300)

        plt.close("all")

        # Visualize umap and clusters
        if not args.phenotype_1d:
            umap_heatmap_cluster_plot(proteins, cells)
            plt.savefig(figures_path / f"umap_heatmap_cluster_{prefix}{best_agent['id']}.png", dpi=300)

    make_movie(development_morphs_pruned, cells,
               figures_path / f"development_morph{n_morphs_prune}_pruned.mp4")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Create analysis figures of evolutionary run(s)")
    parser.add_argument("run_paths", nargs="+")
    parser.add_argument("-t", "--n-threads", type=int, default=8,
                        help="number of threads passed to analyse")
    parser.add_argument("-g", "--generation", type=int,
                        help="generation to analyse")
    parser.add_argument("-p", "--n-parallel", type=int, default=4,
                        help="number of analyses to run in parallel")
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
