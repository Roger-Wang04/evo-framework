from helpers import \
    load_best_agent_at_gen, load_population_at_gen, load_run_params, \
    get_last_generation
from pathlib import Path
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import pandas as pd
import seaborn as sns

CURRENT_DIR = Path(os.path.dirname(os.path.realpath(__file__)))
PROJECT_ROOT = Path(CURRENT_DIR / "../").resolve()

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

def plot_genome_evolution(run_path, gens=30000, step=500):
    data = []

    for gen in range(0, gens, step):
        population = load_population_at_gen(run_path, gen, cbor=True)
        lengths, n_genes, n_tfbs, fitness = get_population_length_dist(population)

        for i, _ in enumerate(lengths):
            data.append([gen, lengths[i], n_genes[i], n_tfbs[i], fitness[i]])

    df = pd.DataFrame(data, columns=["gen", "length", "n_genes", "n_tfbs", "fitness"])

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

    return fig, axs

if __name__ == "__main__":
    runs = {
        # "Narrow": [
        #     ("NarrowHousekeeping_0", 30_000), ("NarrowHousekeeping_1", 30_000),
        #     ("NarrowHousekeeping_2", 30_000)
        # ],
        # "Wide": [
        #     ("WideHousekeeping_0", 30_000), ("WideHousekeeping_1", 30_000),
        #     ("WideHousekeeping_2", 30_000)
        # ],
        "Symmetric": [
            # ("SymmetricHousekeeping_0", 30_000), ("SymmetricHousekeeping_1", 30_000),
            # ("SymmetricHousekeeping_2", 30_000)
            ("SymmetricHousekeepingAbsExpFit_1", 30_000)
        ],
        # "Gradient": [
        #     ("GradientHousekeeping_0", 30_000), ("GradientHousekeeping_1", 30_000),
        #     ("GradientHousekeeping_2", 30_000)
        # ]
    }

    for condition, condition_runs in runs.items():
        print(f"======== {condition} ========")

        for run_name, _ in condition_runs:
            figures_path = Path(PROJECT_ROOT / f"analysis_output/{run_name}/figures")
            figures_path.mkdir(parents=True, exist_ok=True)

            print(f"--- {run_name} ---")
            run_path = Path(PROJECT_ROOT / f"results/{run_name}")

            gen = get_last_generation(run_path)

            run_params = load_run_params(run_path)
            population = load_population_at_gen(run_path, gen, cbor=True)
            best_agent = load_best_agent_at_gen(run_path, gen)

            print(f"Best agent fitness: {best_agent['phenotype']['fitness']} ({best_agent['id']})")

            fig, ax = plot_genome_evolution(run_path, gens=gen, step=200)
            plt.savefig(figures_path / f"genome_evolution.png", dpi=300)
