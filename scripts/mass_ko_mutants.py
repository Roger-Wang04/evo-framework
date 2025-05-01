from helpers import \
    load_best_agent_at_gen, load_population_at_gen, load_run_params, \
    draw_genome, grn_from_chromosome, grn_from_chromosome_compact, \
    grn_to_graphviz, load_json, make_movie, \
    trace_ancestry, cell_pca, cell_cluster, get_last_generation, adjacency_divergence, \
    highlight_conserved_graphviz, viz_phenotype
from pathlib import Path
import os
import json
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import pandas as pd
import seaborn as sns
import subprocess
from multiprocessing import Pool
import argparse
from functools import partial

from analysis_plots import (
    DEFAULT_ANALYSE_BIN,
    PROJECT_ROOT,
    visualize_proteins_plot,
    umap_heatmap_cluster_plot,
)

def mass_ko(run_path: Path, patch_json: str = "{}", generation: int = None,
            analyse_bin: Path = DEFAULT_ANALYSE_BIN, threads: int = 12,
            n_dev_repeats: int = 10):
    run_name = run_path.stem
    run_output_path = PROJECT_ROOT / "analysis_output" / run_name
    figures_path = run_output_path / "figures"
    figures_path.mkdir(parents=True, exist_ok=True)

    # Find last generation if specific generation is not specified
    gen = generation if generation is not None else get_last_generation(run_path)

    print(f"--- {run_name} ---")
    print(f"Mass KO generation {gen}")

    run_params = load_run_params(run_path)
    best_agent = load_best_agent_at_gen(run_path, gen)
    database_path = PROJECT_ROOT / run_params["morphology_database"]

    # Patch JSON
    patch_json = json.loads(patch_json)
    patch_json["morphology_database"] = str(database_path)  # fix database path
    patch_json_str = json.dumps(patch_json)

    print(f"Patch JSON: {patch_json_str}")

    n_morphs_prune = 100
    pruned_best_path = run_output_path / f"pruned_morph{n_morphs_prune}_{best_agent['id']}.json"

    best_agent_pruned = load_json(pruned_best_path)

    print(
        f"Best agent fitness: {best_agent['phenotype']['fitness']} ({best_agent['id']})")

    print(
        f"Best agent pruned {n_morphs_prune} fitness: {best_agent_pruned['phenotype']['fitness']} ({best_agent_pruned['id']})")

    # make directory in analysis_output for mutants output
    mutants_output_dir = run_output_path / "ko_mutants"
    mutants_output_dir.mkdir(parents=True, exist_ok=True)

    grn = grn_from_chromosome(best_agent_pruned["genotype"]["chromosome"])
    unique_gene_types = list(set(map(lambda d: d[1]["id"], grn.nodes(data=True))))

    morphology_id = best_agent["phenotype"]["morphology_id"]
    cells = load_json(
        PROJECT_ROOT / run_params['morphology_database'] / f"morphology_{morphology_id}.json")

    # ok, develop mutanst for each unique gene type
    for gene_type in unique_gene_types:
        if gene_type == 0:
            # skip gene type 0, meaningless mutant
            continue

        # we repeat it n times for potential stochastic effects
        for n in range(n_dev_repeats):
            out_file = mutants_output_dir / f"{pruned_best_path.stem}_ko{gene_type}_{n}.json"
            cmd = [
                analyse_bin,
                "develop",
                "-A", pruned_best_path,
                "-R", run_path,
                "-P", patch_json_str,
                "-K", str(gene_type),
                "-f", out_file
            ]
            print(f"Running {cmd}")
            subprocess.run(cmd, check=True)

            # make plots
            development_morphs_pruned = load_json(out_file)
            protein_states = np.array(
                development_morphs_pruned["samples"][-1][1]["protein_states"]).T

            viz_phenotype(development_morphs_pruned["samples"][-1][1], cells)
            plt.savefig(mutants_output_dir /
                        f"phenotype_{pruned_best_path.stem}_ko{gene_type}_{n}.pdf")

            visualize_proteins_plot(protein_states, cells, proteins_viz=list(range(12)))
            plt.savefig(mutants_output_dir /
                        f"proteins_{pruned_best_path.stem}_ko{gene_type}_{n}.png")

            umap_heatmap_cluster_plot(protein_states, cells)
            plt.savefig(mutants_output_dir /
                        f"umap_{pruned_best_path.stem}_ko{gene_type}_{n}.png")

            plt.close("all")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Create analysis figures of evolutionary run(s)")
    parser.add_argument("run_paths", nargs="+")
    parser.add_argument("-t", "--n-threads", type=int, default=8,
                        help="number of threads passed to analyse")
    parser.add_argument("-g", "--generation", type=int,
                        help="generation to analyse")
    parser.add_argument("-p", "--n-parallel", type=int, default=4,
                        help="number of analyses to run in parallel")
    parser.add_argument("-r", "--n-repeats", type=int, default=5,
                        help="number of developmental repeats of each ko mutant")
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
            partial(mass_ko, patch_json=args.overwrite_parameters,
                    generation=args.generation, analyse_bin=args.analyse_bin,
                    threads=args.n_threads, n_dev_repeats=args.n_repeats),
            run_paths)

