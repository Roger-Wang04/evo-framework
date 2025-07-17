import argparse
import json
import os
import subprocess
from functools import partial
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from helpers import (adjacency_divergence, cell_cluster, cell_pca, draw_genome,
                     get_last_generation, grn_from_chromosome,
                     grn_from_chromosome_compact, grn_to_graphviz,
                     highlight_conserved_graphviz, load_best_agent_at_gen,
                     load_json, load_population_at_gen, load_run_params,
                     make_movie, trace_ancestry)

CURRENT_DIR = Path(os.path.dirname(os.path.realpath(__file__)))
PROJECT_ROOT = Path(CURRENT_DIR / "..").resolve()
DEFAULT_ANALYSE_BIN = PROJECT_ROOT / "build" / "analyse"

def get_evolutionary_trajectory_stats(run_path, end_gen, step=100, save_df_path=None):
    gen = 0
    records = []

    while gen <= end_gen:
        pop = load_population_at_gen(run_path, gen)
        fitnesses = np.array(list(map(lambda agent: agent["phenotype"]["fitness"], pop["agents"])))
        q75, q25 = np.percentile(fitnesses, [75 ,25])
        iqr = q75 - q25
        median = np.median(fitnesses)

        records.append({
            "generation": gen,
            "iqr": iqr,
            "median": median
        })

        gen += step

    df = pd.DataFrame(records)

    if save_df_path is not None:
        df.to_csv(save_df_path)

    return df

def evolutionary_trajectory_stats(run_path: Path):
    run_name = run_path.stem

    trajactory_dfs_path = PROJECT_ROOT / "analysis_output" / "fitness_trajectory_dfs"
    trajactory_dfs_path.mkdir(parents=True, exist_ok=True)

    gen = get_last_generation(run_path)

    print(f"--- {run_name} ---")
    df_output_path = trajactory_dfs_path / f"{run_name}.csv"
    get_evolutionary_trajectory_stats(run_path, gen, save_df_path=df_output_path)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Create median evolutionary trajactory dataframes of evolutionary run(s)")
    parser.add_argument("run_paths", nargs="+")
    parser.add_argument("-p", "--n-parallel", type=int, default=4,
                        help="number of analyses to run in parallel")

    args = parser.parse_args()

    run_paths = [Path(path) for path in args.run_paths]

    with Pool(args.n_parallel) as pool:
        pool.map(
            evolutionary_trajectory_stats,
            run_paths)
