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
from multiprocessing import Pool
import io
from matplotlib.patches import Polygon
from matplotlib.collections import PatchCollection
from matplotlib.colors import ListedColormap


CURRENT_DIR = Path(os.path.dirname(os.path.realpath(__file__)))
PROJECT_ROOT = Path(CURRENT_DIR / "..").resolve()
DEFAULT_ANALYSE_BIN = PROJECT_ROOT / "build" / "analyse"


def make_plots(run_path: Path, analyse_bin: Path = DEFAULT_ANALYSE_BIN, threads: int = 12):
    run_name = run_path.stem
    run_output_path = PROJECT_ROOT / "analysis_output" / run_name
    figures_path = run_output_path / "figures"
    figures_path.mkdir(parents=True, exist_ok=True)

    print(f"--- {run_name} ---")

    gen = get_last_generation(run_path)
    run_params = load_run_params(run_path)
    best_agent = load_best_agent_at_gen(run_path, gen)
    database_path = PROJECT_ROOT / run_params["morphology_database"]

    print(
        f"Best agent fitness: {best_agent['phenotype']['fitness']} ({best_agent['id']})")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Jacobian analysis of developmental dynamics")
    parser.add_argument("run_paths", nargs="+")
    parser.add_argument("-p", "--n-parallel", type=int, default=4,
                        help="number of analyses to run in parallel")
    parser.add_argument("-b", "--analyse-bin", type=str,
                        default=DEFAULT_ANALYSE_BIN,
                        help="location of analyse binary")

    args = parser.parse_args()

    run_paths = [Path(path) for path in args.run_paths]

    with Pool(args.n_parallel) as pool:
        pool.map(
            partial(make_plots, analyse_bin=args.analyse_bin, threads=args.n_threads),
            run_paths)
