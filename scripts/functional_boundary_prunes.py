from helpers import \
    load_best_agent_at_gen, load_run_params, \
    load_json
import numpy as np
from pathlib import Path
import json
import subprocess
from multiprocessing import Pool
import matplotlib.pyplot as plt
import argparse
from functools import partial

from analysis_plots import (
    DEFAULT_ANALYSE_BIN,
    PROJECT_ROOT,
    visualize_proteins_plot,
    umap_heatmap_cluster_plot,
)

def functional_prune(run: (int, Path), patch_json: str = "{}", generation: int = None,
                     analyse_bin: Path = DEFAULT_ANALYSE_BIN, threads: int = 12):
    gen, run_path = run
    run_name = run_path.stem
    run_output_path = PROJECT_ROOT / "analysis_output" / "functional_prunes" / run_name
    run_output_path.mkdir(parents=True, exist_ok=True)

    print(f"--- {run_name} ---")
    print(f"Prune ancestor in {gen}")

    run_params = load_run_params(run_path)
    best_agent = load_best_agent_at_gen(run_path, 30_000)
    database_path = PROJECT_ROOT / run_params["morphology_database"]
    ancestry = load_json(
        PROJECT_ROOT
        / f"analysis_output/{run_name}/ancestry_{best_agent['id']}_evolution.json"
    )
    boundary_agent = next(filter(lambda a: a["gen"] == gen, ancestry))["agent"]

    # Write to file so we can use -A in develop
    boundary_agent_file = run_output_path / f"agent_pruned_{boundary_agent['id']}.json"
    with open(boundary_agent_file, "w+") as f:
        json.dump(boundary_agent, f)

    # Patch JSON
    patch_json = json.loads(patch_json)
    patch_json["morphology_database"] = str(database_path)  # fix database path
    patch_json_str = json.dumps(patch_json)

    print(f"Patch JSON: {patch_json_str}")

    n_morphs_prune = 20
    # cmd = [
    #     analyse_bin,
    #     "prune",
    #     "-A", boundary_agent_file,
    #     "-R", run_path,
    #     "-P", f'{{"morphology_database": "{database_path}"}}',
    #     "-t", str(threads),
    #     "-N", str(n_morphs_prune),
    #     "-o", run_output_path,
    #     "-r"
    # ]
    # print(f"Running {cmd}")
    # subprocess.run(cmd, check=True)

    pruned_agent_path = run_output_path / f"pruned_morph{n_morphs_prune}_{boundary_agent['id']}.json"

    cmd = [
        analyse_bin,
        "develop",
        "-A", pruned_agent_path,
        "-R", run_path,
        "-P", patch_json_str,
        "-o", run_output_path
    ]
    print(f"Running {cmd}")
    subprocess.run(cmd, check=True)

    # make plots
    print(f"Plots for {run_name}")
    morphology_id = boundary_agent["phenotype"]["morphology_id"]
    cells = load_json(
        PROJECT_ROOT / run_params['morphology_database'] / f"morphology_{morphology_id}.json")

    development_morphs_pruned = load_json(
        run_output_path / f"development_pruned_morph{n_morphs_prune}_{boundary_agent['id']}.json")
    protein_states = np.array(
        development_morphs_pruned["samples"][-1][1]["protein_states"]).T

    visualize_proteins_plot(protein_states, cells, proteins_viz=list(range(12)))
    plt.savefig(run_output_path /
                f"proteins_{pruned_agent_path.stem}.png")

    umap_heatmap_cluster_plot(protein_states, cells)
    plt.savefig(run_output_path /
                f"umap_{pruned_agent_path.stem}.png")

    plt.close("all")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Create analysis figures of evolutionary run(s)")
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

    step = 500
    def bpt_range(start, end, step=step):
        return list(range(start, end + 1, step))

    gradient_bperiods = {
        0: [[18_000], [29_500]],
        1: [bpt_range(1000, 3000), bpt_range(6_000, 8_000), [25_000]],
        2: [[4500], bpt_range(12_000, 16_000), [21_000], [23_000], [26_000]],
        3: [],
        4: [],
        5: [[13_500]], # NEW BOUNDARY
        6: [[5000], [29_500]], # NEW BOUNDARY
        7: [[1000]], # NEW BOUNDARY
        8: [[11_500], [13_000]],  # NEW BOUNDARY
        9: [],
        10: [[15_500]], # NEW BOUNDARY
        11: [[24_500]], # NEW BOUNDARY
        12: [[3500], [5000], [10_500], [17_000], [26_500]], # NEW BOUNDARY
        13: [bpt_range(7000, 8000), [11_000], [13_000, 13_500], [15_500, 16_000],
             [19_500, 20_000], [23_500], [26_000], [27_000, 27_500], [29_500, 30_000]],
        14: [],
        15: [[3500], [28_000], [29_500]],
        16: [bpt_range(11_500, 12_500), [20_000], [21_000, 21_500]],
        17: [bpt_range(23_500, 28_500)],
        18: [bpt_range(500, 4000), bpt_range(10_000, 13_000), [20_000, 20_500],
             [24_000], [29_500, 30_000]],
        19: [[17_500]],  # NEW BOUNDARY
        20: [[27_500]],  # NEW BOUNDARY
        21: [[3000], [5500]],  # NEW BOUNDARY
        22: [[5500]],  # NEW BOUNDARY
        23: [],
        24: [[10_500], bpt_range(12_000, 16_500)],
        25: [[19_500]],  # NEW BOUNDARY
        26: [[25_000], [29_500, 30_000]],
        27: [bpt_range(10_500, 12_500), [14_000], [16_000], [17_500]],
        28: [[21_500], [26_500], [30_000]],
        29: [bpt_range(500, 1500), [3500], [4500], [6500, 7000], [8000],
             bpt_range(11_000, 12_000), bpt_range(14_000, 15_000), [24_500]],
        30: [],
        31: [],
        32: [[6500], bpt_range(10_000, 11_000)],  # NEW BOUNDARY
        33: [],
        34: [bpt_range(2000, 30_000)]
    }
    gradient_bperiods = {
        k: v
        for k, v in sorted(
            gradient_bperiods.items(),
            key=lambda item: (sum([len(i) for i in item[1]]), item[0]),
            reverse=True)}

    stoch_gradient_bperiods = {
        0: [bpt_range(2500, 7500), [8500], bpt_range(9500, 25_000), bpt_range(28_500, 30_000)],
        1: [[1000], [24_500, 25_000]], # NEW BOUNDARY?
        2: [],
        3: [bpt_range(2500, 17_000), [23_000, 23_500], bpt_range(25_500, 30_000)],
        4: [bpt_range(4000, 28_500)],
        5: [bpt_range(1000, 30_000)],
        6: [[23_000], [29_000]],  # NEW BOUNDARY
        7: [],
        8: [bpt_range(500, 30_000)],
        9: [[5000], [16_000], [17_000]],
        10: [bpt_range(16_000, 30_000)],
        11: [],
        12: [[13_500], [17_000]],  # NEW BOUNDARY
        13: [[3500, 4000], bpt_range(6000, 7500), [14_000], [20_000, 20_500], bpt_range(27_000, 28_000)],
        14: [bpt_range(4500, 9500), [16_500]],
        15: [],
        16: [bpt_range(7500, 15_000)],
        17: [[1500], [7000], bpt_range(9500, 10_500), [14_500], [19_000]],
        18: [[4500], [8000], [9000], [14_000], [16_000]],
        19: [],
        20: [],
        21: [bpt_range(2000, 30_000)],
        22: [bpt_range(7000, 8000), [9500], [11_000, 11_500], [15_000, 15_500], [17_000], [19_000],
             [19_500], bpt_range(20_000, 24_000), bpt_range(28_000, 30_000)],
        23: [bpt_range(1000, 30_000)],
        24: [[10_000], [11_500], bpt_range(25_500, 30_000)],
        25: [[8000]],
        26: [],
        27: [[6000]],
        28: [[8500], [13_500], [21_500, 22_000], bpt_range(28_000, 30_000)],
        29: [],
        30: [[500], [5500, 6000], bpt_range(22_500, 24_500)],
        31: [[6500], [10_000, 10_500], [11_500, 12_000]],
        32: [],
        33: [[9500], [16_000], [18_500], bpt_range(29_000, 30_000)],
        34: [[1000], [3500], bpt_range(6400, 30_000)]
    }
    stoch_gradient_bperiods = {
        k: v
            for k, v in sorted(
            stoch_gradient_bperiods.items(),
            key=lambda item: (sum([len(i) for i in item[1]]), item[0]),
            reverse=True)}

    det_runs = []
    stoch_runs = []

    for run_id, gens in gradient_bperiods.items():
        if len(gens) == 0:
            continue
        run_name = f"GradientNoHK_{run_id}"
        path = PROJECT_ROOT / "results" / run_name
        det_runs.append((gens[-1][-1], path))

    for run_id, gens in stoch_gradient_bperiods.items():
        if len(gens) == 0:
            continue
        run_name = f"GradientStoch_{run_id}"
        path = PROJECT_ROOT / "results" / run_name
        stoch_runs.append((gens[-1][-1], path))

    det_analyse_bin = PROJECT_ROOT / "build" / "analyse"
    stoch_analyse_bin = PROJECT_ROOT / "build_stoch" / "analyse"

    with Pool(args.n_parallel) as pool:
        pool.map(
            partial(functional_prune, patch_json=args.overwrite_parameters,
                    generation=args.generation, analyse_bin=det_analyse_bin,
                    threads=args.n_threads),
            det_runs)

    with Pool(args.n_parallel) as pool:
        pool.map(
            partial(functional_prune, patch_json=args.overwrite_parameters,
                    generation=args.generation, analyse_bin=stoch_analyse_bin,
                    threads=args.n_threads),
            stoch_runs)
