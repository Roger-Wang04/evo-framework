import json
from pathlib import Path

def load_best_agent_at_gen(run_path: Path, generation: int):
    gen_path = run_path / f"best_agent_{generation}.json"
    return load_json(gen_path)

def load_population_at_gen(run_path: Path, generation: int):
    gen_path = run_path / f"population_{generation}.json"
    return load_json(gen_path)

def load_run_params(run_path: Path):
    params_path = run_path / "parameters.json"
    return load_json(params_path)

def load_json(path: Path):
    with path.open() as data:
        return json.load(data)
