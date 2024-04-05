import json
import cbor2
from pathlib import Path

def load_best_agent_at_gen(run_path: Path, generation: int):
    gen_path = run_path / f"best_agent_{generation}.json"
    return load_json(gen_path)

def load_population_at_gen(run_path: Path, generation: int, cbor: bool = True):
    extension = "cbor" if load_cbor else "json"
    gen_path = run_path / f"population_{generation}.{extension}"

    if cbor:
        return load_cbor(gen_path)
    else:
        return load_json(gen_path)

def load_run_params(run_path: Path):
    params_path = run_path / "parameters.json"
    return load_json(params_path)

def load_json(path: Path):
    with path.open() as data:
        return json.load(data)

def load_cbor(path: Path):
    data = path.read_bytes()
    return cbor2.loads(data)

def get_last_generation(path: Path):
    if not path.exists():
        raise FileNotFoundError(f"{path} does not exist")

    max_gen = -1

    for pop_file in path.glob("population_*.cbor"):
        gen = int(pop_file.stem.split("_")[1])

        if gen > max_gen:
            max_gen = gen

    return max_gen
