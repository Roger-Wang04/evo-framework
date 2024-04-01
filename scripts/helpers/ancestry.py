import pandas as pd
from .load_results import load_population_at_gen
from pathlib import Path
from typing import Dict

def trace_ancestry(agent_id: int, gen: int, dir: str, step: int = 50) -> Dict[int, int]:
    """Get the ancestor trace for the individual with `agent_id` in generation
    `gen` of the run in directory `dir`.

    Example:
        >>> new_ancestry.trace_ancestry(10196, 100, "../results/run_1")
        {100: 10196, 50: 5196, 0: 147}

    Args:
        agent_id: ID of the agent to get ancestry of
        gen: Generation of `agent_id`
        dir: Run directory
        step: Value of `freq_savedata` parameter of the run (i.e. the interval at
              which data is persisted)

    Returns:
        A dictionary where the keys are the generations and the values are the agent
        id's of the agent's ancestor at the corresponding generation.
    """
    ancestry = {}

    ancestor_id = agent_id
    gen = gen

    while ancestor_id != -1:
        pop = load_population_at_gen(Path(dir), gen)

        ancestor = {}

        for agent in pop["agents"]:
            if agent["id"] == ancestor_id:
                ancestor = agent

        ancestry[gen] = ancestor["id"]

        ancestor_id = ancestor["ancestor"]

        # Go back one step
        gen -= step

    return ancestry
