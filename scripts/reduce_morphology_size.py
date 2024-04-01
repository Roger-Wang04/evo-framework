import json
import pandas.io.json
import numpy as np
from pathlib import Path

db_path = "databases/petal_database_320_voronoi_n1000_gradient"

for n in range(0, 1000):
    path = Path(db_path) / f"morphology_{n}.json"

    cells = json.load(path.open())

    for cell in cells:
        is_constitutive = cell["is_constitutive"]
        cell["is_constitutive"] = 1 if is_constitutive else 0
        if is_constitutive:
            # cell["mult"] = np.exp(-0.03 * (cell["x"] - 10))
            cell["mult"] = 1 - 0.016*(cell["x"] - 10)

    with open(path, 'w', encoding='utf-8') as f:
        f.write(pandas.io.json.dumps(cells, double_precision=4))
