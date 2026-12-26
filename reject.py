"""Invalid claims and inadequate limiting intervals."""

from pathlib import Path
import json
from limit import evaluate

base = Path(__file__).with_name("signs.json").read_text()
evaluate(base)
trials = []


def change(key, value):
    row = json.loads(base)
    if value is None:
        del row[key]
    else:
        row[key] = value
    trials.append(json.dumps(row))


change("full", ["0.059", "0.127"])
change("full", ["0.058", "0.126"])
change("full", ["-0.1", "0.127"])
change("full", ["0.127", "0.058"])
change("tenth", ["-0.108", "-0.101"])
change("tenth", ["-0.109", "-0.102"])
change("tenth", ["-0.109", "0.01"])
change("S", ["0.084", "0.14"])
change("S", ["0.083", "0.135"])
change("laplace_full", ["0.242", "0.2421"])
change("laplace_tenth", ["0.595", "0.61"])
change("S", None)
change("full", [True, False])
change("full", ["NaN", "0.127"])
change("full", ["0.05", "0.15", "0.20"])
change("finite_epsilon", True)
trials.append(base.replace("{", '{"full":["0.02","0.3"],'))
for i, t in enumerate(trials):
    try:
        evaluate(t)
    except ValueError:
        continue
    raise RuntimeError(f"incorrect acceptance {i}")
print("PASS:", len(trials), "rejections and one valid input")
