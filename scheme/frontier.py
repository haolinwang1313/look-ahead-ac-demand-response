"""Run the offline emulator on a list of schemes, using a fresh state for each.

Usage: python scheme/frontier.py OUTPUT.jsonl "SCHEMES" WEATHER...
Example: python scheme/frontier.py out/base.jsonl "proposed benchmark" hw2017 hw2021
Append a shift in degF or an outage bus to a weather name, e.g. hw2017-8 or hw2021@3.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np

import bidding
import emulator as em
import variants
from losses import settled

INPUTS = Path(__file__).resolve().parents[1] / 'inputs'


def run_cases(rules, weathers):
    grid = json.loads((INPUTS / 'sgip1_pp.json').read_text())
    for name in weathers:
        weather, shift, bus = re.fullmatch(r'(hw2017|hw2021|typical)([+-]\d+)?(?:@([023]))?', name).groups()
        unit = {'0': None, '2': 1, '3': 2}[bus or '2']
        c = em.load(INPUTS / 'history.npz', INPUTS, INPUTS / 'weather' / f'{weather}.dat', unit=unit)
        c['to'][288:] += float(shift or 0)
        for rule in rules:
            bidding.GRID = 16
            x = em.run(c, **variants.options(rule, c))
            x['loss'] = settled(grid, c, x)
            scores, homes = em.score(c, x)
            yield dict(weather=name, rule=rule, **{k: float(v) for k, v in scores.items()}), homes


if __name__ == '__main__':
    output, rules, *weathers = sys.argv[1:]
    path = Path(output)
    path.parent.mkdir(parents=True, exist_ok=True)
    homes = {}
    with path.open('w') as f:
        for r, values in run_cases(rules.split(), weathers):
            homes[f"{r['weather']}|{r['rule']}"] = values
            line = json.dumps(r)
            print(line, file=f, flush=True)
            print(line, flush=True)
    np.savez_compressed(path.with_name(path.stem + '_homes.npz'), **homes)
