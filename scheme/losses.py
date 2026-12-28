"""Network loss that belongs to the generation cost of emulator.score: AC power flow of the dispatch solved there, repeated until
loss and dispatch agree.

The loss recorded in a co-simulation would favour rules that submit a demand curve.  During the outage of unit 2, unit 1 alone covers
what the market got wrong between two clearings (about 20 MW for the benchmark, 3 MW for ours), so the recorded loss is up to
1.7 MW too high exactly when energy is dearest.
"""
import numpy as np
from pypower.api import ppoption, runpf
from emulator import LOSS, SCALE, scored_window
from network import solve

QUIET = ppoption(VERBOSE=0, OUT_ALL=0)


def ac_loss(grid, q, units, out):
    """Loss [MW] when the loads q at buses 5, 7 and 9 are served by `units`, the outputs of the units in service; bus 2 balances, or
    bus 1 while unit 2 is out.  nan if the power flow does not converge."""
    case = dict(version='2', baseMVA=100., **{k: np.array(grid[k], float) for k in ('bus', 'gen', 'branch', 'areas')})
    case['gen'], case['bus'][[4, 6, 8], 2] = case['gen'][:4], q
    on = np.arange(4) != (-1 if out is None else out)
    case['gen'][:, 1], case['gen'][:, 7] = 0, on
    case['gen'][on, 1] = units
    r, ok = runpf(case, QUIET)
    return r['gen'][:, 1].sum() - r['bus'][:, 2].sum() if ok else np.nan


class SettlementFailure(RuntimeError):
    """Record failed zero-based scored steps and the loss used in that iteration."""
    def __init__(self, n, loss, **failures):
        self.failures = {k: np.flatnonzero(v).tolist() for k, v in failures.items() if np.any(v)}
        self.loss = loss
        super().__init__(f'round {n}: {self.failures}')


def settled(grid, c, x):
    """Loss [MW] in each of the 576 steps that emulator.score(c, x) looks at.  grid = contents of sgip1_pp.json."""
    day, out = np.arange(576) % 288, scored_window(c)
    q = np.stack([c['q5'][day], c['fixed7'][day] + SCALE * x['feeder'], c['q9'][day]], 1)
    loss, price, new = np.full(576, LOSS), np.zeros(576), np.zeros(576)
    for n in range(20):
        s = q * (1 + loss / q.sum(1))[:, None]
        for k, o in ((~out, None), (out, c['unit'])):
            price[k], _, _, units = solve(*s[k].T, o)
            new[k] = [ac_loss(grid, a, u, o) for a, u in zip(q[k], units)]
        bad = np.flatnonzero(np.isnan(price) | np.isnan(new))
        if len(bad) and c.get('extra_scores'):
            raise SettlementFailure(n, loss, unserved=np.isnan(price), ac_failure=np.isnan(new))
        if len(bad):
            raise RuntimeError(f'round {n}: load not served or no power flow in steps {bad}')
        if np.abs(new - loss).max() < 1e-3:
            return new
        if n == 19 and c.get('extra_scores'):
            raise SettlementFailure(n, loss, loss_failure=np.abs(new - loss) >= 1e-3)
        loss = new.copy()
    raise RuntimeError('loss and dispatch do not settle')
