"""Variants of the proposed bid for the sensitivity runs in the emulator.

RULE~foresight     told the true outdoor temperature and outage times (not the humidity)
RULE~persist       the last price stays for 12 h
RULE~onebus        does not know the limit of line 6-7
RULE~load+0.1      forecast of the load other than cooling off by +10 % at 12 h ahead, growing linearly from zero now (any number, + or -)
RULE~blur0.2       thermal parameters known only roughly: U, H, CM and capacity of each home off by a random factor (20 % st. dev.)
RULE~alpha0.1      weight of discomfort against money (0.05 in the paper)
RULE~light0.5      weight of a home that is empty or too cool, relative to an occupied one that is too warm (0.1 in the paper)
"""
import numpy as np
import network
from emulator import in_window
import bidding
from bidding import DT, STEPS, Planner


NAMES = 'foresight', 'persist', 'onebus', 'load', 'blur', 'alpha', 'light'


class Foresight(Planner):
    def __init__(self, c, *a):
        super().__init__(*a)
        steps = len(c['to']) - 1
        self.true = (c['to'][:-1] + c['to'][1:]) / 2
        self.out = in_window(c, np.arange(steps) * 300)
        both = np.r_[self.table[None], self.table[c['unit']]]                # price rows with the grid intact, then with the unit out
        self.table = {None: both, c['unit']: both}

    def outdoor(self, n0, to):
        usual, k = super().outdoor(n0, to), n0 + np.arange(STEPS)
        known, k = k < len(self.true), np.minimum(k, len(self.true) - 1)
        self.idx = self.idx + 288 * (known & self.out[k])
        return np.where(known, self.true[k], usual)


class Persist(Planner):
    def update(self, sec, to, rh, lmp, *a):
        self.last = lmp
        return super().update(sec, to, rh, lmp, *a)

    def forward(self, W):
        self.p[:] = self.last
        return np.zeros(len(self.L), bool)


class LoadError(Planner):
    def __init__(self, error, *a):
        super().__init__(*a)
        self.drift = 1 + error * np.arange(STEPS) / (STEPS - 1)

    def observe(self, *a):
        super().observe(*a)
        self.base = self.base * self.drift


class Blur(Planner):
    def __init__(self, spread, *a):
        super().__init__(*a)
        rng = np.random.default_rng(1)
        for k in ('U', 'H', 'CM', 'cap'):
            setattr(self, k, getattr(self, k) * np.exp(rng.normal(0, spread, len(self.L))))
        self.kappa, self.beta = self.H / (self.U + self.H), 1 - np.exp(-DT * self.H / self.CM)


def options(rule, c):
    """Arguments of emulator.run for a rule name with modifiers, such as benchmark~curve or limits_ignored~early15~alpha0.1:
    ~early30, ~tight30, ~auto30 (early start), ~rated, ~curve (what the aggregator submits), ~seed1 (other house states at the start), and one of the variants above."""
    bid, *mods = rule.split('~')
    if bid not in ('benchmark', 'fixed_setpoints', 'proposed', 'limits_ignored', 'full_only', 'off_only'):
        raise ValueError(f'Unknown scheme {bid}')
    for m in mods:
        if not m.startswith((*NAMES, 'early', 'tight', 'auto', 'seed', 'grid', 'rated', 'curve')):
            raise ValueError(f'Unknown modifier {m}')
    pick = lambda *heads: next((m for m in mods if m.startswith(heads)), '')
    if pick('grid'):
        bidding.GRID = int(pick('grid')[4:])
    return dict(rule=bid, seed=int(pick('seed')[4:] or 0), planner=planner(pick(*NAMES), c),
                early=pick('early', 'tight', 'auto'), report=pick('rated', 'curve') or None)


def planner(name, c):
    """What to pass to emulator.run for the part of the rule name after '~'."""
    if name == 'foresight':
        return lambda *a: Foresight(c, *a)
    if name == 'persist':
        return Persist
    if name == 'onebus':
        limit, network.LIMIT = network.LIMIT, 1e9
        tables = {o: network.price_table(c['q5'], c['q9'], o) for o in (None, c['unit'])}
        network.LIMIT = limit
        return lambda homes, hist, _, *a: Planner(homes, hist, tables, *a)
    if name.startswith('load'):
        return lambda *a: LoadError(float(name[4:]), *a)
    if name.startswith('blur'):
        return lambda *a: Blur(float(name[4:]), *a)
    if name.startswith('alpha'):
        return lambda homes, hist, tables, _, limits: Planner(homes, hist, tables, float(name[5:]), limits)
    if name.startswith('light'):
        return lambda *a: Planner(*a, light=float(name[5:]))
    return Planner
