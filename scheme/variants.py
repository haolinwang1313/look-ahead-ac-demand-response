"""Variants of the proposed bid for the sensitivity runs in the emulator.

RULE~foresight     told the true outdoor temperature and outage times (not the humidity)
RULE~persist       the last price stays for 12 h
RULE~onebus        does not know the limit of line 6-7
RULE~load+0.1      forecast of the load other than cooling off by +10 % at 12 h ahead, growing linearly from zero now (any number, + or -)
RULE~blur0.2       thermal parameters known only roughly: U, H, CM, capacity and (for on-off units) CA of each home off by a random factor (20 % st. dev.)
RULE~alpha0.1      weight of discomfort against money (0.05 in the paper)
RULE~light0.5      weight of a home that is empty or too cool, relative to an occupied one that is too warm (0.1 in the paper)
RULE~passes1       forward and backward passes per round (eight at startup and changes of generator status)
RULE~flat          omit the slope of the marginal value of stored cooling
RULE~nocycles      submit planned demand instead of the power of the on-off units
"""
import re
import numpy as np
import network
from emulator import RULES, in_window
from bidding import DT, STEPS, Planner
from path import PathPlanner


class Foresight:
    def __init__(self, *a, case, **kw):
        super().__init__(*a, **kw)
        c = case
        self.true = (c['to'][:-1] + c['to'][1:]) / 2
        self.out = in_window(c, np.arange(len(self.true)) * 300)
        both = np.r_[self.table[None], self.table[c['unit']]]
        self.table = {None: both, c['unit']: both}

    def outdoor(self, n0, to):
        usual, k = super().outdoor(n0, to), n0 + np.arange(self.steps)
        known, k = k < len(self.true), np.minimum(k, len(self.true) - 1)
        self.idx = self.idx + 288 * (known & self.out[k])
        return np.where(known, self.true[k], usual)


class Persist:
    def update(self, sec, to, rh, lmp, *a):
        self.last = lmp
        return super().update(sec, to, rh, lmp, *a)

    def clear(self, k, demand):
        return self.last


class LoadError:
    def __init__(self, *a, error, **kw):
        super().__init__(*a, **kw)
        self.drift = 1 + error * np.arange(self.steps) / (self.steps - 1)

    def observe(self, *a):
        super().observe(*a)
        self.base = self.base * self.drift


class Blur:
    def __init__(self, *a, spread, **kw):
        super().__init__(*a, **kw)
        rng = np.random.default_rng(1)
        for k in ('U', 'H', 'CM', 'cap') + ('CA',) * hasattr(self, 'CA'):
            setattr(self, k, getattr(self, k) * np.exp(rng.normal(0, spread, len(self.L))))
        self.kappa, self.beta = self.H / (self.U + self.H), 1 - np.exp(-DT * self.H / self.CM)


def parse(rule, extra=()):
    """Reject ambiguous combinations before constructing any planner."""
    bid, *mods = rule.split('~')
    if bid not in (*RULES, 'benchmark', 'fixed_setpoints'):
        raise ValueError(f'Unknown scheme {bid}')
    args = {}
    for m in mods:
        key, value = re.fullmatch(r'([a-z]*)(.*)', m).groups()
        if key in args:
            raise ValueError(f'Duplicate modifier {key}')
        if key in ('passes', 'seed', 'early', 'tight', 'auto'):
            if not value.isdigit() or (int(value) == 0 and key != 'seed'):
                raise ValueError(f'Invalid modifier {m}')
            value = int(value)
            if key in ('early', 'tight', 'auto') and value % 5:
                raise ValueError(f'Expected a multiple of five minutes: {m}')
        elif key in ('load', 'blur', 'alpha', 'light'):
            value = float(value)
            if not np.isfinite(value) or (key == 'blur' and value < 0) or (key in ('alpha', 'light') and value <= 0):
                raise ValueError(f'Invalid modifier {m}')
        elif value or key not in ('foresight', 'persist', 'onebus', 'flat', 'nocycles', 'rated', 'curve', *extra):
            raise ValueError(f'Unknown modifier {m}')
        args[key] = value
    for group in (('early', 'tight', 'auto'), ('rated', 'curve'), ('foresight', 'persist', 'onebus', 'load', 'blur')):
        if len(args.keys() & set(group)) > 1:
            raise ValueError(f'Conflicting modifiers in {rule}')
    if bid not in RULES:
        allowed = {'seed', 'early', 'tight', 'auto'}
        if bid == 'benchmark':
            allowed.update(('curve', 'rated'))
        if args.keys() - allowed:
            raise ValueError(f'No look-ahead bid in {rule}')
    if 'rated' in args and 'nocycles' in args:
        raise ValueError(f'No demand curve submitted in {rule}')
    return bid, args


def options(rule, c, steps=STEPS):
    """Arguments of emulator.run for the specified bidding rule."""
    bid, args = parse(rule)
    early = next((f'{k}{args[k]}' for k in ('early', 'tight', 'auto') if k in args), '')
    report = next((k for k in ('curve', 'rated') if k in args), None)
    make = planner(args, c, steps) if bid in RULES else Planner
    return dict(rule=bid, seed=args.get('seed', 0), planner=make, early=early, report=report)


def planner(args, c, steps):
    Base, kw = PathPlanner, dict(steps=steps)
    if args.keys() & {'passes', 'flat', 'nocycles'}:
        class Base(PathPlanner):
            passes = args.get('passes', PathPlanner.passes)
            sloped, cycles = 'flat' not in args, 'nocycles' not in args

    if 'foresight' in args:
        class Forecast(Foresight, Base):
            pass
        Base, kw['case'] = Forecast, c
    elif 'persist' in args:
        class Constant(Persist, Base):
            pass
        Base = Constant
    elif 'load' in args:
        if steps == 1:
            raise ValueError('Load drift requires at least two steps')
        class Drift(LoadError, Base):
            pass
        Base, kw['error'] = Drift, args['load']
    elif 'blur' in args:
        class Uncertain(Blur, Base):
            pass
        Base, kw['spread'] = Uncertain, args['blur']
    elif 'onebus' in args:
        limit, network.LIMIT = network.LIMIT, 1e9
        try:
            tables = {o: network.price_table(c['q5'], c['q9'], o) for o in (None, c['unit'])}
        finally:
            network.LIMIT = limit

    def create(homes, hist, tab, alpha, limits):
        return Base(homes, hist, tables if 'onebus' in args else tab, args.get('alpha', alpha), limits,
                    light=args.get('light', .1), **kw)
    return create
