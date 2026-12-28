"""Price at bus 7 and least-cost dispatch of the 9-bus system with the 150 MW limit of line 6-7 (DC power flow).

With the unit at bus 2 out, line 6-7 fills up once bus 7 draws
about 225 MW, and the bus-7 price then rises above the marginal cost of every unit.
"""
import numpy as np

# quadratic, linear and fixed cost [USD/MW2h, USD/MWh, USD/h], Pmin, Pmax [MW] of the units at buses 1, 2, 3, 9
UNITS = np.array([(.03, 1.3, 180, 10, 247), (.085, 3, 100, 10, 192), (.122, 5, 135, 10, 128), (3, 50, 1500, 0, 250)], float)
LIMIT = 150.
RING = np.array([.092, .17, .1008, .072, .161, .085])           # reactance of lines 4-5, 5-6, 6-7, 7-8, 8-9, 9-4
_to4 = 1 - np.cumsum(RING) / RING.sum()                          # seen from bus 5, 6, 7, 8, 9: part of the ring ahead of it
_flow = np.r_[1 - _to4[:2], -_to4[2:]]                           # flow on 6-7 per MW fed in at bus 5, 6, 7, 8, 9 and taken out at bus 4
F5, F7, F9 = _flow[[0, 2, 4]]
UNIT_FLOW = np.array([0, _flow[3], _flow[1], _flow[4]])          # units 1, 2, 3 sit behind buses 4, 8, 6
Q7 = np.arange(60., 400.5, 1.)                                   # bus-7 load of the price table [MW]


def solve(q5, q7, q9, out=None):
    """Cheapest dispatch of the loads [MW] with unit `out` missing.
    Returns the bus-7 price [USD/kWh], the cost [USD/h], the flow on 6-7 [MW] and the output of the units in service."""
    q5, q7, q9 = (x.ravel() for x in np.broadcast_arrays(*(np.asarray(q, float) for q in (q5, q7, q9))))
    on = [i for i in range(4) if i != out]
    a, b, c, lo, hi = UNITS[on].T
    f = UNIT_FLOW[on]

    def balance(mu, load):
        """Unit outputs that serve `load` when a MW of flow on 6-7 costs mu; also the price at bus 4."""
        l, u = np.zeros(len(load)), np.full(len(load), 6000.)
        for _ in range(48):
            m = (l + u) / 2
            short = np.clip((m[:, None] - mu[:, None] * f - b) / (2 * a), lo, hi).sum(1) < load
            l, u = np.where(short, m, l), np.where(short, u, m)
        return u, np.clip((u[:, None] - mu[:, None] * f - b) / (2 * a), lo, hi)

    load, own = q5 + q7 + q9, -(F5 * q5 + F7 * q7 + F9 * q9)
    mu = np.zeros(len(load))
    price, P = balance(mu, load)
    k = np.flatnonzero(own + P @ f > LIMIT + 1e-6)
    if len(k):
        l, u = np.zeros(len(k)), np.full(len(k), 6000.)
        for _ in range(40):
            m = (l + u) / 2
            over = own[k] + balance(m, load[k])[1] @ f > LIMIT
            l, u = np.where(over, m, l), np.where(over, u, m)
        mu[k] = u
        price[k], P[k] = balance(u, load[k])
    flow = own + P @ f
    ok = (np.abs(P.sum(1) - load) < 1e-3) & (flow < LIMIT + 1e-3)
    return np.where(ok, (price - mu * F7) / 1000, np.nan), (a * P ** 2 + b * P + c).sum(1), flow, P


def price_table(q5, q9, out=None):
    """Bus-7 price for each clock step (rows, loads q5 and q9) and each Q7; loads that cannot be served keep the last price."""
    p = solve(q5[:, None], Q7[None], q9[:, None], out)[0].reshape(len(q5), -1)
    return np.maximum.accumulate(np.where(np.isnan(p), 0, p), 1)


def at(table, k, q):
    """Price in clock step k at bus-7 load q."""
    x = np.clip(q - Q7[0], 0, len(Q7) - 1.000001)
    j = np.asarray(x).astype(int)
    return table[k, j] * (1 - x + j) + table[k, j + 1] * (x - j)


if __name__ == '__main__':                                       # self-check against pypower: network.py SGIP1_PP.json
    import json, sys
    from pypower.api import ppoption, rundcopf
    d, opt, rng = json.load(open(sys.argv[1])), ppoption(VERBOSE=0, OUT_ALL=0), np.random.default_rng(0)
    worst, full = np.zeros(2), 0
    for n in range(400):
        out = (None, 1)[n % 2]
        q = rng.uniform((80, 90, 115), (125, 290 if out else 400, 170))
        c = dict(version='2', baseMVA=100., areas=np.array(d['areas']), **{k: np.array(d[k], float) for k in ('bus', 'gen', 'branch', 'gencost')})
        c['gen'], c['gencost'], c['bus'][[4, 6, 8], 2] = c['gen'][:4], c['gencost'][:4], q
        c['gen'][1, 7] = out is None
        r = rundcopf(c, opt)
        p, cost, flow, _ = solve(*q, out)
        assert r['success'] and not np.isnan(p[0]), (q, out)
        worst = np.maximum(worst, [abs(p[0] - r['bus'][6, 13] / 1000), abs(cost[0] + (100 if out else 0) - r['f'])])
        full += flow[0] > LIMIT - 1e-3
    print(f'400 random loads, line 6-7 full in {full}: largest price difference {worst[0]:.2e} USD/kWh, cost {worst[1]:.2e} USD/h')
