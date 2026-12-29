"""Offline simulation of 755 two-state homes with the TESP retail auction."""
import json
from pathlib import Path
import numpy as np

import params as pr
from bidding import Planner, two_sided
from path import PathPlanner
from history import DT, read_weather
from network import at, price_table, solve
from tesp_support.original.hvac_agent import hvac
from tesp_support.original.simple_auction import simple_auction

SCALE, STEP, ALPHA, LOSS = .02, 30, .05, 8.5                                # LOSS [MW]: typical network loss, spread over the loads
RULES = dict(proposed='both', limits_ignored='none', full_only='full', off_only='off')   # which power limits the bid takes into account


def setup(history, inputs, unit=1):
    """What every run shares: the homes, their usual loads, and the bus-7 price tables with the grid intact and with `unit`
    (index in network.UNITS; 1 = 192 MW at bus 2, None = no outage) missing."""
    c = dict(np.load(history), controllers=Path(inputs) / 'SGIP1b_agent_dict.json', unit=unit)
    q = np.loadtxt(Path(inputs) / 'NonGLDLoad.txt', delimiter=',')[:288]
    c.update(warm=1, outage=outage_window(6, 19), fixed7=q[:, 0], q5=q[:, 1], q9=q[:, 2])
    c['tables'] = {o: price_table(c['q5'], c['q9'], o) for o in (None, unit)}
    return c


def outage_window(start, end):
    """Hours on the second scored day, in seconds since the start of warm-up."""
    return (48 + start) * 3600, (48 + end) * 3600


def in_window(c, seconds):
    a, b = c['outage']
    return (seconds >= a) & (seconds < b)


def scored_window(c):
    return in_window(c, 86400 * c['warm'] + np.arange(576) * 300)


def load(history, inputs, scored, unit=1):
    """Inputs of an emulator run: `warm` days with the grid intact, then 48 scored hours with `unit` missing from 06:00 to 19:00
    of the second one.  `scored` is three days including warm-up."""
    c = setup(history, inputs, unit)
    warm = c['warm']
    c['to'], c['rh'] = read_weather(scored)
    for k in ('gain48', 'other48'):
        c[k] = np.concatenate([c[k][:288 * warm], c[k]])
    return c


def bought(p, qmax, deg, c2, c1):
    """Load that the feeder's bid buys at price p [MW at bus 7]."""
    if deg == 2 and c2 < 0:
        return min(max((1000 * p - c1) / (2 * c2 / 20), 0), 20 * qmax)
    return 20 * qmax if deg == 1 and 1000 * p < c1 else 0.


def clear(table, k, q7, *bid):
    """Bus-7 price where supply meets the load q7 plus the price-responsive load bid by the feeder [MW]."""
    lo, hi = 0., table[k, -1]
    for _ in range(40):
        p = (lo + hi) / 2
        lo, hi = (p, hi) if at(table, k, q7 + bought(p, *bid)) > p else (lo, p)
    return (lo + hi) / 2


def recovery(k, T, M, S0, steps, was, flat_out):
    """Setpoints of step k for thermostats that start early on their own: a home takes its next lower setpoint as soon as, running
    flat out from now on, it would get there only just in time, at most `steps` steps early, and then keeps it.  Also returns who did."""
    S, go = S0[k].copy(), np.zeros(len(T), bool)
    for j in range(1, min(steps, len(S0) - 1 - k) + 1):
        now = (S0[k + j] < S0[k]) & ((T > S0[k + j]) | was) & ~go           # T: air temperature after j - 1 steps flat out
        S, go = np.where(now, S0[k + j], S), go | now
        T, M = flat_out(T, M)
    return S, go


def run(c, rule, shift=0, seed=0, planner=None, early='', report=None, window=288, seen_by_market=None):
    """rule: 'benchmark' = published text (mean and deviation of the last 24 h; the fixed
    ones until 288 prices have cleared), 'fixed_setpoints' = no response, or one of RULES.  report = what the aggregator submits for the
    homes: 'rated' (published: rated power of each unit at its bid price) or 'curve' (demand curve predicted by the thermal
    model); by default 'rated' for the benchmarks and 'curve' for ours.  shift = degF by which every setpoint is lowered.
    early: 'early30' = every drop of the setpoint, and the occupancy, comes 30 min forward and the allowed range moves along;
    'tight30' = the same, but setpoints stay in the range around the original schedule, as for ours; 'auto30' = see recovery().
    window = number of prices behind the mean of 'benchmark'.  seen_by_market = rounds recorded in a co-simulation (cosim.py):
    every round then starts from the recorded house states, feeder load and prices, and the run stops after the last one."""
    own, mode, lead = rule in RULES, early.rstrip('0123456789'), int('0' + early.lstrip('abcdefghijklmnopqrstuvwxyz')) // 5
    curve = own if report is None else report == 'curve'
    d = json.load(open(c['controllers']))
    auc = simple_auction(d['markets']['Market_1'], 'Market_1')
    homes = [hvac(v, k, auc) for k, v in d['controllers'].items()]
    auc.initAuction()
    order = {str(n): i for i, n in enumerate(c['names'])}
    ix = np.array([order[h.houseName] for h in homes])
    U, H, CA, CM, cap, cop, r = (np.asarray(c[k])[ix] for k in ('U', 'H', 'CA', 'CM', 'cap', 'cop', 'r'))
    gain, other, to, rh, tab = c['gain48'][:, ix], c['other48'], c['to'], c['rh'], c['tables']
    band, reach = np.array([h.deadband for h in homes]) / 2, np.array([h.offset_limit for h in homes])
    n, sub, rec = len(other), 300 // STEP, seen_by_market
    hours = np.arange(n) % 288 / 12 if c.get('fractional') else np.arange(n) // 12 % 24
    S0 = np.array([[Planner.setpoint(h, t) for h in homes] for t in hours])
    away = np.array([[h.daylight_start <= t < h.evening_start for h in homes] for t in hours])
    active = c.get('active', slice(None))
    bidders = [homes[i] for i in np.arange(len(homes))[active]]
    ahead = (np.arange(n) + lead * (mode != 'auto')) % n
    S1 = np.minimum(S0, S0[ahead])
    if 'active' in c:
        S1[:, ~active] = S0[:, ~active]
    outage = lambda sec: c['unit'] if in_window(c, sec) else None
    if planner is None:
        planner = PathPlanner if own else Planner
    plan = planner(bidders, c, tab, ALPHA, RULES.get(rule, 'both')) if own or curve else None
    if plan:
        plan.sched, plan.away = S1[:288, active] - shift, (away & away[ahead])[:288, active]
        prepare = plan.update if own else plan.quote
        for h in bidders * own:
            two_sided(h)
    for h, s in zip(homes, S1[0]):
        h.setpoint = h.basepoint = s - shift
    T = S0[0] + np.random.default_rng(seed).uniform(-1, 1, len(homes)) * band        # every rule starts from the same house state
    M, on = T.copy(), np.zeros(len(homes), bool)
    Pm, Tm, run_share, starts, setpoints, bids = (np.zeros((n, len(homes))) for _ in range(6))
    lmps, paid, seen, go, offers = np.full(n, np.nan), np.zeros(n), np.full(n, np.nan), np.zeros(len(homes), bool), np.zeros((n, 5))
    lmp, dts = auc.mean, STEP / 3600
    if rule != 'fixed_setpoints':
        lmps[0] = lmp
    for k in range(len(rec['sec']) if rec else n):
        if k == 288 * c['warm']:
            start = T, M
        for h, s in zip(homes, S1[k]):
            h.basepoint = s - shift
        if k and rule != 'fixed_setpoints':
            auc.set_lmp(lmp)
            auc.clear_market()
            for h in bidders:
                h.inform_bid(auc.clearing_price)
                h.bid_accepted()
            sp = S0[k].copy()
            sp[active] = [h.setpoint for h in bidders]
        else:
            sp = S1[k] - shift
        if shift or early:
            base = S0[k] if mode == 'tight' else S1[k]
            sp = np.clip(sp, base - reach, base + reach)
        setpoints[k], paid[k] = sp, auc.clearing_price if rule != 'fixed_setpoints' else np.nan
        if rule == 'benchmark' and k >= window:
            for h in bidders:
                h.mean, h.std_dev = paid[k - window + 1:k + 1].mean(), paid[k - window + 1:k + 1].std()
        for s in range(sub):
            a = (s + .5) / sub
            o, w = to[k] * (1 - a) + to[k + 1] * a, rh[k] * (1 - a) + rh[k + 1] * a
            before, on = on, np.where(T > sp + band, True, np.where(T < sp - band, False, on))
            starts[k] += on & ~before
            Q = pr.capacity(cap, o)
            Pel = on * Q * pr.electric_per_cooling(cop, o) * r
            T, M = (T + dts / CA * (U * (o - T) + H * (M - T) + gain[k] - on * Q * pr.sensible_fraction(w)), M + dts / CM * H * (T - M))
            Pm[k] += Pel / sub
            run_share[k] += on / sub
            Tm[k] += T / sub
            if s != sub - 2 or k + 1 == n:
                continue
            if mode == 'auto':                                    # all below: 30 s before the next clearing
                def flat_out(T, M):
                    for _ in range(sub):
                        T, M = (T + dts / CA * (U * (o - T) + H * (M - T) + gain[k] - Q * pr.sensible_fraction(w)), M + dts / CM * H * (T - M))
                    return T, M
                S1[k + 1], go = recovery(k + 1, T, M, S0, lead, go, flat_out)
                if plan:                                          # the coming step as decided, the same time tomorrow as usual
                    plan.sched[(k + 1) % 288], plan.away[(k + 1) % 288] = S1[k + 1] - shift, away[k + 1] & ~go
                    plan.sched[k % 288], plan.away[k % 288] = S0[k] - shift, away[k]
            if rule != 'fixed_setpoints':
                sec, feeder = 300 * (k + 1), other[k] + Pel.sum()
                air, kw, cooling = T, Pel, on
                if rec:
                    air, kw, cooling, feeder = rec['air'][k], rec['kw'][k], rec['on'][k], rec['refload'][k]
                for h, t, p, b in zip(homes, air, kw, cooling):
                    h.air_temp, h.hvac_on = float(t), bool(b)
                    if p > 0:
                        h.hvac_kw = float(p)
                auc.set_refload(feeder)
                auc.clear_bids()
                if plan:
                    prepare(sec, to[k], rh[k], lmp, feeder, outage(sec - 30))              # the latest published weather reading
                for h in bidders:
                    auc.collect_bid(h.formulate_bid())
                bids[k, active] = [h.bid_price for h in bidders]
                auc.aggregate_bids()
                bid = plan.offer if curve else (auc.agg_resp_max, auc.agg_deg, auc.agg_c2, auc.agg_c1)
                offers[k] = auc.agg_unresp, *bid
                q7 = c['fixed7'][(k + 1) % 288] + 1000 * SCALE * auc.agg_unresp
                lmps[k + 1] = lmp = clear(tab[outage(sec - 15)], (k + 1) % 288, q7, *bid)
                seen[k + 1] = q7 + bought(lmp, *bid)                                     # load that the market expects
                if rec and k + 1 < len(rec['sec']):
                    lmp = rec['lmp'][k + 1]
    x = dict(P=Pm, T=Tm, S0=S0, away=away, run=run_share, starts=starts, lmp=lmps, paid=paid, seen=seen, feeder=other + Pm.sum(1),
             setpoint=setpoints, bid=bids, offer=offers)
    return dict({k: v[0 if rec else 288 * c['warm']:] for k, v in x.items()}, ix=ix, start=None if rec else start)


def score(c, x, light=.1):
    """Metrics of the 48 scored hours, including generation cost C with line 6-7.
    light = weight of discomfort when nobody is home or the room is too cool.  x may also come from a co-simulation (readout.py),
    with the network loss of every step.  Also returns J, over3 and the bill of every home."""
    if 'active' in c:
        # Household metrics and total discomfort count only participants. The feeder is unchanged.
        active = c['active']
        x = dict(x, ix=x['ix'][active])
        for k in ('T', 'S0', 'away', 'P', 'starts'):
            x[k] = x[k][:, active]
    e, home = x['T'] - x['S0'], ~x['away']
    warm, cold = np.maximum(e, 0) * home, np.maximum(-e, 0) * home
    day, out = np.arange(576) % 288, scored_window(c)
    q5, q7, q9 = c['q5'][day], c['fixed7'][day] + SCALE * x['feeder'], c['q9'][day]
    s = 1 + x.get('loss', LOSS) / (q5 + q7 + q9)
    cost, peak9, full, short = np.zeros(576), np.zeros(576), np.zeros(576, bool), 0
    if c.get('extra_scores'):
        unserved = np.zeros(576, bool)
    for k, o in ((~out, None), (out, c['unit'])):
        p, cost[k], flow, units = solve(q5[k] * s[k], q7[k] * s[k], q9[k] * s[k], o)
        if c.get('extra_scores'):
            unserved[k] = np.isnan(p)
        peak9[k], full[k], short = units[:, -1], flow > 149.5, short + int(np.isnan(p).sum())
    a = (pr.electric_per_cooling(np.asarray(c['cop']), 95.) * (c['U'] + c['H']) / 2)[x['ix']]
    D = 20 * (a * np.where((e > 0) & home, 1., light) * e ** 2).sum() * DT / 1000
    C = cost.sum() * DT / 1000
    fair = np.where(out, at(c['tables'][c['unit']], day, q7), at(c['tables'][None], day, q7))    # price if the market had cleared at the load that came true
    J, severe, bill = warm.sum(0) * DT, np.maximum(e - 3, 0) * home * DT, (x['P'] * x['paid'][:, None]).sum(0) * DT
    gap = x['seen'] - q7                                             # load the market expected minus the load that came
    scores = dict(J=J.mean(), J_day2=warm[288:].sum(0).mean() * DT, over3=severe.sum(0).mean(), over3_day2=severe[288:].sum(0).mean(),
                B=(warm + cold).sum(0).mean() * DT, B_day2=(warm + cold)[288:].sum(0).mean() * DT, C=C, Z=C + ALPHA * D,
                bill=bill.mean(), bill_at_load=(x['P'] * fair[:, None]).sum(0).mean() * DT,
                starts=x['starts'].sum(0).mean() / 2, kWh=x['P'].sum(0).mean() * DT, E9=peak9[out].sum() * DT,
                peak_price=x['lmp'].max(), peak_paid=x['paid'].max(), peak_price_at_load=fair.max(), line_full_h=full.sum() * DT, unserved_steps=short, load7_max=q7.max(),
                market_gap=gap.mean(), market_gap_abs=np.abs(gap).mean())
    if c.get('extra_scores'):
        scores['unserved_indices'] = np.flatnonzero(unserved).tolist()
        second = slice(288, None)
        d2 = 20 * (a * np.where((e > 0) & home, 1., light) * e ** 2)[second].sum() * DT / 1000
        c2 = cost[second].sum() * DT / 1000
        scores.update(C_day2=c2, Z_day2=c2 + ALPHA * d2,
                      bill_day2=(x['P'][second] * x['paid'][second, None]).sum(0).mean() * DT,
                      bill_at_load_day2=(x['P'][second] * fair[second, None]).sum(0).mean() * DT,
                      starts_day2=x['starts'][second].sum(0).mean(), kWh_day2=x['P'][second].sum(0).mean() * DT,
                      E9_day2=peak9[second][out[second]].sum() * DT, line_full_h_day2=full[second].sum() * DT,
                      unserved_steps_day2=unserved[second].sum(), peak_price_day2=x['lmp'][second].max(),
                      peak_paid_day2=x['paid'][second].max(), peak_price_at_load_day2=fair[second].max(),
                      market_gap_day2=gap[second].mean(), market_gap_abs_day2=np.abs(gap[second]).mean(),
                      feeder_ramp95=np.percentile(np.abs(np.diff(SCALE * x['feeder'])), 95),
                      feeder_ramp95_day2=np.percentile(np.abs(np.diff(SCALE * x['feeder'][second])), 95),
                      load7_max_day2=q7[second].max(), ramp95=np.percentile(np.abs(np.diff(q7)), 95),
                      ramp95_day2=np.percentile(np.abs(np.diff(q7[second])), 95))
    return scores, np.stack([J, severe.sum(0), bill])
