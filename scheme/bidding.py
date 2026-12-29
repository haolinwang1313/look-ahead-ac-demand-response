"""Thermostat schedules, shared forecasts and the benchmark demand curve.

PathPlanner supplies the look-ahead bids. Only the independent checks in
theory_check and reference_cost use the recursion on 1,024 mass temperatures.
"""
import numpy as np
import params as pr
from network import at

STEPS, DT = 144, 1 / 12


class Planner:
    def __init__(self, homes, hist, tables, alpha, limits='both', light=.1, scale=.02, log=None, steps=STEPS):
        self.steps = steps
        self.homes, self.table, self.limits, self.scale, self.log = homes, tables, limits, scale, log
        order = {str(n): i for i, n in enumerate(hist['names'])}
        ix = np.array([order[h.houseName] for h in homes])
        for k in ('U', 'H', 'CM', 'cap', 'cop', 'r'):
            setattr(self, k, np.asarray(hist[k])[ix])
        self.gain = np.asarray(hist['gain'])[:, ix]
        self.climate = np.asarray(hist['climate'])
        if tables is not None:
            self.other, self.fixed = np.asarray(hist['other']), np.asarray(hist['fixed7'])
        self.L = np.array([h.offset_limit for h in homes])
        self.ramp = np.array([h.ramp for h in homes])
        self.sched = np.array([[self.setpoint(h, k // 12) for h in homes] for k in range(288)])
        self.kappa = self.H / (self.U + self.H)
        self.beta = 1 - np.exp(-DT * self.H / self.CM)
        # Discomfort is a * (T - S)^2 when the home is occupied and too warm; it is `light` times that when nobody is
        # home (the daytime setback period) or the room is cooler than the schedule.  A = 2 a / (U + H).
        self.A = alpha * pr.electric_per_cooling(self.cop, 95.)
        self.light = light
        self.away = np.array([[h.daylight_start <= k // 12 < h.evening_start for h in homes] for k in range(288)])
        self.M = self.path = self.unit_out = None

    @staticmethod
    def setpoint(h, hour):
        if h.wakeup_start <= hour < h.daylight_start:
            return h.wakeup_set
        if h.daylight_start <= hour < h.evening_start:
            return h.daylight_set
        if h.evening_start <= hour < h.night_start:
            return h.evening_set
        return h.night_set

    def interp(self, W, M):
        x = np.clip((M - self.m0) / self.dm, 0, self.grid - 1.000001)
        j = x.astype(int)
        c = np.arange(len(self.L))
        return W[j, c] * (1 - x + j) + W[j + 1, c] * (x - j)

    def target(self, k, M, w, p=None):
        """Temperature reached in step k, and its shadow price, given the value w of stored cooling."""
        S, p = self.S[k], self.p[k] if p is None else p
        x = p * self.eps[k] - self.kappa * w
        T = S + np.clip(x / np.where(x > 0, self.up[k], self.dn), -self.L, self.L)
        free = (self.U * self.To[k] + self.H * M + self.G[k]) / (self.U + self.H)      # unit off
        full = free - self.Q[k] / (self.U + self.H)                                    # unit flat out
        hit = ((T < full) & (self.limits != 'off')) | ((T > free) & (self.limits != 'full'))    # one-sided versions are for the ablation
        T = np.minimum(np.maximum(T, full), free)
        lam = np.where(hit, self.kappa * w + np.where(T > S, self.up[k], self.dn) * (T - S), p * self.eps[k])
        return T, lam, T <= full + 1e-9

    def recursion(self):
        W = np.empty((self.steps + 1, self.grid, len(self.L)))
        W[self.steps] = self.p[-1] * self.eps[-1]
        grid = self.m0 + self.dm * np.arange(self.grid)[:, None]
        for k in range(self.steps - 1, -1, -1):
            if self.limits == 'none':
                W[k] = self.beta * self.p[k] * self.eps[k] + (1 - self.beta) * W[k + 1]
                continue
            T, _, _ = self.target(k, grid, W[k + 1])
            w = self.interp(W[k + 1], grid + self.beta * (T - grid))
            T, lam, _ = self.target(k, grid, w)
            W[k] = self.beta * lam + (1 - self.beta) * w
        return W

    def power(self, k, M, w, p):
        """Demand curve of all homes together: planned power [kW] in step k at each of the prices p."""
        T, _, _ = self.target(k, M, w, p[:, None])
        return (np.clip(self.U * (self.To[k] - T) + self.H * (M - T) + self.G[k], 0, self.Q[k]) * self.eps[k]).sum(1)

    def clearing(self, k, M, w):
        """Price of step k, where the demand curve meets the supply curve."""
        lo, hi = 0., self.tab[self.idx[k], -1]
        for _ in range(3):
            p = np.linspace(lo, hi, 16)
            gap = at(self.tab, self.idx[k], self.base[k] + self.scale * self.power(k, M, w, p)) - p       # falls as the price rises
            j = min(max(int((gap > 0).sum()), 1), 15)
            lo, hi = p[j - 1], p[j]
        return lo + (hi - lo) * min(max(gap[j - 1] / (gap[j - 1] - gap[j]), 0), 1)

    def submit(self, w, p):
        """The published interface takes a straight demand curve: the tangent of ours at the expected price p."""
        h = max(.1 * p, .002)
        P = self.power(0, self.M, w, np.array([p - h, p, p + h]))
        slope = max((P[0] - P[2]) / (2 * h), 50.)                   # kW per USD/kWh; the floor only keeps the OPF well scaled
        self.offer = (self.Q[0] * self.eps[0]).sum() / 1000, 2, -5e5 / slope, 1000 * (p + P[1] / slope)    # RESPONSIVE_MAX_MW, DEG, C2, C1

    def outdoor(self, n0, to):
        """Outdoor temperature of the 12 h from step n0: the usual daily shape through the latest reading, taken one step before n0
        (climate holds the middle of each step)."""
        return self.climate[self.idx] + to - (self.climate[(n0 - 2) % 288] + self.climate[(n0 - 1) % 288]) / 2

    def observe(self, sec, to, rh, feeder_kw, unit_out):
        """Forecast for the 12 h after `sec`, the clearing time of the coming round, from the latest readings."""
        n0 = self.thermal(sec, to, rh)
        last = (n0 - 1) % 288
        extra = feeder_kw - sum(h.hvac_kw for h in self.homes if h.hvac_on) - self.other[last]      # other load above its usual level
        self.tab, self.base = self.table[unit_out], self.fixed[self.idx % 288] + self.scale * (self.other[self.idx % 288] + extra)

    def thermal(self, sec, to, rh):
        n0 = int(round(sec / 300))
        self.idx = idx = (n0 + np.arange(self.steps)) % 288
        air = np.array([h.air_temp for h in self.homes])
        self.M = air.copy() if self.M is None else self.M + self.beta * (air - self.M)
        self.To = self.outdoor(n0, to)[:, None]
        self.S, self.G = self.sched[idx], self.gain[idx]
        self.up, self.dn = np.where(self.away[idx], self.light, 1.) * self.A, self.light * self.A
        self.eps = pr.electric_per_cooling(self.cop, self.To) * self.r / pr.sensible_fraction(rh)
        self.Q = pr.capacity(self.cap, self.To) * pr.sensible_fraction(rh)
        return n0

    def grid_range(self):
        self.m0 = self.S.min(0) - self.L - 3
        self.dm = (self.S.max(0) + self.L + 8 - self.m0) / (self.grid - 1)

    def quote(self, sec, to, rh, lmp, feeder_kw, unit_out):
        """Submit the planned mean power for the benchmark demand curve."""
        self.observe(sec, to, rh, feeder_kw, unit_out)
        self.dn = np.array([h.ramp * h.std_dev / h.Trange for h in self.homes]) * self.eps[0]
        self.up = self.dn[None]
        w = np.array([h.mean for h in self.homes]) * self.eps[0] / self.kappa
        self.submit(w, self.clearing(0, self.M, w))


def two_sided(h):
    """Give one home the proposed bid: the published straight line, with its own slope above and below the schedule."""
    def formulate_bid():
        d = h.air_temp - h.base
        h.bid_price = min(max(h.mean + d * (h.up if d > 0 else h.dn), 0.), h.price_cap)
        return [h.bid_price, h.hvac_kw, h.hvac_on]

    def bid_accepted():
        x = h.cleared_price - h.mean
        h.setpoint = h.base + min(max(x / (h.up if x > 0 else h.dn), -h.offset_limit), h.offset_limit)
        return True

    h.formulate_bid, h.bid_accepted = formulate_bid, bid_accepted
