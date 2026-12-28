"""Five-minute bids with a twelve-hour forecast. Limits apply to the backward recursion.
Each home receives a demand curve and adjusts its setpoint at the clearing price."""
import json
import numpy as np
import params as pr
from network import at

STEPS, GRID, PASSES, DT = 144, 16, 2, 1 / 12


class Planner:
    steps = STEPS

    def __init__(self, homes, hist, tables, alpha, limits='both', light=.1, scale=.02, log=None):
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
        x = np.clip((M - self.m0) / self.dm, 0, GRID - 1.000001)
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
        W = np.empty((self.steps + 1, GRID, len(self.L)))
        W[self.steps] = self.p[-1] * self.eps[-1]
        grid = self.m0 + self.dm * np.arange(GRID)[:, None]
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

    def forward(self, W):
        """Play the 12 h forward with the market cleared in every step.  Fills self.p; returns who hits full power."""
        M, full = self.M.copy(), np.zeros(len(self.L), bool)
        for k in range(self.steps):
            w = self.interp(W[k + 1], M)
            self.p[k] = self.clearing(k, M, w)
            T, _, f = self.target(k, M, w)
            full |= f
            M = M + self.beta * (T - M)
        return full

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
        self.m0 = self.S.min(0) - self.L - 3
        self.dm = (self.S.max(0) + self.L + 8 - self.m0) / (GRID - 1)
        return n0

    def worth(self, W, p):
        """Value of the cooling stored in each home now.  W is the recursion at the price forecast p."""
        return self.interp(W[1], self.M)

    def update(self, sec, to, rh, lmp, feeder_kw, unit_out):
        """New bids for the coming round.  unit_out = None or 1; the last price lmp only goes to the log."""
        self.observe(sec, to, rh, feeder_kw, unit_out)
        if self.path is None or unit_out != self.unit_out:
            self.path = at(self.tab, self.idx, self.base + self.scale * sum(h.hvac_kw for h in self.homes) / 2)
        else:
            self.path = np.r_[self.path[1:], self.path[-1]]
        self.unit_out = unit_out
        for _ in range(PASSES):
            self.p = self.path.copy()
            W, seen = self.recursion(), self.p.copy()
            full = self.forward(W)
            self.path = self.p
        w = self.worth(W, seen)
        mean = self.finish_bid(w, self.path[0])
        if self.log:
            free = seen[-1] * self.eps[-1]                            # the same recursion at the same prices without the power limits
            for k in range(self.steps - 1, 0, -1):
                free = self.beta * seen[k] * self.eps[k] + (1 - self.beta) * free
            moved = np.abs(self.kappa * (w - free)) / self.up[0] > .05                         # by more than 0.05 degF
            self.log.write(json.dumps([sec, unit_out, round(to, 2), round(rh, 3), round(lmp, 5), round(feeder_kw, 1),
                                       round(float(mean.mean()), 5), round(float(full.mean()), 4), round(float(moved.mean()), 4),
                                       [round(float(x), 4) for x in self.path[::12]]]) + '\n')
        return mean, full

    def finish_bid(self, w, price):
        self.submit(w, price)
        eps0 = self.eps[0]
        mean = self.kappa * w / eps0
        for h, s, m, u, d in zip(self.homes, self.S[0], mean, self.up[0] / eps0, self.dn / eps0):
            h.base, h.mean, h.up, h.dn = float(s), float(m), float(u), float(d)
        return mean

    def quote(self, sec, to, rh, lmp, feeder_kw, unit_out):
        """Published bids left as they are; only the submitted quantity becomes the power the homes will use (for the ablation)."""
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
