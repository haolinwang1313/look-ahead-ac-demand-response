"""Look-ahead bids along the planned trajectory of the building mass temperature.

Every five minutes the planner shifts the last plan by one step. The forward pass
clears the market and updates temperatures. The backward pass computes the marginal
value of stored cooling and its slope along that trajectory. The submitted demand
curve accounts for the on-off units and their thermostat deadbands (Li et al., 2016).
"""
import json
import numpy as np
from bidding import DT, Planner, at


class PathPlanner(Planner):
    passes, first = 2, 8                    # first: in the first round and when a unit fails or returns
    sloped, cycles = True, True             # False for the ablations: dw left out; submitted demand curve from the plan, not the on-off units

    def __init__(self, homes, hist, *a, **k):
        super().__init__(homes, hist, *a, **k)
        order = {str(n): i for i, n in enumerate(hist['names'])}
        self.CA = np.asarray(hist['CA'])[[order[h.houseName] for h in homes]]                          # for the on-off units only
        self.w = None

    def target(self, k, M, p):
        """Room temperature of step k at the price p, its attainable temperature, and masks: unit at a power limit, at full power, setpoint at the
        end of its range."""
        S, c, bend = self.S[k], p * self.eps[k], self.beta * self.kappa * self.dw[k + 1]
        x = c - self.kappa * (self.w[k + 1] + self.dw[k + 1] * (M + self.beta * (S - M) - self.X[k + 1]))
        D = x / (np.where(x > 0, self.up[k], self.dn) + bend)
        T = S + np.clip(D, -self.L, self.L)
        free = (self.U * self.To[k] + self.H * M + self.G[k]) / (self.U + self.H)                      # unit off
        cold = free - self.Q[k] / (self.U + self.H)                                                   # unit at full power
        hit = ((T < cold) & (self.limits in ('both', 'full'))) | ((T > free) & (self.limits in ('both', 'off')))
        return T, np.minimum(np.maximum(T, cold), free), hit, T <= cold + 1e-9, np.abs(D) > self.L

    def demand(self, k, M, p):
        """Planned power [kW] of all homes together in step k at each of the prices p."""
        T = self.target(k, M, p[:, None])[1]
        return (np.clip(self.U * (self.To[k] - T) + self.H * (M - T) + self.G[k], 0, self.Q[k]) * self.eps[k]).sum(1)

    def clear(self, k, demand):
        """Price of step k, where the demand curve meets the supply curve."""
        lo, hi = 0., self.tab[self.idx[k], -1]
        for _ in range(3):
            p = np.linspace(lo, hi, 16)
            gap = at(self.tab, self.idx[k], self.base[k] + self.scale * demand(p)) - p
            j = min(max(int((gap > 0).sum()), 1), 15)
            lo, hi = p[j - 1], p[j]
        return lo + (hi - lo) * min(max(gap[j - 1] / (gap[j - 1] - gap[j]), 0), 1)

    def ahead(self):
        """Forward pass: mass temperatures X and prices p; returns who is at full power in some step."""
        X, full = np.empty_like(self.X), np.zeros(len(self.L), bool)
        X[0] = self.M
        for k in range(self.steps):
            self.p[k] = self.clear(k, lambda p: self.demand(k, X[k], p))
            _, T, _, f, _ = self.target(k, X[k], self.p[k])
            full |= f
            X[k + 1] = X[k] + self.beta * (T - X[k])
        return X, full

    def back(self, X):
        """Backward pass along the mass temperatures X and the prices p."""
        w, dw = np.empty_like(self.w), np.zeros_like(self.dw)
        w[self.steps] = self.p[-1] * self.eps[-1]
        self.w, self.dw, self.X, b, a, full = w, dw, X, self.beta, 1 - self.beta, 1 - self.beta + self.beta * self.kappa
        for k in range(self.steps - 1, -1, -1):
            T, real, hit, _, end = self.target(k, X[k], self.p[k])
            T = np.where(hit, real, T)                                                                 # limits not known are not seen here
            ahead = w[k + 1] + dw[k + 1] * (X[k] + b * (T - X[k]) - X[k + 1])
            g = np.where(T > self.S[k], self.up[k], self.dn)
            w[k] = np.where(hit, b * g * (T - self.S[k]) + full * ahead, b * self.p[k] * self.eps[k] + a * ahead)
            bent = np.where(end, 1, g / (g + b * self.kappa * dw[k + 1]))
            dw[k] = self.sloped * np.where(hit, b * self.kappa * g + full ** 2 * dw[k + 1], a ** 2 * dw[k + 1] * bent)

    def initial_price(self):
        return float(np.mean(at(self.tab, self.idx, self.base)))

    def update(self, sec, to, rh, lmp, feeder_kw, unit_out):
        """New bids for the coming round.  unit_out = None or 1; the last price lmp only goes to the log."""
        self.observe(sec, to, rh, feeder_kw, unit_out)
        now = np.array([h.basepoint if self.w is None else h.setpoint for h in self.homes])            # no price has cleared before the first round
        passes = self.first if self.w is None or unit_out != self.unit_out else self.passes
        if self.w is None:
            self.w = np.repeat((self.initial_price() * self.eps.mean(0))[None], self.steps + 1, 0)
            self.dw, self.X = np.zeros_like(self.w), np.zeros_like(self.w)
        else:                                                                                          # the plan of the last round, one step later
            self.w, self.dw, self.X = (np.r_[q[1:], q[-1:]] for q in (self.w, self.dw, self.X))
        self.unit_out, self.p = unit_out, np.zeros(self.steps)
        for _ in range(passes):
            X, full = self.ahead()
            self.back(X)
        self.path = self.p
        mean = self.submit_path(now)
        if self.log:
            self.log.write(json.dumps([sec, unit_out, round(to, 2), round(rh, 3), round(lmp, 5), round(feeder_kw, 1), round(float(mean.mean()), 5),
                                       round(float(full.mean()), 4), [round(float(x), 4) for x in self.p[::12]]]) + '\n')
        return mean, full

    def submit_path(self, now):
        demand = (lambda p: self.running(p, now)) if self.cycles else lambda p: self.demand(0, self.M, p)
        p = self.clear(0, demand)
        h = max(.1 * p, .002)                                                                          # tangent of the demand curve, as in Planner.submit
        E = demand(np.array([p - h, p, p + h]))
        slope = max((E[0] - E[2]) / (2 * h), 50.)
        self.offer = (self.Q[0] * self.eps[0]).sum() / 1000, 2, -5e5 / slope, 1000 * (p + E[1] / slope)
        return self.publish()

    def line(self):
        """The published straight line of every home: price at which it holds the scheduled setpoint, and slopes above and below it."""
        bend = self.beta * self.kappa * self.dw[1]
        mean = self.kappa * (self.w[1] + self.dw[1] * (self.M + self.beta * (self.S[0] - self.M) - self.X[1]))
        return mean / self.eps[0], (self.up[0] + bend) / self.eps[0], (self.dn + bend) / self.eps[0]

    def publish(self):
        mean, up, dn = self.line()
        for h, *z in zip(self.homes, self.S[0], mean, up, dn):
            h.base, h.mean, h.up, h.dn = map(float, z)
        return mean

    def running(self, p, now, sub=20):
        """Mean power [kW] of all units in the coming step at each of the prices p, when every thermostat switches its unit on and off
        around the setpoint that follows from the price.  The home has air and mass here.  The readings are 30 s old when the price takes
        effect; until then the setpoint stays at now."""
        mean, up, dn = self.line()
        q, half, dt = p[:, None] - mean, np.array([h.deadband for h in self.homes]) / 2, DT / sub
        new = self.S[0] + np.clip(q / np.where(q > 0, up, dn), -self.L, self.L)
        T, M, on = (np.repeat(np.asarray(z)[None], len(p), 0) for z in ([h.air_temp for h in self.homes], self.M, [h.hvac_on for h in self.homes]))
        E = np.zeros(len(p))
        for k in range(-round(sub / 10), sub):
            sp = new if k >= 0 else now
            on = np.where(T > sp + half, True, np.where(T < sp - half, False, on))
            T, M = (T + dt / self.CA * (self.U * (self.To[0] - T) + self.H * (M - T) + self.G[0] - on * self.Q[0]), M + dt / self.CM * self.H * (T - M))
            E += (on * self.Q[0] * self.eps[0]).sum(1) * (k >= 0) / sub
        return E
