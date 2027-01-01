"""Check the derivation steps shown in Sections II-C and IV of the paper against direct solutions of problem (4).

An active-set least-squares solver finds the optimal powers. Finite differences of the remaining
cost give the marginal values. Check Lemma 1, Proposition 1, the mass response in Section IV-C,
Proposition 2, Corollary A.2 and the present cooling response at the end of Appendix A-C. Run with python checks/derivation_steps_check.py.
"""
import numpy as np
from scipy.optimize import lsq_linear

rng = np.random.default_rng(20261224)
worst = {}


def note(name, error):
    worst[name] = max(worst.get(name, 0.0), float(np.max(np.abs(error))))


class Home:
    def __init__(self, n):
        self.n = n
        self.U, self.H = rng.uniform(0.2, 1.0), rng.uniform(1.0, 6.0)
        self.dt = 1.0
        self.b = rng.uniform(0.05, 0.5)
        self.a, self.kap = 1 - self.b, self.H / (self.U + self.H)
        self.A = self.a + self.b * self.kap
        self.S = rng.uniform(76, 82, n)
        self.Pbar = rng.uniform(8, 14, n)
        self.heat = rng.uniform(80, 105, n) * self.U + rng.uniform(0, 3, n)      # U*To + G
        self.c = rng.uniform(0.02, 0.6, n)
        self.g = rng.choice([0.02, 0.2], n) * rng.uniform(0.8, 1.2, n)
        self.chi = np.where(rng.random(n) < 0.5, 0.0, rng.uniform(0, 0.3, n)) * (rng.random() < 0.5)   # half of the homes: exogenous prices only
        self.lam_end = rng.uniform(0.05, 0.4)

    def solve(self, M0, first=0, c=None, heat=None):
        """Optimal plan of steps first..n-1 from the mass temperature M0; the terminal cost is linear."""
        c = self.c if c is None else c
        heat = self.heat if heat is None else heat
        U, H, a, b = self.U, self.H, self.a, self.b
        idx = range(first, self.n)
        m = len(idx)
        T0, TP, M, MP = np.zeros(m), np.zeros((m, m)), M0, np.zeros(m)           # T = T0 + TP @ P
        for k, r in enumerate(idx):
            T0[k] = (heat[r] + H * M) / (U + H)
            TP[k] = H * MP / (U + H)
            TP[k, k] -= 1 / (U + H)
            M, MP = a * M + b * T0[k], a * MP + b * TP[k]
        g, S, chi, Pb = self.g[first:], self.S[first:], self.chi[first:], self.Pbar[first:]
        slope_end = H * self.lam_end / b                                          # V'_{t+N} per unit of step length
        w = np.sqrt((U + H) * g)
        K = np.vstack([w[:, None] * TP, np.diag(np.sqrt(chi / (U + H)))])
        rhs = np.concatenate([w * (S - T0), np.zeros(m)])
        lin = c[first:] + slope_end * MP
        y = np.linalg.solve(TP.T * w, lin)                                        # turns the linear term into a square
        sol = lsq_linear(K, rhs - np.concatenate([y, np.zeros(m)]), bounds=(0, Pb), method='bvls', tol=1e-15, max_iter=500)
        P = sol.x
        T = T0 + TP @ P
        grad = TP.T @ ((U + H) * g * (T - S)) + chi * P / (U + H) + lin
        Ms = [M0]
        for k in range(m):
            Ms.append(a * Ms[-1] + b * T[k])
        cost = c[first:] @ P + 0.5 * chi @ P**2 / (U + H) + 0.5 * (U + H) * g @ (T - S)**2 + slope_end * Ms[-1]
        return dict(P=P, T=T, M=np.array(Ms), cost=cost, grad=grad, full=P > Pb - 1e-9, off=P < 1e-9)

    def lam(self, M, r, **kw):
        """Marginal value at the start of step r as the slope of the re-solved remaining cost."""
        if r == self.n:
            return self.lam_end
        h = 1e-3
        return self.b / self.H * (self.solve(M + h, r, **kw)['cost'] - self.solve(M - h, r, **kw)['cost']) / (2 * h)


used = signs = 0
falls = 0
while used < 400:
    n = int(rng.integers(5, 12))
    q = Home(n)
    M1 = rng.uniform(76, 84)
    p = q.solve(M1)
    U, H, a, b, kap, A, g, chi = q.U, q.H, q.a, q.b, q.kap, q.A, q.g, q.chi
    sat = p['full'] | p['off']
    if not sat.any() or sat.all() or np.min(np.abs(p['grad'][sat])) < 5e-3:
        continue
    if np.any(~sat & ((p['P'] < 0.05) | (p['P'] > q.Pbar - 0.05))):
        continue
    used += 1
    mu = np.where(sat, -p['grad'], 0.0)                                            # mu_bar - mu_underline
    assert np.all(mu[p['full']] > 0) and np.all(mu[p['off']] < 0)
    price = q.c + chi * p['P'] / (U + H)
    lam = np.array([q.lam(p['M'][r], r) for r in range(n + 1)])
    note('optimality condition', kap * lam[1:] + g * (p['T'] - q.S) - price - mu)
    note('recursion with multipliers', lam[:-1] - a * lam[1:] - b * (price + mu))
    note('sum over the horizon', lam[0] - sum(b * a**r * (price[r] + mu[r]) for r in range(n)) - a**n * lam[-1])

    # weights and mass response: the first step here is the step t+1 of the paper
    sig, rho, B = np.zeros(n + 1), np.zeros(n), np.zeros(n)
    for r in reversed(range(n)):
        if sat[r]:
            rho[r], sig[r] = A, b * kap * g[r] + A**2 * sig[r + 1]
        else:
            B[r] = g[r] + chi[r] + b * kap * sig[r + 1]
            rho[r] = (a * g[r] + A * chi[r]) / B[r]
            sig[r] = (b * kap * chi[r] * g[r] + (a**2 * g[r] + A**2 * chi[r]) * sig[r + 1]) / B[r]
    dl = np.zeros(n + 1)
    for r in range(n):
        dl[r + 1] = (A**2 * dl[r] / (1 + b * kap * g[r] * dl[r]) if sat[r] else
                     (b * kap + (a**2 * g[r] + A**2 * chi[r]) * dl[r]) / (g[r] + chi[r] * (1 + b * kap * g[r] * dl[r])))
    e, weights = 1e-5, np.zeros(n)
    for s in range(n):
        cu, cd = q.c.copy(), q.c.copy()
        cu[s] += e
        cd[s] -= e
        up, dn = q.solve(M1, c=cu), q.solve(M1, c=cd)
        weights[s] = (q.lam(M1, 0, c=cu) - q.lam(M1, 0, c=cd)) / (2 * e)
        front = np.prod(rho[:s])
        if sat[s]:
            note('weight of a saturated price', weights[s])
            hu, hd = q.heat.copy(), q.heat.copy()
            hu[s] += e * (U + H)
            hd[s] -= e * (U + H)
            note('weight of a temperature offset', (q.lam(M1, 0, heat=hu) - q.lam(M1, 0, heat=hd)) / (2 * e)
                 - b * (g[s] + A * sig[s + 1]) * front)
            continue
        note('weight of a price', weights[s] - b * (g[s] + A * sig[s + 1]) / B[s] * front)
        E = g[s] + chi[s] * (1 + b * kap * g[s] * dl[s]) + (b * kap + (a**2 * g[s] + A**2 * chi[s]) * dl[s]) * sig[s + 1]
        note('E = B(1 + delta sigma)', E - B[s] * (1 + dl[s] * sig[s]))
        dM, dT = (up['M'] - dn['M']) / (2 * e), (up['T'] - dn['T']) / (2 * e)
        note('mass at the start of the step', dM[s] + b * dl[s] * (g[s] + A * sig[s + 1]) / E)
        note('room in the step', dT[s] - (1 + a * A * dl[s] * sig[s + 1]) / E)
        note('mass at the end of the step', dM[s + 1] - b * (1 - a * g[s] * dl[s]) / E)
        if not sat[0] and s > 0:                                                    # step 0 as the present step t
            back = (q.lam(p['M'][1], 1, c=cu) - q.lam(p['M'][1], 1, c=cd)) / (2 * e)
            note('present cooling', (up['P'][0] - dn['P'][0]) / (2 * e) / (U + H) - kap / B[0] * back)
    if not chi[~sat].any():
        signs += 1
        gap = weights[~sat].sum() - sum(b * a**s for s in range(n) if not sat[s])
        assert gap > -1e-6
        falls += any(weights[s] < b * a**s - 1e-6 for s in range(n) if not sat[s])
    dinf = b * kap / ((1 - a**2) * g.min())
    assert np.all(dl < dinf)
    ws = (1 - a**2) / (a * b * kap)
    assert ws > 2 and np.all(a * g * dl[:-1] < g.max() / g.min() / ws)

print('plans:', used, '| plans with exogenous prices only:', signs, '| of these with a weight that falls:', falls)
print('Proposition 2 and Corollary A.2: no violation of the weight sum or the bounds on delta and Theta')
for name, err in worst.items():
    print(f'{name:34s} largest error {err:.1e}')
