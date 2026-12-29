"""One home on a hot evening: the smallest example of the scheme (report only, no market, one plan from noon to midnight).
Home with the mean parameters of the test feeder, flat price, setpoint 85 degF until 18:00 and 79 degF afterwards.
Problem (4) with power limits only (no setpoint range) is solved in three ways:
  proposed        backward pass (12) on a fine grid, limits anticipated
  limits ignored  the same with the price in every step of the backward pass; the power limits hold when the plan is carried out
  direct          problem (4) as a bounded convex program in the powers (L-BFGS-B), independent of the recursion"""
import sys
import numpy as np
from scipy.optimize import minimize

U, H, C, DT, N = .152, 2.058, 1.505, 1 / 12, 144          # kW/degF, kW/degF, kWh/degF, h, steps
OUT, GAIN, FULL = 110., 1.7, 10.                          # degF, kW, kW
C_PRICE = float(sys.argv[1]) if len(sys.argv) > 1 else .01    # price per unit of cooling, USD/kWh
G = .0168                                                 # discomfort coefficient alpha * eps_bar of an occupied, too warm home
beta = 1 - np.exp(-DT * H / C); a, kap = 1 - beta, H / (U + H)
hour = 12 + DT * np.arange(N)
S = np.where(hour < 18 - 1e-9, 85., 79.); home = hour >= 18 - 1e-9
c = np.full(N, C_PRICE); LAST = c[-1]
gw, gc = np.where(home, G, .1 * G), .1 * G                # warm room, cool room
free = lambda M: (U * OUT + H * M + GAIN) / (U + H)
power = lambda M, T: U * (OUT - T) + H * (M - T) + GAIN


def step(k, M, lam):
    x = c[k] - kap * lam
    T = S[k] + x / np.where(x > 0, gw[k], gc)
    lo, hi = free(M) - FULL / (U + H), free(M)
    R = np.minimum(np.maximum(T, lo), hi)
    own = kap * lam + np.where(R > S[k], gw[k], gc) * (R - S[k])
    return R, np.where((T < lo) | (T > hi), own, c[k])


grid = np.linspace(60, 100, 4001)


def back(limits):
    W = np.empty((N + 1, grid.size)); W[N] = LAST
    for k in range(N - 1, -1, -1):
        if not limits:
            W[k] = a * W[k + 1] + beta * c[k]; continue
        w = W[k + 1]
        for _ in range(30):
            T, _ = step(k, grid, w); w = .5 * w + .5 * np.interp(a * grid + beta * T, grid, W[k + 1])
        T, own = step(k, grid, w); W[k] = a * w + beta * own
    return W


def run(W, M=85.):
    out = []
    for k in range(N):
        # value of stored cooling at the mass temperature the step leads to (bisection on the room temperature)
        lo, hi = free(M) - FULL / (U + H), free(M)
        for _ in range(60):
            mid = (lo + hi) / 2
            T, _ = step(k, M, np.interp(a * M + beta * mid, grid, W[k + 1]))
            lo, hi = (mid, hi) if T > mid else (lo, mid)
        T = (lo + hi) / 2
        out.append((T, power(M, T), M)); M = a * M + beta * T
    return np.array(out).T, M


def cost(P, M=85.):
    J, g, Ms, Ts = 0., np.zeros(N), [], []
    for k in range(N):
        T = free(M) - P[k] / (U + H); e = T - S[k]; Ms.append(M); Ts.append(T)
        J += DT * (c[k] * P[k] + .5 * (U + H) * (gw[k] if e > 0 else gc) * e * e); M = a * M + beta * T
    J += H * DT / beta * LAST * M
    v = H * DT / beta * LAST
    for k in range(N - 1, -1, -1):
        e = Ts[k] - S[k]; m = (U + H) * (gw[k] if e > 0 else gc) * e * DT + beta * v
        g[k] = DT * c[k] - m / (U + H); v = a * v + m * kap
    return J, g


def show(name, P, T, M):
    sev = DT * np.maximum(T - S - 3, 0)[home].sum(); tot = DT * np.maximum(T - S, 0)[home].sum()
    at = lambda h: int(round((h - 12) / DT))
    full = P > FULL - 1e-6
    print(f'{name:15s} cost {cost(P)[0]:.5f} | severe {sev:.2f} total {tot:.2f} degF h | room 18:00 {T[at(18)]:.1f} 19:00 {T[at(19)]:.1f} 20:00 {T[at(20)]:.1f} | mass 18:00 {M[at(18)]:.1f} '
          f'| cooling 12-18 {DT*P[:at(18)].sum():.1f} 18-24 {DT*P[at(18):].sum():.1f} kWh | full power after 18:00 {DT*full[home].sum():.2f} h, first full step {hour[full][0] if full.any() else None}')


print(f'kappa {kap:.3f} beta {beta:.4f}; steady cooling at 79 degF {U*(OUT-79)+GAIN:.2f} kW of {FULL}; mass 85 degF at 18:00: room at full power {free(85.)-FULL/(U+H):.2f} degF')
res = {}
for name, lim in (('proposed', True), ('limits ignored', False)):
    (T, P, M), _ = run(back(lim)); res[name] = P; show(name, P, T, M)
s = minimize(cost, res['proposed'] * .9 + .5, jac=True, method='L-BFGS-B', bounds=[(0, FULL)] * N, options=dict(maxiter=20000, maxfun=200000, ftol=1e-15, gtol=1e-10))
M, Ts, Ms = 85., [], []
for k in range(N):
    Ms.append(M); Ts.append(free(M) - s.x[k] / (U + H)); M = a * M + beta * Ts[-1]
show('direct', s.x, np.array(Ts), np.array(Ms)); print(s.message, 'largest power difference to proposed', abs(s.x - res['proposed']).max())
