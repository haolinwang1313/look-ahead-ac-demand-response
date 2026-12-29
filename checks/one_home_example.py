"""One home on a hot evening: the smallest example of the scheme (report only, no market, one plan from noon to midnight).
Home with the mean parameters of the test feeder, flat price, setpoint 85 degF until 18:00 and 79 degF afterwards.
Problem (4) with power limits only (no setpoint range) is solved in three ways:
  proposed        forward and backward passes along the planned mass temperatures, limits anticipated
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


def step(k, M, w, dw, X, limits=True):
    """Room temperature of step k from the marginal value w of stored cooling and its curvature dw along the planned mass temperatures X, as in path.py."""
    x = c[k] - kap * (w[k + 1] + dw[k + 1] * (M + beta * (S[k] - M) - X[k + 1]))
    T = S[k] + x / (np.where(x > 0, gw[k], gc) + beta * kap * dw[k + 1])
    lo, hi = free(M) - FULL / (U + H), free(M)
    return min(max(T, lo), hi), limits and not lo <= T <= hi, T


def plan(limits, passes=8, M=85.):
    w, dw, X = np.full(N + 1, LAST), np.zeros(N + 1), np.full(N + 1, M)
    for n in range(passes + 1):
        Y, T = np.full(N + 1, M), np.empty(N)
        for k in range(N):                                                      # forward pass: the power limits always hold
            T[k], _, _ = step(k, Y[k], w, dw, X); Y[k + 1] = a * Y[k] + beta * T[k]
        X = Y
        if n == passes:
            return T, power(X[:-1], T), X[:-1]
        w, dw = np.full(N + 1, LAST), np.zeros(N + 1)
        for k in range(N - 1, -1, -1):                                          # backward pass along X
            real, hit, wish = step(k, X[k], w, dw, X, limits)
            t = real if hit else wish
            ahead, g = w[k + 1] + dw[k + 1] * (a * X[k] + beta * t - X[k + 1]), gw[k] if t > S[k] else gc
            w[k] = beta * g * (t - S[k]) + (a + beta * kap) * ahead if hit else beta * c[k] + a * ahead
            dw[k] = beta * kap * g + (a + beta * kap) ** 2 * dw[k + 1] if hit else a * a * dw[k + 1] * g / (g + beta * kap * dw[k + 1])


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
    T, P, M = plan(lim); res[name] = P; show(name, P, T, M)
s = minimize(cost, res['proposed'] * .9 + .5, jac=True, method='L-BFGS-B', bounds=[(0, FULL)] * N, options=dict(maxiter=20000, maxfun=200000, ftol=1e-15, gtol=1e-10))
M, Ts, Ms = 85., [], []
for k in range(N):
    Ms.append(M); Ts.append(free(M) - s.x[k] / (U + H)); M = a * M + beta * Ts[-1]
show('direct', s.x, np.array(Ts), np.array(Ms)); print(s.message, 'largest power difference to proposed', abs(s.x - res['proposed']).max())
