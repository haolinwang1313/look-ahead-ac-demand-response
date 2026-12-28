"""Appendix C-C. With the setpoint range, one home can have two plans that both meet all first-order conditions.
Two steps of 1 h and a linear terminal cost.  The schedule drops between them, and full power reaches the edge of the new range only from a cold enough mass.
Compute the cost on a fine grid of room temperatures in step 1. Step 2 uses the setpoint rule.
Run python checks/two_plans_example.py with the default first price of 0.10 or pass 0.095 for the price decrease."""
import sys
import numpy as np

U, H, C, DT = .152, 2.058, 1.505, 1.                       # home with the mean parameters of the test feeder [kW/degF, kW/degF, kWh/degF], step [h]
beta = 1 - np.exp(-DT * H / C)
a, kappa = 1 - beta, H / (U + H)
OUT, GAIN, FULL, L = 110., 1.7, 10., 3.                    # outdoors [degF], gains [kW], largest cooling power [kW], range [degF]
S, M1 = (85., 79.), 85.                                    # schedule, mass temperature at the start [degF]
G, COOL = (.0015, .015), .0015                             # bid slope of a warm room (nobody home in step 1), of a cool room [USD/kWh per degF]
c, END = (float(sys.argv[1]) if len(sys.argv) > 1 else .10, .20), .05      # electricity prices per unit of cooling, marginal value of stored cooling after step 2 [USD/kWh]

limits = lambda M: [(U * OUT + H * M + GAIN - P) / (U + H) for P in (FULL, 0)]          # room temperature at full power and with the unit off
power = lambda M, T: U * (OUT - T) + H * (M - T) + GAIN
ill = lambda e, g: .5 * (U + H) * (g if e > 0 else COOL) * e * e


def target(r, lam):
    x = c[r] - kappa * lam
    return S[r] + np.clip(x / (G[r] if x > 0 else COOL), -L, L)


def second(M):
    """Step 2: room temperature, power, marginal value of stored cooling before the step."""
    s, (full, off) = target(1, END), limits(M)
    T = min(max(s, full), off)
    own = kappa * END + (G[1] if T > S[1] else COOL) * (T - S[1])
    return T, power(M, T), a * END + beta * (c[1] if full <= s <= off else own)


def plan(T1):
    M2 = a * M1 + beta * T1
    T2, P2, lam = second(M2)
    cost = DT * (c[0] * power(M1, T1) + ill(T1 - S[0], G[0]) + c[1] * P2 + ill(T2 - S[1], G[1])) + END * H * DT / beta * (a * M2 + beta * T2)      # V(M) = H DT / beta * lambda * M
    full, off = limits(M1)
    return dict(T1=T1, P1=power(M1, T1), M2=M2, T2=T2, P2=P2, lam2=lam, cost=cost, asked=min(max(target(0, lam), full), off))


full, off = limits(M1)
grid = [plan(T) for T in np.linspace(max(full, S[0] - L), min(off, S[0] + L), 200001)]
cost = np.array([x['cost'] for x in grid])
best = np.flatnonzero((np.r_[np.inf, cost[:-1]] > cost) & (np.r_[cost[1:], np.inf] > cost))
edge = ((U + H) * (S[1] + L) + FULL - U * OUT - GAIN) / H
print(f'kappa {kappa:.3f}  a {a:.3f}  beta {beta:.3f}  c {c}  bid at the edge of the range {kappa * END + G[1] * L:.4f}')
print(f'full power just reaches the edge of the range from {edge:.2f} degF; marginal value of stored cooling just below and above', *(round(second(edge + d)[2], 4) for d in (-1e-6, 1e-6)))
for i in best:
    print('local minimum:', ' '.join(f'{k} {v:.4f}' for k, v in grid[i].items()), f"| kappa * lambda2 {kappa * grid[i]['lam2']:.4f} | the conditions ask for the same temperature: {abs(grid[i]['asked'] - grid[i]['T1']) < 1e-3}")
if len(best) > 1:
    print(f'highest cost between the two {cost[best[0]:best[-1] + 1].max():.4f}')
