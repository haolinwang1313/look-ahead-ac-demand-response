"""Check Proposition 2 and Corollary A.1 on the sum of the price weights.
Proposition 2 holds the terminal marginal value fixed. Appendix A-C also lets it move with the prices.

One home, steps t+1..t+n, mass state only. Prices c_r + chi_r P_r/(U+H), chi_r in [0, inf]; chi = inf is a saturated step (P fixed).
The weights are taken from the whole problem solved as one linear system (no recursion), and compared with
  Omega_r = [(a g + A chi) Omega_{r+1} + beta (g + A sigma_{r+1})] / (g + chi + beta kappa sigma_{r+1}),   limited: A Omega_{r+1}
Check the recursion and kappa Omega <= A. In Corollary A.1, (a) raising one supply slope cannot lower
the sum of the other weights, (b) compares total and partial sums with those without limits, and
(c) bounds the share regained when the terminal marginal value moves with the prices.
Use the unrounded means of U, H and C for the example in Appendix A-C."""
from pathlib import Path
import numpy as np
rng = np.random.default_rng(20261223)

def weights(a, kap, g, chi, end):
    """d lambda_{t+1} / d c_s for every step s and for the terminal marginal value, from the first-order conditions as one linear system.
    Unknowns are room temperature T, marginal value lam and mass temperature M. Scale U + H to 1."""
    n, b = len(g), 1 - a
    lim = np.isinf(chi); x = np.where(lim, 0, chi)
    # variables: T_0..T_{n-1}, lam_0..lam_n, M_0..M_n
    iT, iL, iM = np.arange(n), n + np.arange(n + 1), 2 * n + 1 + np.arange(n + 1)
    K = np.zeros((3 * n + 2, 3 * n + 2)); R = np.zeros((3 * n + 2, n + 1)); q = 0
    K[q, iM[0]] = 1; q += 1                                                     # M given
    for r in range(n):
        K[q, iM[r + 1]] = 1; K[q, iM[r]] = -a; K[q, iT[r]] = -b; q += 1         # mass
        # power p = kap M - T + known; price paid = c + x p
        if lim[r]:
            K[q, iT[r]] = 1; K[q, iM[r]] = -kap; q += 1                         # p fixed
            K[q, iL[r]] = 1; K[q, iL[r + 1]] = -(a + b * kap); K[q, iT[r]] = -b * g[r]; q += 1   # lam = A lam+ + beta g (T - S)
        else:
            K[q, iT[r]] = g[r] + x[r]; K[q, iL[r + 1]] = kap; K[q, iM[r]] = -x[r] * kap; R[q, r] = 1; q += 1   # g T = c + x p - kap lam+
            K[q, iL[r]] = 1; K[q, iL[r + 1]] = -a; K[q, iM[r]] = -b * x[r] * kap; K[q, iT[r]] = b * x[r]; R[q, r] = b; q += 1   # lam = a lam+ + beta price
    K[q, iL[n]] = 1; R[q, n] = end; q += 1
    return np.linalg.solve(K, R)[iL[0]]

def omega(a, kap, g, chi, end):
    b, A, s, O = 1 - a, a + (1 - a) * kap, 0., end; top = kap * end
    for gr, x in zip(g[::-1], chi[::-1]):
        if np.isinf(x): O, s = A * O, b * kap * gr + A * A * s
        else:
            D = gr + x + b * kap * s
            O, s = ((a * gr + A * x) * O + b * (gr + A * s)) / D, (b * kap * x * gr + (a * a * gr + A * A * x) * s) / D
        top = max(top, kap * O)
    return O, top

N = 40000; bad = dict(recursion=0., bound=0, one=0, all=0, first=0, share=0); fell = weaker = 0; least = np.inf; n3 = n4 = n5 = 0; near = np.inf
for _ in range(N):
    n = rng.integers(2, 13); a = rng.uniform(.02, .999); kap = rng.uniform(.02, .999); end = rng.choice([0., 1.])
    g = 10 ** rng.uniform(-2, 0, n); kind = rng.random(n)
    chi = np.where(kind < .35, np.inf, np.where(kind < .7, 0, 10 ** rng.uniform(-3, 1, n)))
    w = weights(a, kap, g, chi, end); O, top = omega(a, kap, g, chi, end); A = a + (1 - a) * kap
    bad['recursion'] = max(bad['recursion'], abs(w.sum() - O)); bad['bound'] += top > A + 1e-12
    r0 = rng.integers(n)
    if not np.isinf(chi[r0]):
        c2 = chi.copy(); c2[r0] = np.inf if rng.random() < .6 else chi[r0] + 10 ** rng.uniform(-3, 1); w2 = weights(a, kap, g, c2, end)
        rest = np.arange(n + 1) != r0; d = w2[rest] - w[rest]; n3 += 1
        bad['one'] += d.sum() < -1e-12 * w.max(); fell += (d < -1e-9 * w.max()).any(); least = min(least, d.sum() / w[rest].sum() if w[rest].sum() > 1e-9 else np.inf)
    ex = np.where(np.isinf(chi), np.inf, 0.)
    if np.isinf(ex).any():
        w1, w0 = weights(a, kap, g, ex, end), weights(a, kap, g, np.zeros(n), end); f = np.r_[~np.isinf(ex), True]
        n4 += 1; bad['all'] += w1[f].sum() < w0[f].sum() - 1e-12; weaker += w1.sum() > w0.sum() if end else 0; m = np.isinf(ex).sum(); n5 += end
        bad['first'] += (np.cumsum((w1 - w0)[:-1] * f[:-1]) < -1e-12).any()
        if end:
            share, low = (w1[f].sum() - w0[f].sum()) / (1 - w0[f].sum()), (A ** m - a ** m) / (1 - a ** m); bad['share'] += share < low - 1e-9; near = min(near, share - low)
print(f'{N} random homes: recursion differs by at most {bad["recursion"]:.1e}; bound broken {bad["bound"]} times')
print(f'Corollary A.1(a), {n3} slope increases: sum of other weights fell {bad["one"]} times (smallest relative change {least:.1e}), at least one weight fell in {100 * fell / n3:.1f} %')
print(f'Corollary A.1(b), {n4} plans: total below the no-limit sum {bad["all"]} times, partial sum below it {bad["first"]} times')
print(f'Corollary A.1(c), {n5:.0f} plans: share regained below its bound {bad["share"]} times (closest {near:.1e}), above 1 in {100 * weaker / n5:.1f} %')
with np.load(Path(__file__).resolve().parents[1] / 'inputs/history.npz') as homes:
    U, H, C = (homes[key].mean() for key in ('U', 'H', 'CM'))
a = np.exp(-H / (12 * C))
A = a + (1 - a) * H / (U + H)
print('Appendix A-C, mean home, lower bound on the share regained:',
      ', '.join(f'{5 * m} min {(A ** m - a ** m) / (1 - a ** m):.2%}' for m in (6, 12, 36, 60)))
