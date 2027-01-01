"""Check Sections II-C and IV and Appendix A against the planning problem solved directly.
The paper uses zero terminal curvature. The tests also use fixed positive curvature to check Proposition 3.

Per unit of (U + H) * step:  J = sum[ c_r p_r + chi_r p_r^2 / 2 + g_r (T_r - S)^2 / 2 ] + end,   p_r = n_r - T_r + kap * M_r,   M_{r+1} = a M_r + bet T_r,
S = 0, n_r = temperature that the room would reach above the schedule without cooling and with the mass at the schedule.  chi_r in [0, inf]:
0 = price taker, inf = power given (at a limit).  lam_r = (bet / kap) dJ*/dM_r = marginal value of stored cooling, sig_r = dlam_r / dM_r.
  rho_r     = (a g_r + A chi_r) / (g_r + chi_r + bet kap sig_{r+1})
  sig_r     = [bet kap chi_r g_r + (a^2 g_r + A^2 chi_r) sig_{r+1}] / (g_r + chi_r + bet kap sig_{r+1})
  dlt_{r+1} = [bet kap + (a^2 g_r + A^2 chi_r) dlt_r] / [g_r + chi_r (1 + bet kap g_r dlt_r)],   dlt = 0 at the first step,   Theta_r = a g_r dlt_r
  weight of c_s in lam at the first step:  bet (g_s + A sig_{s+1}) / (g_s + chi_s + bet kap sig_{s+1}) * prod rho;   of n_s: chi_s times that;   s limited: bet (g_s + A sig_{s+1}) prod rho
The outputs cover the weights, sign condition, mass response, uniform bound, present cooling,
one full-power period, identities in the proof of Proposition 3 and the bid level from Section II-C."""
import sys
import numpy as np

rng, INF = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 3), np.inf


def direct(a, kap, g, chi, sigN, lamN=0., c=None, need=None, m0=0.):
    """Exact first derivatives of the plan with respect to (M_0, c, n), by eliminating T; and the plan itself at the given numbers."""
    n, bet = len(g), 1 - a
    N = 1 + 3 * n
    e = np.eye(N)                                                               # M_0, T (n), c (n), need (n)
    M, T, p, mass_states = e[0], [], [], [e[0]]
    for r in range(n):
        t = kap * M + e[1 + 2 * n + r] if np.isinf(chi[r]) else e[1 + r]        # power given (its value is part of n)
        T.append(t)
        p.append(e[1 + 2 * n + r] - t + kap * M)
        M = a * M + bet * t
        mass_states.append(M)
    Q = sigN * kap / bet * np.outer(M, M)
    for r in range(n):
        Q += g[r] * np.outer(T[r], T[r])
        if not np.isinf(chi[r]):
            Q += chi[r] * np.outer(p[r], p[r]) + np.outer(e[1 + n + r], p[r]) + np.outer(p[r], e[1 + n + r])
    lin = lamN * kap / bet * M
    f, o = [1 + r for r in range(n) if not np.isinf(chi[r])], [0] + list(range(1 + n, N))
    X = -np.linalg.solve(Q[np.ix_(f, f)], Q[np.ix_(f, o)]) if f else np.zeros((0, len(o)))
    full = np.zeros((N, len(o)))
    full[o, range(len(o))] = 1
    full[f] = X
    H = full.T @ Q @ full * bet / kap                                           # second derivatives of J*, in units of lam
    out = [H[0, 0], H[0, 1:1 + n], H[0, 1 + n:], np.array(mass_states) @ full, np.array(p) @ full]
    if c is not None:
        x = np.r_[m0, c, need]
        shift = np.zeros(N)
        if f:
            shift[f] = -np.linalg.solve(Q[np.ix_(f, f)], lin[f])
        z = full @ x + shift
        out.append((bet / kap * (Q @ z + lin)[0], np.array(T) @ z, np.array(mass_states) @ z))
    return out


def printed(a, kap, g, chi, sigN, first=0.):
    n, bet = len(g), 1 - a
    A = a + bet * kap
    sig, rho, own, dlt = np.zeros(n + 1), np.zeros(n), np.zeros(n), np.zeros(n + 1)
    sig[n], dlt[0] = sigN, first
    for r in range(n - 1, -1, -1):
        s1 = sig[r + 1]
        if np.isinf(chi[r]):
            rho[r], sig[r], own[r] = A, bet * kap * g[r] + A * A * s1, bet * (g[r] + A * s1)
        else:
            D = g[r] + chi[r] + bet * kap * s1
            rho[r], sig[r], own[r] = (a * g[r] + A * chi[r]) / D, (bet * kap * chi[r] * g[r] + (a * a * g[r] + A * A * chi[r]) * s1) / D, bet * (g[r] + A * s1) / D
    for r in range(n):
        q = 1 + bet * kap * g[r] * dlt[r]
        dlt[r + 1] = A * A * dlt[r] / q if np.isinf(chi[r]) else (bet * kap + (a * a * g[r] + A * A * chi[r]) * dlt[r]) / (g[r] + chi[r] * q)
    return sig, rho, own * np.r_[1., np.cumprod(rho)[:-1]], dlt, a * g * dlt[:-1]


def draw(n, spread=2.):
    a, kap = rng.uniform(.4, .98), rng.uniform(.2, .98)
    chi = rng.choice([0., INF, -1.], n, p=[.45, .3, .25])
    chi = np.where(chi < 0, 10 ** rng.uniform(-2, 2, n), chi)
    return a, kap, 10 ** rng.uniform(-spread / 2, spread / 2, n), chi, rng.choice([0., 10 ** rng.uniform(-1, 1)])


err, wrong, changes, tight = np.zeros(8), np.zeros(2, int), np.zeros(2, int), np.inf
for _ in range(20000):
    n = rng.integers(2, 14)
    a, kap, g, chi, sigN = draw(n)
    bet, A = 1 - a, a + (1 - a) * kap
    sig, rho, w, dlt, th = printed(a, kap, g, chi, sigN)
    c, need, m0, lamN = rng.normal(size=n), rng.normal(size=n), rng.normal(), rng.normal()
    s0, wc, wn, mass_states, power, (lam0, T, M) = direct(a, kap, g, chi, sigN, lamN, c, need, m0)
    lim = np.isinf(chi)
    err[0] = max(err[0], abs(s0 - sig[0]) / max(sig[0], 1e-3), np.abs(np.where(lim, 0, wc - w)).max() / w.max(), np.abs(np.where(lim, wn - w, wn - np.where(lim, 0, chi) * w)).max() / max(np.abs(wn).max(), 1e-300))
    r0 = rng.integers(n)                                                        # 2: chi of one step raised to any larger value, or to a limit
    if not lim[r0]:
        more = chi.copy()
        more[r0] = INF if rng.random() < .5 else chi[r0] + 10 ** rng.uniform(-2, 3)
        w2 = printed(a, kap, g, more, sigN)[2]
        s = np.arange(n) != r0
        d, up = (w2 - w)[s], 1 - th[np.minimum(r0, np.arange(n))][s]
        ok = (np.abs(d) > 1e-11 * w.max()) & (np.abs(up) > 1e-9)
        wrong[0] += (np.sign(d) != np.sign(up))[ok].sum()
        changes[0] += ok.sum()
    j = rng.integers(n)                                                         # 3: the mass after step j when its price rises
    if not lim[j]:
        s1 = sig[j + 1]
        E = g[j] + bet * kap * s1 + a * a * g[j] * dlt[j] * s1 + chi[j] * (1 + bet * kap * g[j] * dlt[j] + A * A * dlt[j] * s1)
        err[2] = max(err[2], abs(mass_states[j + 1, 1 + j] - bet * (1 - th[j]) / E) * E, abs(mass_states[j, 1 + j] + bet * dlt[j] * (g[j] + A * s1) / E) * E)
    lo = g.min()                                                                # 4: slopes within the bound
    om = (1 - a * a) / (a * bet * kap)
    err[3] = max(err[3], printed(a, kap, lo * (1 + (om - 1) * rng.random(n)), chi, 0.)[4].max())
    # 5: the present step cleared on a sloping supply curve: change of its power for a unit rise of a later price
    gt, xt = 10 ** rng.uniform(-1, 1), rng.choice([0., 10 ** rng.uniform(-2, 2)])
    G, X = np.r_[gt, g], np.r_[xt, chi]
    first = direct(a, kap, G, X, sigN)[4][0, 2:2 + n]                           # dp_t / dc_s
    want = np.where(lim, 0, kap * w / (gt + xt + bet * kap * sig[0]))
    err[4] = max(err[4], np.abs(first - want).max() / np.abs(want).max() if want.any() else 0)
    if not lim[r0]:
        w5 = np.where(np.isinf(more), 0, kap * w2 / (gt + xt + bet * kap * printed(a, kap, g, more, sigN)[0][0]))
        th5 = printed(a, kap, g, chi, sigN, first=bet * kap / (gt + xt))[4]
        s = (np.arange(n) != r0) & ~np.isinf(more)
        d, up = (w5 - want)[s], 1 - th5[np.minimum(r0, np.arange(n))][s]
        ok = (np.abs(d) > 1e-11 * np.abs(want).max()) & (np.abs(up) > 1e-9)
        wrong[1] += (np.sign(d) != np.sign(up))[ok].sum()
        changes[1] += ok.sum()
    # 7: the identities used in the proof
    for r in range(n):
        s1, x, gg, dd = sig[r + 1], chi[r], g[r], dlt[r]
        if not np.isinf(x):
            left, right = rho[r] / (1 + dd * sig[r]), (a * gg + A * x) / ((gg + x * (1 + bet * kap * gg * dd)) * (1 + dlt[r + 1] * s1))
            err[6] = max(err[6], abs(left / right - 1))
            N0, N1 = gg + bet * kap * s1 + a * a * gg * dd * s1, 1 + bet * kap * gg * dd + A * A * dd * s1
            err[6] = max(err[6], abs((A * N0 - a * gg * N1) - bet * kap * (1 - a * gg * dd) * (gg + A * s1)) / (A * N0 + a * gg * N1))
            D = gg + x + bet * kap * s1
            up, side = ((bet * kap * gg + A * A * s1) * D - (bet * kap * x * gg + (a * a * gg + A * A * x) * s1)) / D ** 2, bet * kap * (gg + A * s1) ** 2 / D ** 2
            err[6] = max(err[6], abs(up - side) / side)
            k0, k1 = gg + x * (1 + bet * kap * gg * dd), bet * kap + dd * (a * a * gg + A * A * x)
            err[6] = max(err[6], abs((A * k0 - gg * k1) - (1 - a * gg * dd) * (a * gg + A * x)) / (A * k0 + gg * k1))
    # 8: level of the bid
    only = np.where(lim, INF, 0.)
    lam0, T, M = direct(a, kap, g, only, 0., lamN, c, need, m0)[5]
    lam, steps = np.r_[np.zeros(n), lamN], range(n - 1, -1, -1)
    worth = np.zeros(n)
    for r in steps:
        worth[r] = kap * lam[r + 1] + g[r] * T[r]
        lam[r] = a * lam[r + 1] + bet * (worth[r] if lim[r] else c[r])
    plain = sum(bet * a ** r * c[r] for r in range(n)) + a ** n * lamN
    err[7] = max(err[7], abs(lam0 - lam[0]), abs(kap * (lam0 - plain) - kap * bet * sum(a ** r * (worth[r] - c[r]) for r in np.flatnonzero(lim))))
for _ in range(4000):                                                           # 6: m free steps (slope 1), n at full power (slope om), free after
    a, kap, m, n, om, tail = rng.uniform(.5, .98), rng.uniform(.3, .98), rng.integers(0, 30), rng.integers(1, 30), 10 ** rng.uniform(0, 1.5), rng.integers(1, 6)
    bet, A = 1 - a, a + (1 - a) * kap
    g, chi = np.r_[np.ones(m), np.full(n, om), np.ones(tail)], np.r_[np.zeros(m), np.full(n, INF), np.zeros(tail)]
    K = kap ** 2 * om * bet ** 2 * (1 - a ** (2 * m)) / ((1 - a * a) * (1 - A * A))
    R = printed(a, kap, g, chi, 0.)[2][-1] / printed(a, kap, g, np.zeros(len(g)), 0.)[2][-1]
    err[5] = max(err[5], abs((A / a) ** n / (1 + K * (1 - A ** (2 * n))) / R - 1))
    over = 1.0001 * (1 - a * a) / (a * bet * kap)                               # just beyond the bound: long free time, then one step that hurts more
    tight = min(tight, printed(a, kap, np.r_[np.ones(2000), over], np.zeros(2001), 0.)[4][-1])
print(f'Proposition 1: weights and curvature {err[0]:.1e}')
print(f'Proposition 3: {changes[0]} changes, {wrong[0]} wrong, mass response {err[2]:.1e}, proof identities {err[6]:.1e}')
print(f'Corollary A.2: largest Theta within the bound {err[3]:.4f}, just beyond it at least {tight:.5f}')
print(f'Appendix A-C: present cooling response {err[4]:.1e}, {changes[1]} changes, {wrong[1]} wrong')
print(f'Proposition A.1: one full-power period {err[5]:.1e}')
print(f'Section II-C: bid level {err[7]:.1e}')
