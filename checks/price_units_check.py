"""Check the unit conversion, Propositions 1 and 3 and Corollary A.2 in price units.
Divide costs by the step length Delta before taking derivatives. S and d below denote
the curvature and mass response before conversion. The cooling price is p here.

  lam = beta V' / H          marginal value of stored cooling                             sig = beta S / H          its change per degF of the mass
  g   = phi'' / (U + H)      discomfort coefficient                                      dlt = H d / beta          pre-cooling per unit of value
  q   = (P0 - Pbar)/(U + H)  temperature offset at full power, in degF

  free     lam_r = a lam_{r+1} + beta p_r                        limited  lam_r = A lam_{r+1} + beta g_r (kappa m_r + q_r)
  rho      a / (1 + beta kappa sig/g)                                     A
  sig_r    a rho sig                                                      beta kappa g + A^2 sig
  weight   beta (1 + sig_s/(a g_s)) prod rho  of the price                beta (g_s + A sig_{s+1}) prod rho  of the shortage q_s
  dlt      beta kappa/g + a^2 dlt                                         A^2 dlt/(1 + beta kappa g dlt)
  Theta    a g dlt
"""
import numpy as np

rng, worst, signs, pairs = np.random.default_rng(7), np.zeros(5), 0, 0


def old(U, H, beta, h, lim, ST):
    """Weights before converting the derivatives of cost to price units."""
    a, kap, n = 1 - beta, H / (U + H), len(h)
    A, S, rho, d = a + beta * kap, np.empty(n + 1), np.empty(n), np.zeros(n + 1)
    S[n] = ST
    for r in range(n - 1, -1, -1):
        den = 1 + beta ** 2 * S[r + 1] / h[r]
        rho[r], S[r] = (A, kap ** 2 * h[r] + A ** 2 * S[r + 1]) if lim[r] else (a / den, a ** 2 * S[r + 1] / den)
    for r in range(n):
        d[r + 1] = A ** 2 * d[r] / (1 + kap ** 2 * h[r] * d[r]) if lim[r] else beta ** 2 / h[r] + a ** 2 * d[r]
    own = np.where(lim, (kap * h + A * beta * S[1:]) / (U + H), H * (1 + beta * S[:-1] / (a * kap * h)))
    return own * np.r_[1, np.cumprod(rho)[:-1]], a * kap * h * d[:-1] / beta


def new(beta, kap, g, lim, sigT):
    a, n = 1 - beta, len(g)
    A, sig, rho, dlt = a + beta * kap, np.empty(n + 1), np.empty(n), np.zeros(n + 1)
    sig[n] = sigT
    for r in range(n - 1, -1, -1):
        rho[r] = A if lim[r] else a / (1 + beta * kap * sig[r + 1] / g[r])
        sig[r] = beta * kap * g[r] + A ** 2 * sig[r + 1] if lim[r] else a * rho[r] * sig[r + 1]
    for r in range(n):
        dlt[r + 1] = A ** 2 * dlt[r] / (1 + beta * kap * g[r] * dlt[r]) if lim[r] else beta * kap / g[r] + a ** 2 * dlt[r]
    own = beta * np.where(lim, g + A * sig[1:], 1 + sig[:-1] / (a * g))
    return own * np.r_[1, np.cumprod(rho)[:-1]], a * g * dlt[:-1]


def solve(beta, kap, g, lim, p, q, lamT, sigT, m0):
    """lam_0 of the first-order conditions with the step kinds given: one linear system in y, m, lam."""
    a, n = 1 - beta, len(g)
    M, b = np.zeros((3 * n + 2, 3 * n + 2)), np.zeros(3 * n + 2)                # y_0.., m_0..m_n, lam_0..lam_n
    y, m, l = (lambda r: r), (lambda r: n + r), (lambda r: 2 * n + 1 + r)
    M[0, m(0)], b[0] = 1, m0
    M[1, l(n)], M[1, m(n)], b[1] = 1, -sigT, lamT
    for r in range(n):
        M[2 + 3 * r, [m(r + 1), m(r), y(r)]] = 1, -a, -beta
        if lim[r]:
            M[3 + 3 * r, [y(r), m(r)]], b[3 + 3 * r] = (1, -kap), q[r]
            M[4 + 3 * r, [l(r), l(r + 1), y(r)]] = 1, -(a + beta * kap), -beta * g[r]
        else:
            M[3 + 3 * r, [y(r), l(r + 1)]], b[3 + 3 * r] = (g[r], kap), p[r]
            M[4 + 3 * r, [l(r), l(r + 1)]], b[4 + 3 * r] = (1, -a), beta * p[r]
    return np.linalg.solve(M, b)[l(0)]


for _ in range(4000):
    n, U, H, beta = rng.integers(2, 40), rng.uniform(.05, 1), rng.uniform(.05, 6), rng.uniform(.02, .6)
    kap, lim, h, ST = H / (U + H), rng.random(n) < rng.random(), 10 ** rng.uniform(-1.5, 1.5, n), rng.choice([0, rng.uniform(0, 3)])
    g = h / (U + H)
    w0, th0 = old(U, H, beta, h, lim, ST)
    w1, th1 = new(beta, kap, g, lim, beta * ST / H)
    scale = np.where(lim, beta / H * (U + H), beta / H)                         # the shortage q is P0 / (U + H)
    worst[0] = max(worst[0], np.abs(w0 * scale / w1 - 1).max())
    worst[1] = max(worst[1], np.abs(th0 - th1).max())
    p, q, base = rng.normal(size=n), rng.normal(size=n), None                   # linear in p and q while the step kinds stay
    f = lambda p, q: solve(beta, kap, g, lim, p, q, .3, beta * ST / H, .7)
    base, s = f(p, q), rng.integers(n)
    e = np.eye(n)[s]
    slope_p, slope_q = f(p + e, q) - base, f(p, q + e) - base
    worst[2] = max(worst[2], abs(slope_p - (0 if lim[s] else w1[s])))
    worst[3] = max(worst[3], abs(slope_q - (w1[s] if lim[s] else 0)))
    r0 = rng.integers(n)                                                        # Proposition 3: one more saturated step
    if not lim[r0]:
        more = lim.copy()
        more[r0] = True
        w2, _ = new(beta, kap, g, more, beta * ST / H)
        for s in range(n):
            if s != r0 and abs(1 - th1[min(s, r0)]) > 1e-9 and w1[s] > 1e-200:
                pairs += 1
                signs += np.sign(w2[s] / w1[s] - 1) != np.sign(1 - th1[min(s, r0)]) and abs(w2[s] / w1[s] - 1) > 1e-13
    ratio, gg = (1 - (1 - beta) ** 2) / ((1 - beta) * beta * kap), g.min() * (1 + rng.random(n) * ((1 - (1 - beta) ** 2) / ((1 - beta) * beta * kap) - 1))
    worst[4] = max(worst[4], new(beta, kap, gg, lim, 0)[1].max())               # slopes within the uniform ratio: Theta stays below 1
print(f'Unit conversion errors: weights {worst[0]:.1e} (relative), Theta {worst[1]:.1e}')
print(f'Proposition 1, weights against the first-order conditions: price {worst[2]:.1e}, temperature offset at full power {worst[3]:.1e}')
print(f'Proposition 3: {pairs} pairs, wrong {signs}')
print(f'Corollary A.2: largest Theta within the uniform bound {worst[4]:.4f}')
