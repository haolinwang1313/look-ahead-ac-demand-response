"""Appendix B-B. Compare the one-state model with air representations 1–4 in Appendix B-A.
Use the tenfold discomfort coefficient at full power. R is the sum of the next twelve price
weights relative to the case without limits. The five-minute grid brackets the crossing.
The paper uses the mean parameters. The median parameters give an additional comparison."""
import sys
import numpy as np
from scipy.linalg import expm

DT = 1 / 12
node, share = np.polynomial.legendre.leggauss(8)
SEE = dict(end=([1.], [1.]), average=((node + 1) / 2, share / 2), integral=((node + 1) / 2, share / 2))


def seen(home, how, n):
    """Temperatures that count in steps 0..n-1 (rows; several layers whose squares add up) per unit of cooling in steps 0..n-1 (columns)."""
    U, H, CA, CM = home
    A = np.array([[-(U + H) / CA, H / CA, -1 / CA], [H / CM, -H / CM, 0], [0, 0, 0]])            # room, mass, cooling power (held through a step)
    layers = len(node) if how == 'integral' else 1
    Y = np.zeros((layers, n, n))
    step, look = expm(A * DT), [expm(A * DT * v)[0] for v in SEE.get(how, ([], []))[0]]
    for j in range(n):
        if how in ('one state', 'hold'):
            c, t, m = CA / DT if how == 'hold' else 0., 0., 0.
            for k in range(j, n):
                t = (H * m + c * t - (k == j)) / (U + H + c)                    # one temperature through the step
                m += (1 - np.exp(-DT * H / CM)) * (t - m)
                Y[0, k, j] = t
            continue
        x = np.zeros(2)
        for k in range(j, n):
            z = np.r_[x, float(k == j)]
            t = np.array([v @ z for v in look])
            Y[:, k, j] = np.sqrt(share / 2) * t if how == 'integral' else np.dot(SEE[how][1], t)
            x = (step @ z)[:2]
    return Y


def weights(Y, limited, h):
    f = 1 + np.flatnonzero(~limited)
    K = sum(y[1:, f].T @ (h[:, None] * y[1:, f]) for y in Y)
    w = np.zeros(len(h))
    w[f - 1] = np.linalg.solve(K, sum(y[1:, f].T @ (h * y[1:, 0]) for y in Y))
    return w


def ratio(Y, run, lead=24, steep=10):
    n = lead + run + 48
    limited, h, after = np.zeros(n, bool), np.ones(n), slice(lead + run, lead + run + 12)
    limited[lead:lead + run], h[lead:lead + run] = True, steep
    return weights(Y[:, :n + 1, :n + 1], limited, h)[after].sum() / weights(Y[:, :n + 1, :n + 1], limited & False, h)[after].sum()


def average_homes(history):
    """Homes with the mean and with the median parameters of the test feeder: U, H, CA, CM."""
    z = np.load(history)
    return {name: tuple(f(z[k]) for k in ('U', 'H', 'CA', 'CM')) for name, f in (('mean home', np.mean), ('median home', np.median))}


if __name__ == '__main__':
    homes = average_homes(sys.argv[1])
    for name, home in homes.items():
        U, H, CA, CM = home
        label = 'Appendix B-B' if name == 'mean home' else 'additional comparison'
        print(f'{name} ({label}): kappa {H / (U + H):.3f}, time constant of the mass {CM / H:.3f} h, of the air {CA / (U + H):.3f} h')
        for how in ('one state', 'hold', 'end', 'integral', 'average'):
            Y = seen(home, how, 24 + 60 + 48 + 1)
            R = {5 * run: ratio(Y, run) for run in range(1, 61)}
            below = [t for t, r in R.items() if r < 1]
            print(f'   {how:9s}: R after 1, 1.5, 2, 2.5 and 3 h at full power', ' '.join(f'{R[t]:.3f}' for t in (60, 90, 120, 150, 180)),
                  f'; R stays above 1 from {max(below) + 5} min' if below else '; never below 1', f'(last run below 1: {max(below)} min)' if below else '')
