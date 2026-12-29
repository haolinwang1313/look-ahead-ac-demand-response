"""Appendix A-D. Proposition 3 needs a terminal cost whose curvature does not change.
Three-step example with U = H = 1, a = beta = kappa = 1/2, the same discomfort coefficient in both later steps and V(M) = 8/3 max(M - 1, 0)^3.
Weather that turns the first step off lowers the weight of the price of the second step from 4/9 to 3/8.
Weight = change of beta * P_2 per unit of the mass temperature at the start (envelope theorem)."""
a = beta = kappa = g = .5
PRICE = (41 / 32, 7 / 8)


def root(f, low=-50., high=50.):
    for _ in range(200):                                    # f falls with the room temperature
        mid = (low + high) / 2
        low, high = (mid, high) if f(mid) > 0 else (low, mid)
    return low


def plan(M, heat):
    """Room temperature and power of both steps for the mass temperature M at the start."""
    end = lambda M: 4 * max(M - 1, 0) ** 2                  # marginal value of stored cooling after the second step
    second = lambda M: root(lambda T: PRICE[1] - kappa * end(a * M + beta * T) - g * T)
    value = lambda M: a * end(a * M + beta * second(M)) + beta * PRICE[1]
    T1 = min(root(lambda T: PRICE[0] - kappa * value(a * M + beta * T) - g * T), (heat[0] + M) / 2)       # at most the temperature with the unit off
    M2 = a * M + beta * T1
    T2 = second(M2)
    return T1, T2, heat[0] + M - 2 * T1, heat[1] + M2 - 2 * T2


h, found = 1e-5, []
for heat in ((5., 4.), (0., 4.)):
    T1, T2, P1, P2 = plan(0., heat)
    found.append(beta * (plan(h, heat)[3] - plan(-h, heat)[3]) / (2 * h))
    print(f'heat {heat}: T = {T1:.4f}, {T2:.4f}; P = {P1:.4f}, {P2:.4f}; weight of the second price {found[-1]:.5f}')
assert abs(found[0] - 4 / 9) < 1e-4 and abs(found[1] - 3 / 8) < 1e-4
