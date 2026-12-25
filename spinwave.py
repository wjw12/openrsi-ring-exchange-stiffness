"""Spin stiffness, velocity and moment from spin waves with self-consistent bond averages (Katanin and Kampf, PRB 66, 100403),
plain linear spin waves and the classical limit, for the couplings of points.py.

  python3 spinwave.py
"""
import numpy as np

from points import POINTS

NN = dict(rho=0.1808, c=1.6585, m=0.3074)            # quantum Monte Carlo values of the nearest-neighbour model (see README.md)


def solve(couplings, n, selfconsistent):
    """n x n midpoint mesh. S = 1/2, K = Jc / 4 multiplies the four-spin term of the paper with factor 2 S^2."""
    J, Jp, Jpp, Jc = couplings
    k = (np.arange(n) + .5) * 2 * np.pi / n
    x, y = np.cos(k)[:, None], np.cos(k)[None, :]
    f1, f2, f3 = (x + y) / 2, x * y, (np.cos(2 * k)[:, None] + np.cos(2 * k)[None, :]) / 2
    g1 = g2 = g3 = r1 = r2 = 1.
    for _ in range(500):
        b0 = J * g1 - Jc / 2 * r1                    # couplings J - Jc/2 and J' - Jc/4, each with its bond average
        d2 = Jp * g2 - Jc / 4 * r2
        a = b0 - d2 * (1 - f2) - Jpp * g3 * (1 - f3)
        b = b0 * f1
        w = np.sqrt((a - b) * (a + b))
        nn = (a / (2 * w)).mean() - .5               # boson number per site
        an = -(b / (2 * w) * f1).mean()              # anomalous average on a nearest-neighbour bond
        n2, n3 = (a / (2 * w) * f2).mean(), (a / (2 * w) * f3).mean()
        if not selfconsistent: break
        new = np.array([1 - 2 * (nn + an), 1 - 2 * (nn - n2), 1 - 2 * (nn - n3),
                        1 - 2 * (3 * nn + 5 * an + 2 * n2), 1 - 2 * (3 * nn + 4 * an + n2)])
        old = np.array([g1, g2, g3, r1, r2])
        if abs(new - old).max() < 1e-12: break
        g1, g2, g3, r1, r2 = (old + new) / 2
    m = .5 - nn
    D = b0 - 2 * d2 - 4 * Jpp * g3
    return np.array([(m if selfconsistent else .5) * D / 2, np.sqrt(2 * b0 * D), m])


def values(couplings, selfconsistent=True, n=512):
    return 2 * solve(couplings, n, selfconsistent) - solve(couplings, n // 2, selfconsistent)      # removes the 1/n error


if __name__ == '__main__':
    ref = {s: values(POINTS['NN'], s) for s in (True, False)}
    print('rho_s / J, c / (J a), m')
    for name, p in POINTS.items():
        for s, label in ((False, 'linear        '), (True, 'self-consistent')):
            v = values(p, s)
            r = v / ref[s]
            print(f'{name} {label}  {v[0]:.4f} {v[1]:.4f} {v[2]:.4f}   ratio to NN {r[0]:.4f} {r[1]:.4f} {r[2]:.4f}   '
                  f'times Monte Carlo NN {r[0] * NN["rho"]:.4f} {r[1] * NN["c"]:.4f} {r[2] * NN["m"]:.4f}')
    kk = np.array([151.9, .025 * 151.9, .025 * 151.9, .24 * 151.9])
    v = values(kk)
    print(f'Katanin and Kampf, couplings of their Eq. 18: rho_s = {v[0]:.2f} meV (paper 23.8), c = {v[1]:.1f} meV a (paper 206)')
    a = values(POINTS['A'])[1] / ref[True][1] * NN['c'], values(POINTS['A'], False)[1] / ref[False][1] * NN['c']
    print(f'set A with J = 148 meV, a = 3.81 A: c = {a[1] * 148 * 3.81:.0f} (linear), {a[0] * 148 * 3.81:.0f} (self-consistent) meV A')
