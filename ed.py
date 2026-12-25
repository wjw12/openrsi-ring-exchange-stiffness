"""Exact ground states of the spin-1/2 square-lattice antiferromagnet with J, J', J'' and four-spin exchange Jc on N = 16, 18, 20 sites.

  python3 ed.py            all points of points.py; needs numpy and scipy, 1 to 2 GB, a few minutes
  python3 ed.py parts      the ring term alone and J', J'' alone
"""
import itertools
import sys

import numpy as np
from scipy.sparse import csr_matrix, identity
from scipy.sparse.linalg import eigsh

from points import PARTS, POINTS

PERIODS = {16: ((4, 0), (0, 4)), 18: ((3, 3), (3, -3)), 20: ((4, 2), (-2, 4))}


def cluster(N):
    a, b = PERIODS[N]
    det = a[0] * b[1] - a[1] * b[0]
    def reduce(x, y):
        m, n = (x * b[1] - y * b[0]) // det, (a[0] * y - a[1] * x) // det
        return x - m * a[0] - n * b[0], y - m * a[1] - n * b[1]
    sites = sorted({reduce(x, y) for x in range(-6, 7) for y in range(-6, 7)})
    assert len(sites) == N
    return sites, lambda x, y: sites.index(reduce(x, y))


class Spins:
    """Basis with fixed number of up spins; dot(i, j) is the matrix of S_i . S_j."""

    def __init__(self, N, up):
        self.N = N
        self.states = np.array([s for s in range(1 << N) if bin(s).count('1') == up], dtype=np.int64) if N <= 16 else \
            np.sort(np.array([sum(1 << i for i in c) for c in itertools.combinations(range(N), up)], dtype=np.int64))
        self.store = {}

    def dot(self, i, j):
        i, j = min(i, j), max(i, j)
        if (i, j) not in self.store:
            s = self.states
            differ = ((s >> i) ^ (s >> j)) & 1
            to = np.where(differ, s ^ (1 << i) ^ (1 << j), s)
            n = len(s)                                                     # S_i . S_j = P_ij / 2 - 1/4
            self.store[i, j] = (csr_matrix((np.full(n, .5), (np.searchsorted(s, to), np.arange(n))), shape=(n, n)) - .25 * identity(n)).tocsr()
        return self.store[i, j]


def parts(N, up):
    """Matrices of the four terms per unit coupling."""
    sites, at = cluster(N)
    sp = Spins(N, up)
    h = [0, 0, 0, 0]
    for x, y in sites:
        o, r, u, d = at(x, y), at(x + 1, y), at(x, y + 1), at(x + 1, y + 1)
        h[0] = h[0] + sp.dot(o, r) + sp.dot(o, u)
        h[1] = h[1] + sp.dot(o, d) + sp.dot(r, u)
        h[2] = h[2] + sp.dot(o, at(x + 2, y)) + sp.dot(o, at(x, y + 2))
        h[3] = h[3] + sp.dot(o, r) @ sp.dot(u, d) + sp.dot(o, u) @ sp.dot(r, d) - sp.dot(o, d) @ sp.dot(r, u)
    stagger = sum((1 - 2 * ((x + y) % 2)) * (((sp.states >> k) & 1) - .5) for k, (x, y) in enumerate(sites))
    return h, stagger


if __name__ == '__main__':
    points = PARTS if sys.argv[1:] == ['parts'] else POINTS
    print('E/N in units of J, gap = N (E(S_z = 1) - E(S_z = 0)), M2 = 3 <(sum of staggered S_z)^2> / N^2')
    for N in PERIODS:
        zero, stagger = parts(N, N // 2)
        one, _ = parts(N, N // 2 + 1)
        for name, c in points.items():
            e0, v = eigsh(sum(x * h for x, h in zip(c, zero)), k=1, which='SA', tol=1e-11)
            e1 = eigsh(sum(x * h for x, h in zip(c, one)), k=1, which='SA', tol=1e-11, return_eigenvectors=False)
            print(f'{name}  N = {N}  E/N = {e0[0] / N:.7f}  N*gap = {N * (e1[0] - e0[0]):.5f}  M2 = {3 * (v[:, 0]**2 * stagger**2).sum() / N**2:.6f}', flush=True)
