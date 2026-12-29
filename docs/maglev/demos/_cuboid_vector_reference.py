"""Exact spectrum of a rectangular box with zero tangential potential."""
from itertools import product
from math import ceil, pi

import numpy as np


def box_modes(lengths, sigma, mu, count):
    """Return the first count poles with their multiplicities and residues."""
    lengths = np.asarray(lengths)
    # This trial family gives an upper bound on the count-th eigenvalue.
    cutoff = (count / lengths[0])**2 + (1 / lengths[1])**2
    ranges = [range(ceil(length * cutoff**0.5) + 1) for length in lengths]
    modes = []
    volume = lengths.prod()
    for n in product(*ranges):
        positive = sum(value > 0 for value in n)
        if positive < 2:
            continue
        lam = pi**2 * np.sum((n / lengths)**2) / (mu * sigma)
        residue = np.zeros((3, 3))
        if positive == 2:
            i = n.index(0)
            for k in range(3):
                if k == i:
                    continue
                j = 3 - i - k
                if n[j] % 2 == 0 and n[k] % 2 == 1:
                    residue[k, k] = (4 * sigma * volume * lengths[j]**2
                                     / (pi**4 * n[j]**2 * n[k]**2))
        modes.append((lam, residue))
        if positive == 3:
            modes.append((lam, residue.copy()))
    return sorted(modes, key=lambda pair: pair[0])[:count]
