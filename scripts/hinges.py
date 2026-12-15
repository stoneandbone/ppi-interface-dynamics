"""Global hinge residues (Zhang, Gur & Bahar, PNAS 2024, 121:e2414333121).

Copied from the two ProDy 2.6.1 development builds used for the paper (prody.dynamics.analysis:
getHinges, getGlobalHinges; MIT licence, https://github.com/prody/ProDy): the later build for
all complexes except 1JTG, and the earlier build (legacy=True) for 1JTG. ProDy main differs from
both, so the functions are kept here to reproduce Fig. 6a. Only the arguments used in this
study are kept (no mode weights).
"""
import numpy as np


def hinges_of_mode(v, threshold=15, space=None, legacy=False):
    """Hinge-like residues of one eigenvector: sign crossovers, widened to the band |v| < sqrt(1/n)/threshold.
    legacy=True: the earlier ProDy build on the cluster, used for 1JTG. Regions merge only when they
    overlap (space=None), and a wide region keeps its two smallest |v| instead of its two flanking minima."""
    n = len(v)
    band = np.sqrt(1 / n) / threshold
    regs = []
    for i in np.nonzero(np.diff(np.sign(v)))[0]:
        start, end = i, i + 1
        if abs(v[start]) > band and abs(v[end]) > band:
            regs.append([start, end])
            continue
        j = start
        while j >= 0 and abs(v[j]) < band:
            start, j = j, j - 1
        j = end
        while j < n and abs(v[j]) < band:
            end, j = j, j + 1
        regs.append(list(range(start, end + 1)))
    if not regs:
        return []

    regs.sort(key=lambda x: x[0])               # merge regions closer than `space`
    s = (1 + space if space is not None else 0) if legacy else 1 + (space or 0)
    merged = [regs[0]]
    for curr in regs[1:]:
        prev = merged[-1]
        if curr[0] <= prev[-1] + s:
            merged[-1] = list(range(prev[0], max(prev[-1], curr[-1]) + 1))
        else:
            merged.append(curr)

    fil = []
    for reg in merged:
        av = np.abs(v[reg])
        if legacy and len(reg) >= s + 4:        # wide region (legacy): keep its two smallest |v|
            fil.extend(reg[i] for i in np.argsort(av)[:2])
        elif not legacy and len(reg) >= 4 + (space or 0):   # wide region: keep its two flanking minima
            l = next((i for i in range(len(av) - 1) if av[i] < av[i + 1]), len(av) - 1)
            r = next((i for i in range(len(av) - 1, 0, -1) if av[i] < av[i - 1]), 0)
            if l >= r:
                mid = len(av) // 2
                l, r = np.argmin(av[:mid]), mid + np.argmin(av[mid:])
            fil.extend([reg[l], reg[r]])
        elif v[reg[0]] * v[reg[-1]] <= 0:       # narrow region: keep its minimum if the sign changes
            fil.append(reg[np.argmin(av)])
    return [int(i) for i in fil]


def global_hinges(vecs, chains=None, threshold=15, space=None, trim=5, legacy=False):
    """Hinges of each mode (columns of vecs). chains: CA count per chain; None treats the system as one chain.
    legacy: see hinges_of_mode (only the one-chain case is used, where the two builds agree on the rest)."""
    p = len(vecs)
    if chains is None:
        bounds = [(0, p)]                        # as ProDy without atoms: one span, end index p
    else:
        ends = np.cumsum(chains)
        bounds = [(e - n, e - 1) for n, e in zip(chains, ends)]
    out = []
    for i in range(vecs.shape[1]):
        hs = []
        for fst, lst in bounds:
            l = lst + 1 - fst
            hs += [x + fst for x in hinges_of_mode(vecs[fst:lst + 1, i], threshold, space, legacy)
                   if trim is False or trim <= x < l - trim]
        out.append(sorted(hs))
    return out
