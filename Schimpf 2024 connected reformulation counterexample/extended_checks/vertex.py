"""Exact two-leg stable-pairs vertex sums P_{lam|mu} for arbitrary small partitions,
by decomposing a configuration into (filter S of the overlap set) x (reverse plane partitions on each leg)."""
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, product
from ratfun import *

t = RF(P(0, 1))

def boxes(part):
    return frozenset((j, k) for k, row in enumerate(part) for j in range(row))

def filters(S, dim):
    """all up-closed subsets of the finite set S under unit steps that stay in S (depth-first, output-sensitive)"""
    S = sorted(S, key=lambda q: -sum(q))          # larger elements first: successors are decided before predecessors
    steps = [tuple(1 if a == b else 0 for a in range(dim)) for b in range(dim)]
    idx = {q: n for n, q in enumerate(S)}
    succ = [[idx[tt] for tt in (tuple(x + y for x, y in zip(q, e)) for e in steps) if tt in idx] for q in S]
    out = []
    chosen = [False] * len(S)
    def rec(n):
        if n == len(S):
            out.append(frozenset(S[a] for a in range(len(S)) if chosen[a]))
            return
        chosen[n] = False
        rec(n + 1)
        if all(chosen[b] for b in succ[n]):
            chosen[n] = True
            rec(n + 1)
            chosen[n] = False
    rec(0)
    return out

@lru_cache(maxsize=None)
def G(shape):
    """sum of t^{|a|} over order-preserving a: shape -> Z_{>=0} (weakly increasing along unit steps)"""
    if not shape:
        return RF(1)
    s = RF(1)
    for Fl in filters(shape, 2):
        if Fl and Fl != shape:
            s = s + t ** len(Fl) * G(Fl)
    return s / (1 - t ** len(shape))

def downset(Z0, shape):
    return frozenset(b for b in shape if any(b[0] <= z[0] and b[1] <= z[1] for z in Z0))

@lru_cache(maxsize=None)
def P_t(lam, mu):
    """P_{lam|mu} as a rational function of t = -p"""
    BL, BM = boxes(lam), boxes(mu)
    Om = frozenset((i, j, k) for (j, k) in BL for (i, k2) in BM if k2 == k)
    total = RF(0)
    for S in filters(Om, 3):
        Zx = [(j, k) for (j, k) in BL if (0, j, k) in Om and (0, j, k) not in S]
        Zy = [(i, k) for (i, k) in BM if (i, 0, k) in Om and (i, 0, k) not in S]
        total = total + t ** len(S) * G(BL - downset(Zx, BL)) * G(BM - downset(Zy, BM))
    return total

def to_p(rf):
    """substitute t = -p"""
    flip = lambda a: [(-1) ** i * c for i, c in enumerate(a)]
    return RF(flip(rf.num), flip(rf.den))

@lru_cache(maxsize=None)
def Pp(lam, mu):
    return to_p(P_t(lam, mu))

def partitions(n, maxpart=None):
    maxpart = n if maxpart is None else maxpart
    if n == 0:
        yield ()
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest

def f_euler(part): return sum(1 + j + k for (j, k) in boxes(part))
def overlap(lam, mu): return sum(a * b for a, b in zip(lam, mu))
def n0(lam, mu): return f_euler(lam) + f_euler(mu) - overlap(lam, mu)
def size(part): return sum(part)
def n_first(part): return sum(j for (j, k) in boxes(part))     # sum of column index j (or i)
def n_second(part): return sum(k for (j, k) in boxes(part))    # sum of row index k

if __name__ == "__main__":
    from pairs_core import enumerate_configs
    N = 9
    bad = 0
    for a in range(4):
        for b in range(4):
            for lam in partitions(a):
                for mu in partitions(b):
                    levels, _, _ = enumerate_configs(lam, mu, N)
                    brute = [(-1) ** n * len(L) for n, L in enumerate(levels)]
                    exact = Pp(lam, mu).series(N)
                    if brute != exact:
                        bad += 1; print("MISMATCH", lam, mu)
    print("structural formula vs brute force for all |lam|,|mu|<=3 to order", N, ":", "all agree" if not bad else f"{bad} mismatches")
