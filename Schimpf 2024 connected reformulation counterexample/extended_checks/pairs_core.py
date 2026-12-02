"""Shared definitions: the allowed degrees B_{lam|mu}, brute-force enumeration of finite
T-invariant submodules (box configurations), and chi_3 from the finite character
D = (F_{lam|mu} + Q)(1-X)(1-Y)(1-Z)."""
from fractions import Fraction as Fr
from itertools import product

# ---------- partitions as box sets ----------
def boxes(part):                       # part = (lam_1, lam_2, ...) ; box (j,k) with 0<=j<lam_{k+1}
    return {(j, k) for k, row in enumerate(part) for j in range(row)}

# ---------- allowed degrees B_{lam|mu} and brute-force enumeration of finite submodules ----------
def in_B(q, BL, BM):
    i, j, k = q
    if i < 0 and (j, k) in BL: return True          # only in M_x
    if j < 0 and (i, k) in BM: return True          # only in M_y
    if (j, k) in BL and (i, k) in BM: return True   # in both: 2-dim'l mod diagonal
    return False

STEPS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))

def enumerate_configs(lam, mu, N):
    """all finite subsets Q of B with |Q|<=N closed under q -> q+e whenever q+e in B"""
    BL, BM = boxes(lam), boxes(mu)
    def succ(q):
        return [t for t in (tuple(a + b for a, b in zip(q, e)) for e in STEPS) if in_B(t, BL, BM)]
    def pred(q):
        return [t for t in (tuple(a - b for a, b in zip(q, e)) for e in STEPS) if in_B(t, BL, BM)]
    # maximal elements of B (no successor in B) lie in a small window
    window = [q for q in product(range(-2, 4), range(-2, 4), range(0, 4)) if in_B(q, BL, BM)]
    maximal = [q for q in window if not succ(q)]
    levels = [{frozenset()}]
    for s in range(N):
        nxt = set()
        for Q in levels[-1]:
            cand = set(maximal)
            for q in Q:
                cand.update(pred(q))
            for q in cand:
                if q in Q: continue
                if all(t in Q for t in succ(q)):
                    nxt.add(Q | {q})
        levels.append(nxt)
    return levels, BL, BM

# ---------- chi_3 from the finite character D = (F + Q)(1-X)(1-Y)(1-Z) ----------
W = (1, 2, -3)        # tangent weights; coordinate functions carry the inverse characters

def mul_koszul(char):
    """multiply a Laurent polynomial {(i,j,k):c} by (1-X)(1-Y)(1-Z)"""
    for e in STEPS:
        new = {}
        for q, c in char.items():
            new[q] = new.get(q, 0) + c
            t = tuple(a + b for a, b in zip(q, e))
            new[t] = new.get(t, 0) - c
        char = new
    return char

def chi3_of(char, w=W):
    # character X^iY^jZ^k -> exp(-(i w1 + j w2 + k w3) zeta); take zeta^3 coefficient
    return sum(Fr(c) * Fr(-(q[0]*w[0] + q[1]*w[1] + q[2]*w[2]))**3 / 6 for q, c in char.items())

def asymptotic_times_koszul(BL, BM):
    """F_{lam|mu}(1-X)(1-Y)(1-Z) as a Laurent polynomial: legs lose one Koszul factor"""
    D = {}
    def add(q, c):
        D[q] = D.get(q, 0) + c
    for (j, k) in BL:                     # Y^jZ^k/(1-X) * (1-X)(1-Y)(1-Z)
        for a, b in product((0, 1), repeat=2):
            add((0, j + a, k + b), (-1) ** (a + b))
    for (i, k) in BM:                     # X^iZ^k/(1-Y) * ...
        for a, b in product((0, 1), repeat=2):
            add((i + a, 0, k + b), (-1) ** (a + b))
    ov = {(i, j, k): -1 for (j, k) in BL for (i, k2) in BM if k2 == k}
    for q, c in mul_koszul(ov).items():
        add(q, c)
    return D

def chi3(BL, BM, Q):
    D = dict(asymptotic_times_koszul(BL, BM))
    for q, c in mul_koszul({q: 1 for q in Q}).items():
        D[q] = D.get(q, 0) + c
    return chi3_of(D)

