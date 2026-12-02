"""Independent check of the paper's local series, tables, and the connected coefficient C_{2,1}.
Everything is recomputed from the module-theoretic definition; nothing is read from the paper except
the closed forms that are being tested."""
from fractions import Fraction as Fr
from itertools import product
from ratfun import *

from pairs_core import *

# ---------- the paper's closed forms ----------
PAIRS = [((), ()), ((1,), ()), ((), (1,)), ((1,), (1,)), ((2,), ()), ((1, 1), ()), ((2,), (1,)), ((1, 1), (1,))]
paper_P = {
    ((), ()): RF(1),
    ((1,), ()): 1 / (1 + p),
    ((), (1,)): 1 / (1 + p),
    ((1,), (1,)): (1 + p + p**2) / (1 + p)**2,
    ((2,), ()): 1 / RF(P(1, 1, -1, -1)),
    ((1, 1), ()): 1 / RF(P(1, 1, -1, -1)),
    ((2,), (1,)): RF(P(1, 1, 0, -1), P(1, 2, 0, -2, -1)),
    ((1, 1), (1,)): RF(P(1, 0, -1, -1), P(1, 2, 0, -2, -1)),
}
paper_N = {
    ((), ()): RF(0),
    ((1,), ()): RF(P(-3, 3), P(1, 2, 1)),
    ((), (1,)): RF(P(-3, 3), P(1, 2, 1)),
    ((1,), (1,)): RF(P(0, 6, -6), P(1, 3, 3, 1)),
    ((2,), ()): RF(P(6, 6, -24), P(1, 1, -2, -2, 1, 1)),
    ((1, 1), ()): RF(P(-24, 6, 6), P(1, 1, -2, -2, 1, 1)),
    ((2,), (1,)): RF(P(15, 21, -27, -30, -12, 21), P(1, 2, -1, -4, -1, 2, 1)),
    ((1, 1), (1,)): RF(P(-21, 12, 30, 27, -21, -15), P(1, 2, -1, -4, -1, 2, 1)),
}
paper_c = {((), ()): 0, ((1,), ()): -3, ((), (1,)): -3, ((1,), (1,)): 0, ((2,), ()): 6, ((1, 1), ()): -24,
           ((2,), (1,)): 15, ((1, 1), (1,)): -21}
paper_h = {
    ((), ()): RF(0),
    ((1,), ()): RF(P(-3, 0, 3), P(1, 2, 1)),
    ((), (1,)): RF(P(-3, 0, 3), P(1, 2, 1)),
    ((1,), (1,)): RF(P(0, 6, 6, -6, -6), P(1, 4, 7, 7, 4, 1)),
    ((2,), ()): RF(P(6, 12, -24, -36, 18, 24), P(1, 1, -2, -2, 1, 1)),
    ((1, 1), ()): RF(P(-24, -18, 36, 24, -12, -6), P(1, 1, -2, -2, 1, 1)),
    ((2,), (1,)): RF(P(15, 51, 15, -114, -129, 30, 129, 54, -30, -21), P(1, 3, 1, -6, -7, 2, 7, 2, -2, -1)),
    ((1, 1), (1,)): RF(P(-21, -30, 54, 129, 30, -129, -114, 15, 51, 15), P(1, 2, -2, -7, -2, 7, 6, -1, -3, -1)),
}
paper_h_factored = {
    ((1,), ()): 3 * (p - 1) / (p + 1),
    ((1,), (1,)): -6 * p * (p - 1) / ((p + 1) * (p**2 + p + 1)),
    ((2,), ()): 6 * RF(P(-1, -1, 4)) / ((p - 1) * (p + 1)),
    ((1, 1), ()): -6 * RF(P(-4, 1, 1)) / ((p - 1) * (p + 1)),
    ((2,), (1,)): 3 * RF(P(5, 7, -9, -10, -4, 7)) / ((p - 1) * (p + 1) * RF(P(-1, -1, 0, 1))),
    ((1, 1), (1,)): -3 * RF(P(7, -4, -10, -9, 7, 5)) / ((p - 1) * (p + 1) * RF(P(-1, 0, 1, 1))),
}
paper_A = {
    ((1,), ()): p / (1 + p)**2,
    ((), (1,)): p / (1 + p)**2,
    ((1,), (1,)): -p * (p**2 + p + 1) / (1 + p)**4,
    ((2,), ()): -p**3 / ((p - 1)**2 * (1 + p)**4),
    ((1, 1), ()): -p**3 / ((p - 1)**2 * (1 + p)**4),
    ((2,), (1,)): p**2 * RF(P(-1, -1, 0, 1)) / ((p - 1)**2 * (1 + p)**6),
    ((1, 1), (1,)): -p**3 * RF(P(-1, 0, 1, 1)) / ((p - 1)**2 * (1 + p)**6),
}

ok = True
def check(name, cond):
    global ok
    print(("PASS  " if cond else "FAIL  ") + name)
    ok = ok and cond

# ---------- 1. brute force vs closed forms ----------
NMAX = 13
print(f"== brute-force enumeration of box configurations up to size {NMAX} ==")
for lam, mu in PAIRS:
    levels, BL, BM = enumerate_configs(lam, mu, NMAX)
    counts = [len(L) for L in levels]
    Pser = [(-1) ** n * counts[n] for n in range(NMAX + 1)]
    c0 = chi3(BL, BM, frozenset())
    lin = all(chi3(BL, BM, Q) == c0 - 6 * n for n, L in enumerate(levels[:8]) for Q in L)
    Nser = [(-1) ** n * sum(chi3(BL, BM, Q) for Q in levels[n]) for n in range(NMAX + 1)]
    tag = f"{lam}|{mu}"
    check(f"{tag:14s} P series matches paper to O(p^{NMAX})   counts={counts[:8]}", Pser == paper_P[(lam, mu)].series(NMAX))
    check(f"{tag:14s} c = {str(c0):4s} matches paper; chi_3(Q) = c - 6|Q| for every Q with |Q|<=7", c0 == paper_c[(lam, mu)] and lin)
    check(f"{tag:14s} N series (direct character sum) matches paper's N to O(p^{NMAX})", Nser == paper_N[(lam, mu)].series(NMAX))

# ---------- 2. exact identities between the paper's tables ----------
print("== exact rational-function identities ==")
for key in PAIRS:
    Pk, Nk = paper_P[key], paper_N[key]
    check(f"{key}: N = c P - 6 p dP/dp", Nk == paper_c[key] * Pk - 6 * Pk.pdp())
    check(f"{key}: h table = N/P", paper_h[key] == Nk / Pk)
    if key in paper_h_factored:
        check(f"{key}: factored h = h", paper_h_factored[key] == paper_h[key])

def f_euler(part): return sum(1 + j + k for (j, k) in boxes(part))
def overlap(lam, mu): return sum(a * b for a, b in zip(lam, mu))
def n0(lam, mu): return f_euler(lam) + f_euler(mu) - overlap(lam, mu)
def size(part): return sum(part)

A, B = {}, {}
for lam, mu in PAIRS:
    sgn = (-1) ** (n0(lam, mu) + size(lam) + size(mu))
    pre = sgn * p ** n0(lam, mu) * paper_P[(lam, ())] * paper_P[((), mu)]
    A[(lam, mu)] = pre * paper_P[(lam, mu)]
    B[(lam, mu)] = pre * paper_N[(lam, mu)]
    if (lam, mu) in paper_A:
        check(f"A table entry {lam}|{mu}", A[(lam, mu)] == paper_A[(lam, mu)])

def agg(T, a, b): 
    s = RF(0)
    for (lam, mu), v in T.items():
        if size(lam) == a and size(mu) == b: s = s + v
    return s
Z = {(a, b): agg(A, a, b) for a in range(3) for b in range(2)}
F = {(a, b): agg(B, a, b) for a in range(3) for b in range(2)}

check("Z_{1,0}", Z[1, 0] == p / (1 + p)**2 and Z[0, 1] == Z[1, 0])
check("Z_{1,1}", Z[1, 1] == -p * (p**2 + p + 1) / (1 + p)**4)
check("Z_{2,0}", Z[2, 0] == -2 * p**3 / ((p - 1)**2 * (1 + p)**4))
check("F_{1,0}", F[1, 0] == 3 * p * (p - 1) / (1 + p)**3 and F[0, 1] == F[1, 0])
check("F_{1,1}", F[1, 1] == 6 * p**2 * (p - 1) / (1 + p)**5)
check("F_{2,0}", F[2, 0] == -6 * p**3 * RF(P(3, -2, 3)) / ((p - 1)**3 * (1 + p)**5))
check("F_{2,1}", F[2, 1] == 3 * p**2 * RF(P(5, 14, -13, -20, -13, 14, 5)) / ((p - 1)**3 * (1 + p)**7))

terms = [("F21", F[2, 1]), ("-Z01 F20", -Z[0, 1] * F[2, 0]), ("-Z10 F11", -Z[1, 0] * F[1, 1]),
         ("-Z20 F01", -Z[2, 0] * F[0, 1]), ("-Z11 F10", -Z[1, 1] * F[1, 0]),
         ("2 Z10 Z01 F10", 2 * Z[1, 0] * Z[0, 1] * F[1, 0]), ("Z10^2 F01", Z[1, 0]**2 * F[0, 1])]
C21 = RF(0)
for _, t in terms: C21 = C21 + t
C11 = F[1, 1] - Z[1, 0] * F[0, 1] - Z[0, 1] * F[1, 0]
check("C_{1,1} = 0", C11.is_zero())
check("C_{2,1} = 18 p^2 / ((p-1)(p+1)^3)", C21 == 18 * p**2 / ((p - 1) * (p + 1)**3))
print("   C_{2,1} =", fstr(C21))
m, co = C21.laurent(1, 3)
print("   Laurent at p=1: pole order", m, " coefficients", [str(x) for x in co])

# quotient formula itself: expand F/Z as a bivariate series to bidegree (2,1)
def series_quotient(Zc, Fc):
    C = {}
    for a in range(3):
        for b in range(2):
            s = Fc[(a, b)]
            for a2 in range(a + 1):
                for b2 in range(b + 1):
                    if (a2, b2) != (0, 0):
                        s = s - Zc[(a2, b2)] * C[(a - a2, b - b2)]
            C[(a, b)] = s
    return C
Zc = dict(Z); Zc[(0, 0)] = RF(1)
Cq = series_quotient(Zc, F)
check("Lemma 5.1 expansion agrees with recursive division F/Z at (1,1) and (2,1)", Cq[1, 1] == C11 and Cq[2, 1] == C21)

print("== Laurent table at p=1 (coefficients of (p-1)^-3, ^-2, ^-1) ==")
paper_L = {"F21": (Fr(-3, 16), Fr(-9, 32), Fr(69, 32)), "-Z01 F20": (Fr(3, 16), Fr(9, 32), Fr(3, 64)),
           "-Z10 F11": (0, 0, 0), "-Z20 F01": (0, 0, Fr(3, 64)), "-Z11 F10": (0, 0, 0),
           "2 Z10 Z01 F10": (0, 0, 0), "Z10^2 F01": (0, 0, 0)}
tot = [Fr(0)] * 3
for name, t in terms:
    m, co = t.laurent(1, 1)          # co = [c_{-m},...,c_{-1},c_0]
    full = [Fr(0)] * (3 - m) + list(co[:m])
    tot = [x + y for x, y in zip(tot, full)]
    check(f"{name:15s} {[str(x) for x in full]}", tuple(full) == tuple(Fr(x) for x in paper_L[name]))
check(f"column totals {[str(x) for x in tot]}", tot == [0, 0, Fr(9, 4)])

# ---------- 3. Z against the Gopakumar-Vafa product for the resolved suspended pinch point ----------
# Z = prod_k (1-(-p)^k Q1)^k (1-(-p)^k Q2)^k (1-(-p)^k Q1Q2)^(-k);  log Z = sum_d (1/d) g_d (Q1^d + Q2^d - (Q1Q2)^d),
# g_d = -(-p)^d/(1-(-p)^d)^2
def g(d): 
    t = (-1) ** d * p ** d
    return -t / (1 - t)**2
L = {(1, 0): g(1), (0, 1): g(1), (1, 1): -g(1), (2, 0): g(2) / 2}
GV = {(1, 0): L[1, 0], (0, 1): L[0, 1], (1, 1): L[1, 1] + L[1, 0] * L[0, 1], (2, 0): L[2, 0] + L[1, 0]**2 / 2,
      (2, 1): L[2, 0] * L[0, 1] + L[1, 0] * L[1, 1] + L[1, 0]**2 * L[0, 1] / 2}
for k, v in GV.items():
    check(f"Z_{k} equals the GV product coefficient", Z[k] == v)
print("   Z_{2,1} =", fstr(Z[2, 1]))
print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
