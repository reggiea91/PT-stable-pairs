"""Extensions: general Calabi-Yau weights, insertions at the three fixed points, other curve classes."""
import sys
from fractions import Fraction as Fr
from ratfun import *
from vertex import *

AMAX, BMAX = int(sys.argv[1]), int(sys.argv[2])
pairs = [(lam, mu) for a in range(AMAX + 1) for b in range(BMAX + 1) for lam in partitions(a) for mu in partitions(b)]

def prefactor(lam, mu):
    return (-1) ** (n0(lam, mu) + size(lam) + size(mu)) * p ** n0(lam, mu)

# no-insertion contributions
A = {}
for lam, mu in pairs:
    A[(lam, mu)] = prefactor(lam, mu) * Pp(lam, ()) * Pp(lam, mu) * Pp((), mu)

def aggregate(T):
    out = {}
    for (lam, mu), v in T.items():
        k = (size(lam), size(mu))
        out[k] = out.get(k, RF(0)) + v
    return out

Z = aggregate(A); Z[(0, 0)] = RF(1)

def connected(Fc):
    C = {}
    for a in range(AMAX + 1):
        for b in range(BMAX + 1):
            s = Fc.get((a, b), RF(0))
            for a2 in range(a + 1):
                for b2 in range(b + 1):
                    if (a2, b2) != (0, 0):
                        s = s - Z[(a2, b2)] * C[(a - a2, b - b2)]
            C[(a, b)] = s
    return C

# ---- channels.  With CY weights (s1,s2,s3), e = s1 s2 s3:
#  at v :  chi_3 = e[(|lam|+|mu|)/2 - c(lam,mu) + |Q_v|] - s2 s3 (s2 nj(lam) + s3 nk(lam)) - s1 s3 (s1 ni(mu) + s3 nk(mu))
#  at v1:  chi_3 = -e[|lam|/2 + |Q_v1|] + s2 s3 (s3 nj(lam) + s2 nk(lam))
#  at v2:  chi_3 = -e[|mu|/2 + |Q_v2|] + s1 s3 (s3 ni(mu) + s1 nk(mu))
def channel(fn):
    return connected(aggregate({k: fn(*k) for k in pairs}))

def mid(lam, mu, w):
    return prefactor(lam, mu) * Pp(lam, ()) * Pp((), mu) * w
C_E  = channel(lambda l, m: mid(l, m, (Fr(size(l) + size(m), 2) - overlap(l, m)) * Pp(l, m) + Pp(l, m).pdp()))
C_E1 = channel(lambda l, m: prefactor(l, m) * Pp(l, m) * Pp((), m) * (Fr(size(l), 2) * Pp(l, ()) + Pp(l, ()).pdp()))
C_E2 = channel(lambda l, m: prefactor(l, m) * Pp(l, m) * Pp(l, ()) * (Fr(size(m), 2) * Pp((), m) + Pp((), m).pdp()))
C_n  = channel(lambda l, m: A[(l, m)].pdp())                 # insertion of n = chi(F):  p d/dp log Z
C_J  = channel(lambda l, m: A[(l, m)] * n_first(l))           # nj(lam)
C_K  = channel(lambda l, m: A[(l, m)] * n_second(l))          # nk(lam)
C_I  = channel(lambda l, m: A[(l, m)] * n_first(m))           # ni(mu)
C_Km = channel(lambda l, m: A[(l, m)] * n_second(m))          # nk(mu)

def at_vertex(which, s1, s2):
    s1, s2 = Fr(s1), Fr(s2); s3 = -s1 - s2; e = s1 * s2 * s3
    out = {}
    for k in C_E:
        if which == "v":
            out[k] = e * C_E[k] - s2 * s3 * (s2 * C_J[k] + s3 * C_K[k]) - s1 * s3 * (s1 * C_I[k] + s3 * C_Km[k])
        elif which == "v1":
            out[k] = -e * C_E1[k] + s2 * s3 * (s3 * C_J[k] + s2 * C_K[k])
        else:
            out[k] = -e * C_E2[k] + s1 * s3 * (s3 * C_I[k] + s1 * C_Km[k])
    return out

CYC = {1: P(1, 1), 2: P(-1, 1), 3: P(1, -1, 1), 4: P(1, 0, 1), 5: P(1, -1, 1, -1, 1), 6: P(1, 1, 1), 7: P(1,-1,1,-1,1,-1,1), 8: P(1,0,0,0,1)}
def pole_orders(rf):
    """orders m of the roots of unity -p at which rf has a pole, with pole multiplicities"""
    d = rf.den; res = {}
    for m, f in CYC.items():
        while len(d) > 1:
            q, r = pdivmod(d, f)
            if r: break
            d = q; res[m] = res.get(m, 0) + 1
    # strip p^k
    while len(d) > 1 and d[0] == 0:
        d = d[1:]; res[0] = res.get(0, 0) + 1
    return res, (d if len(d) > 1 else None)

if __name__ == "__main__":
    from math import gcd
    print("sanity: (C^v - C^v1 - C^v2)/e == p d/dp log Z coefficient  (sum over fixed points of [w]/e_w is 1)")
    for (s1, s2) in [(1, 2), (2, 5), (3, -7)]:
        e = Fr(s1 * s2 * (-s1 - s2))
        V, V1, V2 = at_vertex("v", s1, s2), at_vertex("v1", s1, s2), at_vertex("v2", s1, s2)
        good = all((V[k] - V1[k] - V2[k]) == e * C_n[k] for k in C_n)
        print(f"   weights ({s1},{s2},{-s1-s2}):", "holds in every class" if good else "FAILS")
    print("\nconnected coefficients, insertion tau_1([v]) at weights (1,2,-3), and the channel decomposition")
    V = at_vertex("v", 1, 2)
    for k in sorted(C_E):
        if k == (0, 0): continue
        a, b = k
        dv = gcd(a, b); dd = max(a, b)
        print(f"\nclass ({a},{b}): div={dv}, d={dd}")
        for name, T in [("tau_1([v]) @ (1,2,-3)", V), ("  e-channel  C_E", C_E), ("  nj(lam)     C_J", C_J), ("  nk(lam)     C_K", C_K),
                        ("  ni(mu)      C_I", C_I), ("  nk(mu)      C_K'", C_Km), ("  n=chi(F)    C_n", C_n),
                        ("  v1 e-chan   C_E1", C_E1), ("  v2 e-chan   C_E2", C_E2)]:
            rf = T[k]
            po, left = pole_orders(rf)
            po.pop(0, None)
            flag = "" if all(m <= dv for m in po) else ("   <-- exceeds div" if all(m <= dd for m in po) else "   <-- EXCEEDS d(beta)")
            extra = "" if left is None else f"  [non-cyclotomic denominator factor {pstr(left)}]"
            if a + b <= 3:
                print(f"   {name:24s} = {fstr(rf)}")
            print(f"   {name:24s} poles at orders {dict(sorted(po.items()))}{flag}{extra}")
