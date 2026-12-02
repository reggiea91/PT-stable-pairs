"""Independent check of the localization sign (-1)^{n+|lam|+|mu|} at individual T-fixed pairs.
The T_0-character of the virtual tangent space is  T = sum_alpha V_alpha,
   V_alpha = F_alpha - bar(F_alpha) + F_alpha bar(F_alpha) (1-t1)(1-t2)(1-t3)      (t1 t2 t3 = 1 on T_0),
and e(Ext^2)/e(Ext^1) = (-1)^{sum_{w>0} a_w} when T = sum_w a_w e^w has no weight-zero term.
Characters are specialised to a generic one-parameter subgroup of T_0 so that one-variable arithmetic suffices."""
from itertools import product
from collections import Counter
from pairs_core import enumerate_configs, boxes

W1, W2 = 1, 101                    # generic: no nonzero T_0-weight that occurs restricts to 0
W3 = -W1 - W2
def ch(i, j, k):                   # character of the function x^i y^j xi^k
    return -(i * W1 + j * W2 + k * W3)

class Q:                           # (Laurent polynomial) / prod (1-u^d), d>0
    def __init__(s, num, den=()):
        s.num = {e: c for e, c in num.items() if c}; s.den = tuple(sorted(den))
    @staticmethod
    def mono(e, c=1): return Q({e: c})
    @staticmethod
    def geom(e, d):                # u^e / (1 - u^d), any nonzero d
        return Q({e: 1}, (d,)) if d > 0 else Q({e - d: -1}, (-d,))
    def _scale(s, ds):
        num = dict(s.num)
        for d in ds:
            new = Counter()
            for e, c in num.items():
                new[e] += c; new[e + d] -= c
            num = new
        return num
    def __add__(s, o):
        cs, co = Counter(s.den), Counter(o.den)
        D = cs | co
        a = s._scale(list((D - cs).elements())); b = o._scale(list((D - co).elements()))
        r = Counter(a); 
        for e, c in b.items(): r[e] += c
        return Q(r, tuple(D.elements()))
    def __neg__(s): return Q({e: -c for e, c in s.num.items()}, s.den)
    def __sub__(s, o): return s + (-o)
    def __mul__(s, o):
        r = Counter()
        for e1, c1 in s.num.items():
            for e2, c2 in o.num.items():
                r[e1 + e2] += c1 * c2
        return Q(r, s.den + o.den)
    def bar(s):                    # u -> 1/u ;  1/(1-u^-d) = -u^d/(1-u^d)
        shift = sum(s.den); sg = (-1) ** len(s.den)
        return Q({-e + shift: sg * c for e, c in s.num.items()}, s.den)
    def polynomial(s):             # exact division by the denominator
        num = dict(s.num)
        for d in s.den:
            if not num: break
            lo, hi = min(num), max(num)
            out = {}
            carry = {}
            for e in range(lo, hi + 1):          # num = out*(1-u^d)  =>  out[e] = num[e] + out[e-d]
                v = num.get(e, 0) + out.get(e - d, 0)
                if v: out[e] = v
            assert all(e + d <= hi for e in out), "not divisible"
            num = out
        return {e: c for e, c in num.items() if c}

def koszul(chars):
    r = Q({0: 1})
    for c in chars:
        r = r * Q({0: 1, c: -1})
    return r

def vertex_term(F, chars):
    return F - F.bar() + F * F.bar() * koszul(chars)

def sign_of_fixed_pair(lam, mu, Qv1, Qv, Qv2):
    BL, BM = boxes(lam), boxes(mu)
    X, Y, Z = ch(1, 0, 0), ch(0, 1, 0), ch(0, 0, 1)
    zero = Q({})
    # middle vertex v: coordinates (x, y, xi)
    Fv = zero
    for (j, k) in BL: Fv = Fv + Q.geom(ch(0, j, k), X)
    for (i, k) in BM: Fv = Fv + Q.geom(ch(i, 0, k), Y)
    for (j, k) in BL:
        for (i, k2) in BM:
            if k2 == k: Fv = Fv - Q.mono(ch(i, j, k))
    for q in Qv: Fv = Fv + Q.mono(ch(*q))
    # v1: coordinates (x1,y1,xi1) = (1/x, xy, x xi), leg lam along x1
    c1 = (ch(-1, 0, 0), ch(1, 1, 0), ch(1, 0, 1))
    m1 = lambda i, j, k: i * c1[0] + j * c1[1] + k * c1[2]
    F1 = zero
    for (j, k) in BL: F1 = F1 + Q.geom(m1(0, j, k), c1[0])
    for q in Qv1: F1 = F1 + Q.mono(m1(*q))
    # v2: coordinates (x2,y2,xi2) = (xy, 1/y, y xi), leg mu along y2
    c2 = (ch(1, 1, 0), ch(0, -1, 0), ch(0, 1, 1))
    m2 = lambda i, j, k: i * c2[0] + j * c2[1] + k * c2[2]
    F2 = zero
    for (i, k) in BM: F2 = F2 + Q.geom(m2(i, 0, k), c2[1])
    for q in Qv2: F2 = F2 + Q.mono(m2(*q))
    T = vertex_term(Fv, (X, Y, Z)) + vertex_term(F1, c1) + vertex_term(F2, c2)
    a = T.polynomial()
    assert a.get(0, 0) == 0 and all(a.get(-e, 0) == -c for e, c in a.items()), "not antisymmetric"
    return (-1) ** (sum(c for e, c in a.items() if e > 0) % 2), sum(abs(c) for c in a.values())

if __name__ == "__main__":
    from vertex import n0, size
    NB = 4
    tested = bad = 0
    for lam in [(), (1,), (2,), (1, 1)]:
        for mu in [(), (1,)]:
            if not lam and not mu: continue
            L1 = enumerate_configs(lam, (), NB)[0]; Lv = enumerate_configs(lam, mu, NB)[0]; L2 = enumerate_configs((), mu, NB)[0]
            for n1, nv, n2 in product(range(NB + 1), repeat=3):
                if n1 + nv + n2 > NB: continue
                for Q1 in L1[n1]:
                    for Qm in Lv[nv]:
                        for Q2 in L2[n2]:
                            sg, _ = sign_of_fixed_pair(lam, mu, Q1, Qm, Q2)
                            n = n0(lam, mu) + n1 + nv + n2
                            tested += 1
                            if sg != (-1) ** ((n + size(lam) + size(mu)) % 2):
                                bad += 1; print("SIGN MISMATCH", lam, mu, sorted(Q1), sorted(Qm), sorted(Q2))
    print(f"sign rule (-1)^(n+|lam|+|mu|) checked against the virtual tangent character at {tested} fixed pairs with |lam|<=2, |mu|<=1, at most {NB} boxes: {bad} mismatches")
