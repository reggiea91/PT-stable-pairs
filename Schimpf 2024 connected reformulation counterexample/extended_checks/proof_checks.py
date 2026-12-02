"""Numerical checks of every intermediate identity used in the proof of the infinite family
(classes a[C1]+[C2]) and of the general-weight statements.  t = -p throughout."""
from fractions import Fraction as Fr
from ratfun import *
from vertex import *

t = RF(P(0, 1))
AMAX = 6
parts = [lam for a in range(AMAX + 1) for lam in partitions(a)]

def conj(lam):
    return tuple(sum(1 for r in lam if r > c) for c in range(lam[0])) if lam else ()
def hooks(lam):
    cj = conj(lam)
    return [row - c + cj[c] - r - 1 for r, row in enumerate(lam) for c in range(row)]
def n_of(lam):            # n(lam) = sum (i-1) lam_i
    return sum(r * row for r, row in enumerate(lam))
def phi(lam, cutoff=None):  # sum_{i>=1} t^{i-1-lam_i}
    s = RF(0)
    l = len(lam)
    for i in range(1, l + 1):
        e = i - 1 - lam[i - 1]
        s = s + (t ** e if e >= 0 else 1 / t ** (-e))
    return s + t ** l / (1 - t)

ok = True
def check(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)

# 1. vertex formulas
good1 = good2 = good3 = True
for lam in parts:
    Pl = P_t(lam, ())
    hk = RF(1)
    for h in hooks(lam): hk = hk * (1 - t ** h)
    good1 &= (Pl * hk == RF(1))
    if sum(lam) <= 5:
        l1 = lam[0] if lam else 0
        good2 &= (P_t(lam, (1,)) == Pl * t ** l1 * phi(lam))
    good3 &= (P_t(lam, ()) == P_t(conj(lam), ()))
check("P_{lam|0} = prod 1/(1-t^h) for all |lam| <= 6", good1)
check("P_{lam|(1)} = P_{lam|0} t^{lam_1} phi_lam for all |lam| <= 5", good2)
check("P_lam = P_lam'", good3)

# 2. A_{lam|0} = (-1)^{|lam|} t^{f} P^2 and A_{lam|(1)} = -(t/(1-t)) phi A_{lam|0}
def A0(lam):
    return (-1) ** sum(lam) * t ** f_euler(lam) * P_t(lam, ()) ** 2
def A1(lam):
    nn = n0(lam, (1,))
    return (-1) ** (sum(lam) + 1) * t ** nn * P_t(lam, ()) * P_t(lam, (1,)) / (1 - t)
check("A_{lam|(1)} = -(t/(1-t)) phi_lam A_{lam|0}  (|lam|<=5)",
      all(A1(lam) == -(t / (1 - t)) * phi(lam) * A0(lam) for lam in parts if sum(lam) <= 5))
check("n_0(lam,(1)) = f(lam) + 1 - lam_1", all(n0(lam, (1,)) == f_euler(lam) + 1 - (lam[0] if lam else 0) for lam in parts))

# 3. expectations as series in Q up to Q^AMAX:  <G> = sum_lam A0(lam) Q^{|lam|} G(lam) / Z0
def series_in_Q(fn):       # list of coefficients of Q^a
    out = [RF(0)] * (AMAX + 1)
    for lam in parts:
        out[sum(lam)] = out[sum(lam)] + fn(lam)
    return out
def sdiv(Fc, Zc):
    C = []
    for a in range(AMAX + 1):
        s = Fc[a]
        for k in range(1, a + 1): s = s - Zc[k] * C[a - k]
        C.append(s)
    return C
def smul(Ac, Bc):
    return [sum((Ac[k] * Bc[a - k] for k in range(a + 1)), RF(0)) for a in range(AMAX + 1)]
Z0 = series_in_Q(A0)
def E(fn): return sdiv(series_in_Q(lambda lam: A0(lam) * fn(lam)), Z0)
def Cov(f, g):
    return [x - y for x, y in zip(E(lambda lam: f(lam) * g(lam)), smul(E(f), E(g)))]
def Xs(lam):   # t d/dt log s_lam(1,t,t^2,..) = n(lam) + sum h t^h/(1-t^h)
    return n_of(lam) + sum((h * t ** h / (1 - t ** h) for h in hooks(lam)), RF(0))
def Ys(lam): return Xs(conj(lam))
size = lambda lam: RF(sum(lam))

# product formula for Z0:  log Z0 = -sum_d Q^d t^d / (d (1-t^d)^2)
Ld = [RF(0)] + [-(t ** d) / ((1 - t ** d) ** 2) / d for d in range(1, AMAX + 1)]
prod = [RF(1)]
for a in range(1, AMAX + 1):
    prod.append(sum((d * Ld[d] * prod[a - d] for d in range(1, a + 1)), RF(0)) / a)
check("Z^(0) = prod_k (1 - Q t^k)^k through Q^6", all(Z0[a] == prod[a] for a in range(AMAX + 1)))

Ephi = E(phi)
check("<phi> = (1-Q)/(1-t)", Ephi[0] == 1 / (1 - t) and Ephi[1] == -1 / (1 - t) and all(x.is_zero() for x in Ephi[2:]))
cX = Cov(phi, Xs)
check("Cov(phi, X) = -tQ/(1-t)^2  (no terms of degree >= 2)", cX[0].is_zero() and cX[1] == -t / (1 - t) ** 2 and all(x.is_zero() for x in cX[2:]))
cS = Cov(phi, size)
check("Cov(phi, |lam|) = -Q/(1-t)", cS[1] == -1 / (1 - t) and all(x.is_zero() for x in cS[2:]))
cY = Cov(phi, Ys)
g = lambda m: 1 / (1 - t ** m)
want = [RF(0), -t * g(1) / (1 - t)] + [t ** (a - 1) / ((1 - t ** (a - 1)) * (1 - t ** a)) for a in range(2, AMAX + 1)]
check("Cov(phi, Y)[Q^a] = t^{a-1}/((1-t^{a-1})(1-t^a)) for 2 <= a <= 6, and -t/(1-t)^2 for a = 1",
      all(cY[a] == want[a] for a in range(AMAX + 1)))

# 4. assemble: C^{(v1)}_{a,1} = -(t/(1-t)) [Q^a] Cov(phi, omega_1) with omega_1 = A*(|lam|/2 + X) + B*(|lam|/2 + Y)
for a in range(2, AMAX + 1):
    coefB = -(t / (1 - t)) * (cS[a] / 2 + cY[a])
    coefA = -(t / (1 - t)) * (cS[a] / 2 + cX[a])
    target = -(t ** a) / ((1 - t) * (1 - t ** (a - 1)) * (1 - t ** a))
    check(f"a={a}: s2^2 s3 coefficient 0, s2 s3^2 coefficient -t^a/((1-t)(1-t^(a-1))(1-t^a))", coefA.is_zero() and coefB == target)

# 5. Z^(1)/Z^(0) = -(t/(1-t)^2)(1 - Q)
Z1 = series_in_Q(A1) if AMAX <= 5 else None
parts5 = [lam for lam in parts if sum(lam) <= 5]
Z1 = [RF(0)] * (AMAX + 1)
for lam in parts5: Z1[sum(lam)] = Z1[sum(lam)] + A1(lam)
R = sdiv(Z1, Z0)
check("Z^(1)/Z^(0) = -(t/(1-t)^2)(1-Q) through Q^5", R[0] == -t / (1 - t) ** 2 and R[1] == t / (1 - t) ** 2 and all(x.is_zero() for x in R[2:6]))
print("ALL PROOF CHECKS PASSED" if ok else "SOMETHING FAILED")
