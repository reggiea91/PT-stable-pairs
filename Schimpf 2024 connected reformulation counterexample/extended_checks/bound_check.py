"""Check of the denominator bound behind the effective-summand theorem for X (all descendent
series in class a[C1]+b[C2] have poles only where (-p)^m = 1 with m <= max(a,b)), in the case
without insertions and with one box-count insertion:

  for all partitions lam, mu with |lam|, |mu| <= NMAX, the denominators of
      P_{lam|mu}(t)   and   t d/dt P_{lam|mu}(t)
  divide a power of  prod_{k <= max(|lam|,|mu|)} (1 - t^k).

t = -p.  Usage: python3 bound_check.py [NMAX]   (default 4)
"""
import sys
from ratfun import *
from vertex import *

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 4

def one_minus_t_pow(k):
    return P(*([1] + [0] * (k - 1) + [-1]))

def den_ok(rf, kmax):
    """True if the reduced denominator of rf divides a power of prod_{k<=kmax}(1-t^k)."""
    d = trim(list(rf.den))
    prod = P(1)
    for k in range(1, kmax + 1):
        prod = pmul(prod, one_minus_t_pow(k))
    # strip from d everything it shares with prod, repeatedly
    while len(d) > 1:
        g = pgcd(d, prod)
        if len(g) <= 1:
            return False
        d, r = pdivmod(d, g)
        assert not any(r)
        d = trim(d)
    return True

bad = 0
count = 0
for a in range(NMAX + 1):
    for b in range(NMAX + 1):
        kmax = max(a, b)
        for lam in partitions(a):
            for mu in partitions(b):
                Pt = P_t(lam, mu)
                count += 1
                if kmax == 0:
                    ok = (Pt == RF(P(1)))
                else:
                    ok = den_ok(Pt, kmax) and den_ok(Pt.pdp(), kmax)
                if not ok:
                    bad += 1
                    print("FAIL", lam, mu, fstr(Pt))
print("%d pairs (|lam|,|mu| <= %d) checked; failures: %d" % (count, NMAX, bad))
print("PASS" if bad == 0 else "FAILED")
