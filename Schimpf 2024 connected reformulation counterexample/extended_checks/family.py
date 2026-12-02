"""Test the conjectural closed form in the classes a[C1]+b[C2], a != b:
   <tau_1([v])>^conn = <tau_1([v1])>^conn = s2 s3^2 H_{a,b}(p), <tau_1([v2])>^conn = 0  for a > b >= 1,
   H_{a,b} = -t^a/((1-t^a)(1-t^b)(1-t^(a-b))), t = -p; mirror statement for b > a."""
import sys
AM, BM = int(sys.argv[1]), int(sys.argv[2])
sys.argv = ["explore.py", str(AM), str(BM)]
from explore import *
from math import gcd

def Hfun(a, b):
    """conjectural closed form for a > b >= 1:  -t^a / ((1-t^a)(1-t^b)(1-t^(a-b))),  t = -p"""
    tt = -p
    return -(tt ** a) / ((1 - tt ** a) * (1 - tt ** b) * (1 - tt ** (a - b)))

def comps_v(k):
    return (-C_E[k] - C_J[k] - C_I[k], -C_E[k] - C_K[k] - 2 * C_I[k] + C_Km[k], -C_I[k] + C_Km[k])
def comps_v1(k):
    return (C_E1[k] + C_K[k], C_E1[k] + C_J[k], RF(0))
def comps_v2(k):
    return (C_E2[k] + C_Km[k], C_E2[k] - C_I[k] + 2 * C_Km[k], -C_I[k] + C_Km[k])

allok = True
for k in sorted(C_E, key=lambda k: (k[0] + k[1], k)):
    a, b = k
    if a == 0 or b == 0: continue
    v, v1, v2 = comps_v(k), comps_v1(k), comps_v2(k)
    zero = (RF(0), RF(0), RF(0))
    if a > b:
        g = Hfun(a, b); want = ((RF(0), g, RF(0)), (RF(0), g, RF(0)), zero); desc = f"[v],[v1]: s2 s3^2 H_{a},{b};  [v2]: 0"
    elif b > a:
        g = Hfun(b, a); want = ((RF(0), -g, -g), zero, (RF(0), -g, -g)); desc = f"[v],[v2]: s1 s3^2 H_{b},{a};  [v1]: 0"
    else:
        want = None
    if want is not None:
        good = all(x == y for X, Y in zip((v, v1, v2), want) for x, y in zip(X, Y))
        allok &= good
        po, _ = pole_orders(v[1]); po.pop(0, None)
        print(f"class ({a},{b}) div={gcd(a,b)} d={max(a,b)}:  {desc}   {'CONFIRMED' if good else 'DOES NOT MATCH'}   pole orders of [v] term: {sorted(po)}")
    else:
        print(f"class ({a},{a}) div={a} d={a}:")
        for nm, cf in (("[v] ", v), ("[v1]", v1), ("[v2]", v2)):
            parts = [f"{mon}: {fstr(c)}" for mon, c in zip(("s2^2 s3", "s2 s3^2", "s3^3"), cf) if not c.is_zero()]
            print(f"      tau_1({nm}) :", " ;  ".join(parts) if parts else "0")
        print(f"      tau_1(1): {fstr(C_n[k])}")
print("closed form  -t^a/((1-t^a)(1-t^b)(1-t^(a-b)))  for a != b:", "confirmed in every class computed" if allok else "FAILED somewhere")
