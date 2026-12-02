import sys
sys.argv = ["explore.py", "4", "3"]
from explore import *
from pairs_core import asymptotic_times_koszul, chi3_of, boxes as boxes_v
from math import gcd

print("T_0-equivariant connected coefficient of tau_1([v]) written as  c20*s2^2*s3 + c11*s2*s3^2 + c02*s3^3   (s1 = -s2-s3)")
print("and of tau_1([v1]), tau_1([v2]) in the same basis\n")
def comps_v(k):
    return (-C_E[k] - C_J[k] - C_I[k], -C_E[k] - C_K[k] - 2 * C_I[k] + C_Km[k], -C_I[k] + C_Km[k])
def comps_v1(k):
    # -e C_E1 + s2 s3 (s3 C_J + s2 C_K),  -e = s2^2 s3 + s2 s3^2
    return (C_E1[k] + C_K[k], C_E1[k] + C_J[k], RF(0))
def comps_v2(k):
    # -e C_E2 + s1 s3 (s3 C_I + s1 C_K') ; s1 s3^2 = -s2 s3^2 - s3^3 ; s1^2 s3 = s2^2 s3 + 2 s2 s3^2 + s3^3
    return (C_E2[k] + C_Km[k], C_E2[k] - C_I[k] + 2 * C_Km[k], -C_I[k] + C_Km[k])

for k in sorted(C_E, key=lambda k: (k[0] + k[1], k)):
    a, b = k
    if k == (0, 0) or a + b > 5: continue
    print(f"class ({a},{b})   div={gcd(a,b)}  d={max(a,b)}")
    for nm, cf in (("[v] ", comps_v(k)), ("[v1]", comps_v1(k)), ("[v2]", comps_v2(k))):
        parts = [f"{mon}: {fstr(c)}" for mon, c in zip(("s2^2 s3", "s2 s3^2", "s3^3"), cf) if not c.is_zero()]
        print(f"   tau_1({nm}) :", " ;  ".join(parts) if parts else "0")
    print(f"   tau_1(1)  = p d/dp log Z coefficient: {fstr(C_n[k])}")

# direct cross-check of the general-weight formula in class (2,1) at weights (2,5,-7), recomputing the
# constants c_{lam|mu} from the characters rather than from the closed formula
w = (2, 5, -7); e = w[0] * w[1] * w[2]
Fd = {}
for lam, mu in pairs:
    if size(lam) > 2 or size(mu) > 1: continue
    c = chi3_of(asymptotic_times_koszul(boxes_v(lam), boxes_v(mu)), w)
    val = prefactor(lam, mu) * Pp(lam, ()) * Pp((), mu) * (c * Pp(lam, mu) + e * Pp(lam, mu).pdp())
    Fd[(size(lam), size(mu))] = Fd.get((size(lam), size(mu)), RF(0)) + val
C21 = (Fd[2, 1] - Z[0, 1] * Fd[2, 0] - Z[1, 0] * Fd[1, 1] - Z[2, 0] * Fd[0, 1] - Z[1, 1] * Fd[1, 0]
       + 2 * Z[1, 0] * Z[0, 1] * Fd[1, 0] + Z[1, 0]**2 * Fd[0, 1])
print("\ndirect recomputation at weights (2,5,-7): C_{2,1} =", fstr(C21), "   expected s2*s3^2 =", 5 * 49)
