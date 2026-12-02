"""Z from the vertex computation against the known product formula for the resolved suspended pinch point
   Z = prod_{k>=1} (1-(-p)^k Q1)^k (1-(-p)^k Q2)^k / (1-(-p)^k Q1 Q2)^k ,  through bidegree (3,3)."""
import sys
sys.argv = ["explore.py", "3", "3"]
from explore import *
def g(d):
    tt = (-p) ** d
    return -tt / (1 - tt) ** 2
L = {}
for d in range(1, 4):
    L[(d, 0)] = g(d) / d; L[(0, d)] = g(d) / d; L[(d, d)] = -g(d) / d
ZG = {(0, 0): RF(1)}
for a in range(4):
    for b in range(4):
        if (a, b) == (0, 0): continue
        s = RF(0)
        for (a2, b2), l in L.items():
            if a2 <= a and b2 <= b:
                s = s + (a2 if a > 0 else b2) * l * ZG[(a - a2, b - b2)]
        ZG[(a, b)] = s / (a if a > 0 else b)
bad = [k for k in ZG if not (Z[k] == ZG[k])]
print("vertex Z_{a,b} equals the product formula for all a,b <= 3:", not bad, bad)
