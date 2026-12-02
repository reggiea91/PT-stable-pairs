"""General-weight data for the class 2[C1]+[C2]: the three channels and the vertex contributions."""
import sys
sys.argv = ["explore.py", "2", "1"]
from explore import *
def agg(fn):
    return aggregate({k: fn(*k) for k in pairs})
FE = agg(lambda l, m: mid(l, m, (Fr(size(l) + size(m), 2) - overlap(l, m)) * Pp(l, m) + Pp(l, m).pdp()))
print("e-channel aggregates F^E_{a,b} (weights kappa + |Q_v|):")
for k in [(1, 0), (0, 1), (1, 1), (2, 0), (2, 1)]:
    print("   F^E", k, "=", fstr(FE[k]))
print("   C^E_(2,1) =", fstr(C_E[(2, 1)]), "   C^E_(1,1) =", fstr(C_E[(1,1)]))
print("J channel: C^J_(2,1) =", fstr(C_J[(2, 1)]), "  = A_(2)|(1) - Z_01 A_(2)|0:", C_J[(2,1)] == A[((2,),(1,))] - Z[(0,1)] * A[((2,),())])
print("K channel: C^K_(2,1) =", fstr(C_K[(2, 1)]), "  = A_(1,1)|(1) - Z_01 A_(1,1)|0:", C_K[(2,1)] == A[((1,1),(1,))] - Z[(0,1)] * A[((1,1),())])
print("kappa-weighted pieces N^E = kappa P + p P' and ratio N^E/P:")
for l, m in pairs:
    kap = Fr(size(l) + size(m), 2) - overlap(l, m)
    NE = kap * Pp(l, m) + Pp(l, m).pdp()
    print(f"   {str(l):7s}|{str(m):5s} kappa={str(kap):5s}  N^E = {fstr(NE)}")
print("Z_(2,1) =", fstr(Z[(2,1)]))
br = Z[(2,1)] - Z[(1,0)]*Z[(1,1)] - Z[(2,0)]*Z[(0,1)] + Z[(1,0)]**2*Z[(0,1)]
print("[Q1^2 Q2] log Z =", fstr(br))
print("C_n(1,1) =", fstr(C_n[(1,1)]), "  C_n(2,0) =", fstr(C_n[(2,0)]), " C_n(1,0)=", fstr(C_n[(1,0)]))
for s1, s2 in [(1, 2)]:
    for w in ("v", "v1", "v2"):
        V = at_vertex(w, s1, s2)
        print(f"weights (1,2,-3), insertion at {w}: ", {k: fstr(V[k]) for k in [(1,0),(0,1),(1,1),(2,0),(2,1)]})
