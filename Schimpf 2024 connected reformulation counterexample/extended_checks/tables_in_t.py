"""Vertex data for the eight partition pairs and the class 2[C1]+[C2], as closed forms in t = -p."""
from fractions import Fraction as Fr
from ratfun import *
from vertex import *
t = RF(P(0, 1))
CANDS = {"t": P(0, 1), "(1-t)": P(1, -1), "(1+t)": P(1, 1), "(1+t^2)": P(1, 0, 1), "(1+t+t^2)": P(1, 1, 1), "(1-t+t^2)": P(1, -1, 1), "(1+t^4)": P(1,0,0,0,1)}
def fs(rf):
    def s(a):
        f, l = factor_known(a, CANDS)
        parts = []
        if l != [Fr(1)]: parts.append("[" + pstr(l).replace("p", "t") + "]")
        parts += [n if m == 1 else f"{n}^{m}" for n, m in f.items()]
        return " ".join(parts) if parts else "1"
    return s(rf.num) + "  /  " + s(rf.den)
pairs = [((), ()), ((1,), ()), ((), (1,)), ((1,), (1,)), ((2,), ()), ((1, 1), ()), ((2,), (1,)), ((1, 1), (1,))]
def A(l, m):
    return (-1) ** (size(l) + size(m)) * t ** n0(l, m) * P_t(l, ()) * P_t(l, m) * P_t((), m)
def kap(l, m): return Fr(size(l) + size(m), 2) - overlap(l, m)
def tdt(rf): return rf.pdp()
print("pair | P | kappa | n0 | A")
for l, m in pairs:
    print(f"{str(l):7s}|{str(m):5s}  P = {fs(P_t(l, m)):40s} kappa = {str(kap(l, m)):5s} n0 = {n0(l, m)}  A = {fs(A(l, m))}")
def agg(fn):
    out = {}
    for l, m in pairs:
        k = (size(l), size(m)); out[k] = out.get(k, RF(0)) + fn(l, m)
    return out
Z = agg(A)
E = agg(lambda l, m: A(l, m) * kap(l, m) + (-1) ** (size(l) + size(m)) * t ** n0(l, m) * P_t(l, ()) * P_t((), m) * tdt(P_t(l, m)))
for k in [(1, 0), (0, 1), (1, 1), (2, 0), (2, 1)]:
    print("Z", k, "=", fs(Z[k]), "    E", k, "=", fs(E[k]))
def conn21(F):
    return (F[2, 1] - Z[0, 1] * F[2, 0] - Z[1, 0] * F[1, 1] - Z[2, 0] * F[0, 1] - Z[1, 1] * F[1, 0]
            + 2 * Z[1, 0] * Z[0, 1] * F[1, 0] + Z[1, 0] ** 2 * F[0, 1])
U = conn21(E); 
J = {k: RF(0) for k in E}; J[2, 0] = A((2,), ()); J[2, 1] = A((2,), (1,))
K = {k: RF(0) for k in E}; K[2, 0] = A((1, 1), ()); K[2, 1] = A((1, 1), (1,))
print("U21 =", fs(U), "  CJ =", fs(conn21(J)), "  CK =", fs(conn21(K)))
print("U11 =", fs(E[1, 1] - Z[1, 0] * E[0, 1] - Z[0, 1] * E[1, 0]))
print("A(2|1) - A(11|1) =", fs(A((2,), (1,)) - A((1, 1), (1,))), "   target -t^2/((1-t)^2(1-t^2)) :", (A((2,), (1,)) - A((1, 1), (1,))) == -t**2 / ((1 - t)**2 * (1 - t**2)))
print("C21 coefficient of s2 s3^2:  -CK - U =", fs(-conn21(K) - U), " ; coefficient of s2^2 s3: -CJ - U =", fs(-conn21(J) - U))
print("log Z (2,1):", fs(Z[2, 1] - Z[1, 0] * Z[1, 1] - Z[2, 0] * Z[0, 1] + Z[1, 0] ** 2 * Z[0, 1]))
