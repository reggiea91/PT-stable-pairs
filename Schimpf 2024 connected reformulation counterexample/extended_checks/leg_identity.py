"""P_{lam|(1)} = P_{lam|0} * t^{lam_1} * sum_{i>=1} t^{i-1-lam_i}  (two-leg vertex with one box on the second leg)."""
from vertex import *
bad = 0
for n in range(0, 6):
    for lam in partitions(n):
        l = len(lam)
        s = RF(0)
        for i in range(1, l + 1):
            e = i - 1 - lam[i - 1] + (lam[0] if lam else 0)
            s = s + t ** e
        s = s + t ** (l + (lam[0] if lam else 0)) / (1 - t)      # tail i > l
        if not (P_t(lam, (1,)) == P_t(lam, ()) * s): bad += 1; print("fails", lam)
        # hook product for the one-leg vertex
        hooks = RF(1)
        conj = [sum(1 for r in lam if r > c) for c in range(lam[0])] if lam else []
        for r, row in enumerate(lam):
            for c in range(row):
                hooks = hooks * (1 - t ** (row - c + conj[c] - r - 1))
        if not (P_t(lam, ()) * hooks == RF(1)): bad += 1; print("hook fails", lam)
print("identities hold for all partitions of size <= 5:", bad == 0)
