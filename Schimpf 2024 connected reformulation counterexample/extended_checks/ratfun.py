"""Minimal exact arithmetic for polynomials and rational functions in one variable p over Q.
Written for the audit; no external CAS available."""
from fractions import Fraction as Fr

def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a

def padd(a, b):
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])

def pneg(a):
    return [-x for x in a]

def psub(a, b):
    return padd(a, pneg(b))

def pmul(a, b):
    if not a or not b:
        return []
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            r[i + j] += x * y
    return trim(r)

def pscale(a, c):
    return trim([x * c for x in a])

def pdivmod(a, b):
    a = [Fr(x) for x in a]
    b = trim(b)
    q = [Fr(0)] * max(len(a) - len(b) + 1, 0)
    while len(a) >= len(b) and a:
        c = a[-1] / b[-1]
        d = len(a) - len(b)
        q[d] = c
        for i, y in enumerate(b):
            a[i + d] -= c * y
        a = trim(a)
    return trim(q), a

def pgcd(a, b):
    a, b = trim(a), trim(b)
    while b:
        a, b = b, pdivmod(a, b)[1]
    if a:
        a = pscale(a, 1 / Fr(a[-1]))
    return a

def pderiv(a):
    return trim([i * a[i] for i in range(1, len(a))])

def peval(a, x):
    r = Fr(0)
    for c in reversed(a):
        r = r * x + c
    return r

def P(*coeffs):
    """polynomial from coefficients listed low degree first"""
    return trim([Fr(c) for c in coeffs])

class RF:
    """rational function num/den, kept reduced with monic denominator"""
    def __init__(self, num, den=None):
        if isinstance(num, (int, Fr)):
            num = [Fr(num)]
        num = trim([Fr(x) for x in num])
        den = [Fr(1)] if den is None else trim([Fr(x) for x in den])
        assert den, "zero denominator"
        g = pgcd(num, den) if num else den
        if g and len(g) > 1:
            num = pdivmod(num, g)[0]
            den = pdivmod(den, g)[0]
        lc = den[-1]
        self.num = pscale(num, 1 / lc)
        self.den = pscale(den, 1 / lc)
        if not self.num:
            self.den = [Fr(1)]
    @staticmethod
    def c(x):
        return x if isinstance(x, RF) else RF(x)
    def __add__(self, o):
        o = RF.c(o)
        return RF(padd(pmul(self.num, o.den), pmul(o.num, self.den)), pmul(self.den, o.den))
    __radd__ = __add__
    def __neg__(self):
        return RF(pneg(self.num), self.den)
    def __sub__(self, o):
        return self + (-RF.c(o))
    def __rsub__(self, o):
        return RF.c(o) - self
    def __mul__(self, o):
        o = RF.c(o)
        return RF(pmul(self.num, o.num), pmul(self.den, o.den))
    __rmul__ = __mul__
    def __truediv__(self, o):
        o = RF.c(o)
        return RF(pmul(self.num, o.den), pmul(self.den, o.num))
    def __rtruediv__(self, o):
        return RF.c(o) / self
    def __pow__(self, n):
        r = RF(1)
        for _ in range(n):
            r = r * self
        return r
    def __eq__(self, o):
        o = RF.c(o)
        return pmul(self.num, o.den) == pmul(o.num, self.den)
    def is_zero(self):
        return not self.num
    def pdp(self):
        """p d/dp"""
        n, d = self.num, self.den
        dn = psub(pmul(pderiv(n), d), pmul(n, pderiv(d)))
        return RF(pmul([Fr(0), Fr(1)], dn), pmul(d, d))
    def series(self, N):
        """Taylor coefficients at p=0 up to p^N (denominator must be nonzero at 0)"""
        d0 = self.den[0]
        assert d0 != 0
        out = []
        for n in range(N + 1):
            s = self.num[n] if n < len(self.num) else Fr(0)
            for k in range(1, min(n, len(self.den) - 1) + 1):
                s -= self.den[k] * out[n - k]
            out.append(s / d0)
        return out
    def laurent(self, x0, nterms=4):
        """Laurent coefficients at p=x0: returns (order_of_pole m, [c_{-m},...,])"""
        def shift(a):
            # Taylor shift p -> x0 + e
            r = []
            for c in reversed(a):
                r = padd(pmul(r, [Fr(x0), Fr(1)]), [c])
            return r
        n, d = shift(self.num), shift(self.den)
        m = 0
        while d and d[0] == 0:
            d = d[1:]; m += 1
        k = 0
        while n and n[0] == 0:
            n = n[1:]; k += 1
        ser = RF(n, d).series(nterms + m + 2) if n else [Fr(0)] * (nterms + m + 2)
        full = [Fr(0)] * k + ser   # coefficients of e^{-m + i}
        return m, full[:nterms + m]
    def __repr__(self):
        return f"({pstr(self.num)})/({pstr(self.den)})"

def pstr(a):
    if not a:
        return "0"
    out = []
    for i, c in enumerate(a):
        if c == 0:
            continue
        cs = str(c)
        if i == 0:
            out.append(cs)
        else:
            mon = "p" if i == 1 else f"p^{i}"
            if c == 1: out.append(mon)
            elif c == -1: out.append("-" + mon)
            else: out.append(cs + "*" + mon)
    return " + ".join(out).replace("+ -", "- ")

def factor_known(a, cands=None):
    """split off powers of small known factors; returns dict factor-name->mult and the leftover polynomial"""
    cands = cands or {"p": P(0, 1), "(p-1)": P(-1, 1), "(p+1)": P(1, 1), "(p^2+p+1)": P(1, 1, 1),
                      "(p^2-p+1)": P(1, -1, 1), "(p^2+1)": P(1, 0, 1), "(p^4+1)": P(1, 0, 0, 0, 1),
                      "(p^4+p^3+p^2+p+1)": P(1,1,1,1,1), "(p^4-p^3+p^2-p+1)": P(1,-1,1,-1,1)}
    res = {}
    a = trim(a)
    for name, f in cands.items():
        while len(a) > 1:
            q, r = pdivmod(a, f)
            if r:
                break
            a = q
            res[name] = res.get(name, 0) + 1
    return res, a

def fstr(rf):
    fn, ln = factor_known(rf.num)
    fd, ld = factor_known(rf.den)
    def s(f, l):
        parts = []
        if l != [Fr(1)]:
            parts.append("[" + pstr(l) + "]")
        parts += [n if m == 1 else f"{n}^{m}" for n, m in f.items()]
        return " ".join(parts) if parts else "1"
    return s(fn, ln) + "  /  " + s(fd, ld)

p = RF(P(0, 1))
