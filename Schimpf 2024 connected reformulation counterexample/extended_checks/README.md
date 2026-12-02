# Extended exact checks

A second, independent set of exact computations for

> Reginald Anderson, *A toric Calabi--Yau counterexample to Schimpf's connected stable pairs pole conjecture*.

These scripts do not use the Python or JavaScript implementations in the rest
of this package. They are pure Python 3 (standard library only) and work with
exact rational functions throughout. They were written in December 2026 with
Claude (Anthropic) during an audit and extension of the paper.

They cover four things:

1. **The original calculation.** The box configurations are enumerated
   directly from their definition, the localization sign is recomputed at
   individual fixed pairs, and every table of the paper is compared with the
   result.
2. **Arbitrary Calabi--Yau weights and insertions.** For tangent weights
   \((s_1,s_2,s_3)\) at \(v\) with \(s_1+s_2+s_3=0\), the connected series of
   \(\tau_1([v])\) in class \(2[C_1]+[C_2]\) is
   \[
   s_2s_3^2\,\frac{p^2}{(p-1)(p+1)^3},
   \]
   which is \(18p^2/((p-1)(p+1)^3)\) at weights \((1,2,-3)\). The insertions
   \(\tau_1([v_1])\), \(\tau_1([v_2])\) and \(\tau_1(1)\) are computed as well.
3. **The classes \(a[C_1]+b[C_2]\).** With \(t=-p\) and \(a>b\ge 1\), the
   connected series of \(\tau_1([v])\) is
   \[
   -\,s_2s_3^2\,\frac{t^{a}}{(1-t^{a})(1-t^{b})(1-t^{a-b})}
   \]
   in every class computed. For \(b=1\) and all \(a\ge 2\) this is a theorem of
   the paper, and `proof_checks.py` checks every intermediate identity of its
   proof. For \(b\ge 2\) it is a computation only, done here for
   \((a,b)=(3,2),(4,2),(4,3),(5,2),(6,2)\); the paper does not prove it.
4. **The denominator bound.** For all \(|\lambda|,|\mu|\le 4\), the
   denominators of the vertex sums \(P_{\lambda\mid\mu}\) divide a product
   of factors \(1-t^k\) with \(k\le\max(|\lambda|,|\mu|)\). This is the
   mechanism behind the theorem that all descendent series of this threefold
   in class \(a[C_1]+b[C_2]\) have poles only where \((-p)^m=1\) with
   \(m\le\max(a,b)\).

## Running

Run from this directory, for example

```console
python3 verify_paper.py
python3 proof_checks.py
```

Python 3.10 or newer is enough. No packages need to be installed.

| Script | What it checks | Runtime |
|---|---|---|
| `verify_paper.py` | Brute-force enumeration of box configurations for the eight partition pairs to order \(p^{13}\); the constants \(c_{\lambda\mid\mu}\); \(\chi_3(Q)=c_{\lambda\mid\mu}-6\lvert Q\rvert\); every entry of the tables of the paper and the factored ratios; \(Z_{a,b}\), \(F_{a,b}\); \(C_{1,1}=0\); \(C_{2,1}=18p^2/((p-1)(p+1)^3)\); the Laurent table; \(Z\) against the Gopakumar--Vafa product up to bidegree \((2,1)\). | seconds |
| `signcheck.py` | The localization sign \((-1)^{n+\lvert\lambda\rvert+\lvert\mu\rvert}\) at 294 individual fixed pairs, from the character of the virtual tangent space on the Calabi--Yau torus. | about 1 min |
| `vertex.py` | Exact two-leg vertex sums \(P_{\lambda\mid\mu}\) for arbitrary small partitions, validated against brute force for all \(\lvert\lambda\rvert,\lvert\mu\rvert\le 3\). Imported by the scripts below. | seconds |
| `gv_check.py` | \(Z_{a,b}\) against the product formula for the resolved suspended pinch point, all \(a,b\le 3\). | seconds |
| `leg_identity.py` | \(P_{\lambda\mid(1)}=P_{\lambda\mid\varnothing}\,t^{\lambda_1}\sum_i t^{\,i-1-\lambda_i}\) and the hook-length product for \(P_{\lambda\mid\varnothing}\), all partitions of size at most 5. | seconds |
| `explore.py A B` | Connected coefficients in all classes \(a[C_1]+b[C_2]\) with \(a\le A\), \(b\le B\), split into channels so that arbitrary Calabi--Yau weights and the insertions at \(v,v_1,v_2\) can be read off; checks the sum rule \((C^{v}-C^{v_1}-C^{v_2})/e=p\frac{d}{dp}\log Z\). | seconds for `3 3` |
| `general_weights.py` | Connected \(\tau_1([w])\) for \(w=v,v_1,v_2\) as polynomials in \((s_2,s_3)\), classes up to total degree 5; direct recomputation of \(C_{2,1}\) at weights \((2,5,-7)\). | about 3 min |
| `channels21.py` | The class \(2[C_1]+[C_2]\) at general weights: the three channels (coefficients of \(e\), \(s_2^2s_3\), \(s_2s_3^2\)) and the identity \(C_{2,1}=s_2s_3^2\,(A_{(2)\mid(1)}-A_{(1,1)\mid(1)})\). | seconds |
| `tables_in_t.py` | The same data as closed forms in \(t=-p\): \(P\), \(n_0\), \(\kappa\), \(A\) for the eight pairs; \(Z_{a,b}\); the aggregates \(E_{a,b}\); the three quotient coefficients; \(\log Z\) in bidegree \((2,1)\). | seconds |
| `family.py A B` | The closed form of item 3 above for all \(a\ne b\) with \(a\le A\), \(b\le B\), together with \(\tau_1([v_1])\) (same series) and \(\tau_1([v_2])\) (zero); the mirror statement for \(b>a\). | `4 4`: about 4 min; `6 2`: about 9 min |
| `proof_checks.py` | Every intermediate identity in the proof for the classes \(a[C_1]+[C_2]\): the Schur-function formulas for \(P_{\lambda\mid\varnothing}\) and \(P_{\lambda\mid(1)}\); \(A_{\lambda\mid(1)}=-\frac{t}{1-t}\varphi_\lambda A_{\lambda\mid\varnothing}\); the series \(Z^{(0)}\) and \(Z^{(1)}\); the expectation of \(\varphi\) and the three covariances; the final formula for \(a=2,\dots,6\). | about 1 min |
| `bound_check.py [N]` | Item 4 above for \(\lvert\lambda\rvert,\lvert\mu\rvert\le N\) (default 4), for \(P_{\lambda\mid\mu}\) and for \(t\,\frac{d}{dt}P_{\lambda\mid\mu}\). | seconds for `4` |

`ratfun.py` (exact polynomials and rational functions over \(\mathbb Q\)) and
`pairs_core.py` (brute-force enumeration) are helper modules.

The folder `logs/` contains the output of the runs quoted above:
`family_4_4.log` and `family_6_2.log` are the runs `family.py 4 4` and
`family.py 6 2`.

## Conventions

- The partition `lam` sits on \(C_1\), with transverse coordinates \(y,\xi\);
  `mu` sits on \(C_2\), with transverse coordinates \(x,\xi\). A box \((j,k)\)
  of `lam` means \(0\le j<\lambda_{k+1}\), as in the paper.
- The weights \((s_1,s_2,s_3)\) are the tangent weights at \(v\) of
  \(x,y,\xi\), with \(s_1+s_2+s_3=0\), and \(e=s_1s_2s_3\).
- Several scripts use \(t=-p\).
