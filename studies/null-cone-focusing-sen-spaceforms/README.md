# Null-cone focusing, Sen’s logarithm and spherical space forms

The placement of one subtraction changes the coefficient of $\log s$ by a half. There is a second, quite different question about what a calculation determines. If a Maxwell field descends to the Poincaré sphere, how much of the calculation actually uses the binary icosahedral group?

## Reproduce the checks

Run `./check.sh` here on Linux with Python 3.10+, a C11 compiler with `__int128` and the address and undefined behaviour sanitisers, and Lean 4.36.0 with `leanchecker`. The script uses GNU time when available. All generated files go into a temporary directory.

* Three isolated Python runs (ordinary, optimised and warnings as errors), the optimised C build and the sanitised build must each reproduce [the same bytes](certificate.json).
* The [Lean module](lean/NullConeSenAdeCert.lean) imports only `Init.Data.Int.Basic`. The script checks the axiom report against each of the 39 theorem names, then runs `leanchecker --fresh NullConeSenAdeCert`. Both compilation and replay must use less than 250 MiB peak RSS.
* The C benchmark reads 65,536 prepared candidates 1,024 times. One check tests both a Molien row and a projector inequality, including deliberately invalid rows. The threshold is 20 million paired checks per second. This times the two predicates alone.
* Both implementations must reject 87 mutations. These cover 17 coefficient changes, 35 Molien changes, three false design degrees, 16 violations of the fidelity bound, nine altered minors and seven substitutions of a rounded result for an exact square.

## The half belongs to both terms

In [V. Chandrasekaran, *An algebraic quantization of gravity from the null cone*, v4, December 2026](https://arxiv.org/abs/2611.34924v4), the graviton and ghost term gives $53\cdot64/(45\cdot16)=212/45$. Removing the area zero mode costs one unit **before** converting $\log(b/\ell_P)$ to $\frac12\log s+O(1)$. Integrating over the band adds one. To recover the mass density one divides out the band width and includes the Jacobian proportional to $\sqrt{s_M}$.

| Reading | Edge coefficient | $c_D$ | $q=c_D/(c_D+1/2)$ | $c_M=c_D-1+1/2$ |
|---|---:|---:|---:|---:|
| $(212/45-1)/2$ | 167/90 | 257/90 | 257/302 | 106/45 |
| $212/90-1$ | 122/90 | 212/90 | 212/257 | 167/90 |

[Equation (5.97) on p. 61](https://arxiv.org/pdf/2611.34924v4#page=61) and [Figure 36 on p. 62](https://arxiv.org/pdf/2611.34924v4#page=62) agree. The [v4 source](https://arxiv.org/src/2611.34924v4) at `main.tex` line 3039 explicitly groups the subtraction. The second row tests a transcription error. It shifts the edge, diamond and mass coefficients by $-1/2$ and the ratio by $-2025/77614$. Equations (5.98), (5.99) and (5.108) fix the conversions.

[Sen, Eqs. (1.2) and (1.4)](https://arxiv.org/pdf/1205.0971#page=6) gives the uncharged four-dimensional mixed ensemble with angular momenta summed. In spin order $0,1/2,1,3/2,2$ the separate local contributions are $(4,14,-52,-233,848)/180$, with a Dirac field for spin $1/2$. Divide by two for the logarithm of area. Pure gravity keeps the last entry. The charged Kerr–Newman expression has additional terms in Sen’s Eq. (2.34).

## A finite focusing calculation

Take the determinant-one metric $H=\operatorname{diag}(2,1/2)$ in $SL(2,\mathbb R)/SO(2)$ and a tangent $V$ with
$H^{-1}V=\left(\begin{smallmatrix}a&b\\4b&-a\end{smallmatrix}\right)$.
Half the trace of its square is $a^2+4b^2$ as in [Eqs. (4.15)–(4.16)](https://arxiv.org/pdf/2611.34924v4#page=31). Put $a=x-y$, $b=y-z$ and add two positive matter weights. The resulting tridiagonal form is

$$
\Xi=(x-y)^2+4(y-z)^2+x^2+z^2,\qquad
A=\begin{pmatrix}1&-1&0\\0&2&-2\end{pmatrix},\qquad
G=A^\top A+\operatorname{diag}(1,0,1).
$$

Bareiss elimination and the tridiagonal determinant recurrence independently give leading minors $2,9,13$. Adding successive terms can only decrease the area multiplier $1/(1+\Xi)$. It bounds $e^{-\Xi}$ from above. At $(1,0,1)$ it gives $1/8$ whereas the linear approximation $1-\Xi$ gives $-6$. Along $(n,0,n)$, for $n\ge2$,

$$
\frac1{1+7n^2}\le\frac17\left(\frac1{n-1}-\frac1n\right).
$$

The ultraviolet tail beyond $N\ge1$ therefore costs at most $1/(7N)$. Expanding first loses summability. This bound concerns one discrete ray in a tangent model. The continuum construction, its operator domains and the open questions in Section 7 remain outside the calculation.

For a near-horizon cancellation test set $S=2^{52}$, $x=1+47453120/S$ and $y=1+47453146/S$. Both inputs are exactly representable. Expanding the first shear square as $(x^2+y^2)-2xy$ gives $676/S^2$ exactly. Separate binary64 products and a ties-to-even sum give $-2/S$. Lean checks the integer rounding intervals. C and Python execute the floating-point operations.

## What the Maxwell field selects

[Anonymous, *The Intrinsic Geometry of Electromagnetism is the Poincaré Homology Sphere*, November 2026](https://doi.org/10.5281/zenodo.24616012) uses a **left** action on p. 1. On the round sphere of radius $R$, $X_a(g)=g e_a/R$ obeys $X_a(hg)=hX_a(g)$ for any unit quaternion $h$. Its bracket is $(2/R)\epsilon_{abc}X_c$. The trace of each adjoint vanishes, and applying the Hodge star to the exterior derivative of the dual coframe gives $\operatorname{curl}X_a=-(2/R)X_a$.

Consequently $E+i c B=e^{2ict/R}(X_1-iX_2)$ is divergence free and null on every left quotient. The right circle flow closes by $\pi R$ whenever $-1\in\Gamma$, equivalently when the order is even. Odd cyclic groups still have closure by $2\pi R$. For a **right** quotient use inversion and transport the orientation with the frame. Keeping the original left frame would require $h e_a=e_a h$, which already fails for $i,j$.

For the [Klein series and binary triangle presentations](https://arxiv.org/pdf/math/0503542), cancel each $1-t^d$ against $1-t$ by geometric summation. Then

$$
H_\Gamma(t)=\frac{1+t^{d_3}}{(1-t^{d_1})(1-t^{d_2})},\qquad
\lim_{t\to1}(1-t)^2H_\Gamma(t)=\frac2{d_1d_2}=\frac1{|\Gamma|}.
$$

| Group | Order | $(d_1,d_2,d_3)$ | Order of $H_1$ |
|---|---:|---|---:|
| $C_n$ | $n$ | $(2,n,n)$ | $n$ |
| $BD_{2m}$, $m\ge2$ | $4m$ | $(4,2m,2m+2)$ | 4 |
| $2T$ | 24 | $(6,8,12)$ | 3 |
| $2O$ | 48 | $(8,12,18)$ | 2 |
| $2I$ | 120 | $(12,20,30)$ | 1 |

Lean checks the degree identities for arbitrary parameters. [The geometry code](src/geometry.py) also compares the series with monomial weights for $1\le n\le64$, $2\le m\le64$ and with exact trace averages for the three exceptional groups. For example $2T$ and $2I$ give the same curl and regular period, and both recover their volume factors from the pole.

Since $S^3$ is simply connected, first homology is the abelianisation of the deck group. For $\alpha^p=\beta^q=\gamma^2=\alpha\beta\gamma$, eliminating $\gamma$ leaves a relation matrix with diagonal $p-2,q-2$ and both off-diagonal entries $-2$. Its absolute determinant gives the last four entries for $(p,q)=(m,2),(3,3),(4,3),(5,3)$. Only $2I$ is perfect among the nontrivial groups.

For the 600-cell use the coordinates in John Baez, *The Icosidodecahedron*, p. 1. Add to the eight axis points and sixteen half-coordinate points the 96 signed even permutations of $(0,2,\sqrt5-1,\sqrt5+1)/4$. This gives a direct check of the [known design strength](https://arxiv.org/pdf/math/0607446#page=4). Python verifies quaternion closure. Python and C sum every even mixed monomial through the claimed degree, with reflections cancelling any odd exponent. For exponents $2a_i$ the sphere average is $\prod_i(2a_i-1)!!/(2^k(k+1)!)$ with $k=\sum_i a_i$ and $(-1)!!=1$. Lean checks the zonal moments from the orbit multiplicities in integer pairs for $\mathbb Q(\sqrt5)$.

| Group | Strength | First failed degree | Vertex average | Sphere average |
|---|---:|---:|---:|---:|
| $2T$ | 5 | 6 | 3/32 | 5/64 |
| $2O$ | 7 | 8 | 15/256 | 7/128 |
| $2I$ | 11 | 12 | 133/4096 | 132/4096 |

For $2I$ the even moments up to degree ten are $1,1/4,1/8,5/64,7/128,21/512$. The cyclic groups lie in one coordinate plane and the binary dihedral groups in the union of two orthogonal planes, up to rotation. The mixed moment of $x_1^2 x_3^2$ vanishes there, against $1/24$ on the sphere. The classification, presentations, sphere measure and geometric interpretation enter as mathematical inputs to the arithmetic proofs.

## A sharp bound and two controls

On p. 24 of the [same preprint](https://zenodo.org/records/24616012), put $D_B=\operatorname{lcm}(1,\ldots,B)$. The projector $Q_B$ keeps multiples of $D_B$. In one mode through occupation $M$ its rank is $1+\lfloor M/D_B\rfloor$. The difference from the vacuum projector has norm one as soon as $M\ge D_B$, witnessed at $D_B$, and vanishes below it.

Write $q>0$ for the vacuum weight here. Every surviving positive occupation is at least $D_B$, so its total weight $r$ satisfies $D_Br\le\mu$ for mean occupation $\mu$. Thus $F_B=q/(q+r)\ge q/(q+\mu/D_B)$. Lean proves this by induction over finite weighted lists. Of 9,216 rational tests, 144 attain equality. Weights $2/5,3/5$ on $0,6$ with $B=3$ give $\mu=18/5$ and $F_B=2/5$.

**Masses, p. 2.** With [CODATA 2022 inputs](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) fixed, rows 4 and 18 miss the electron and proton by at least 647,347 and 2,075,044 quoted standard uncertainties respectively. The electron mass itself enters $E_*=120m_ec^2/(\alpha\pi^2)$, so these ratios are descriptive. The table says its inputs were fixed before comparison.

Following [the synthetic grid in Check I](https://github.com/Foundation-0/continuum/pull/53), allow $y=(a/b)\pi^k$ with $1\le a,b\le1000$ and $-2\le k\le2$. Use $x=y$ above $E_*$ and $x=-1-y$ below. [The scan](src/controls.py) inverts the window for $E_*(1+1/x)$ with outward rational bounds on $\pi$. The relative tolerance $10357563/51099895069$ rounds the electron discrepancy outwards.

| Targets in MeV | Hits |
|---|---:|
| Displayed masses, rows 4–60 including repeats | 57/57 |
| Same list multiplied alternately by 1.1 and 0.9 | 56/57 |
| $(j^3+7)/40$ for $j=1,\ldots,190$ | 188/190 |
| Synthetic list at a tenth of the tolerance | 178/190 |
| Synthetic list with $a=b=1$ | 0/190 |

The three neutrino rows lie below this test range. A close match under this search gives little evidence for particle specificity. The controls cannot reconstruct how the original formulas were chosen.

**Transport, pp. 25–26.** Given any sequence of labels, assign each an invertible map $T_a$. The arrow $T_bT_a^{-1}$ composes by cancellation. Address and phase differences add, and the positive amplitude ratios multiply. No step uses a zero of the zeta function. The checks retain the squared amplitude ratio, shuffle twelve rational heights 128 times and also accumulate each permutation as positive gaps. All 3,072 four-address paths preserve identities, inverses and both associations.
