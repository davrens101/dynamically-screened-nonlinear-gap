# Result: `DynEscGap-SNeg`

## Verdict

**(C) PARTIAL with an OPEN list**

---

## Proved Theorems (Full Coulomb $R_l, S_l$ Included)

### 1. Theorem 1 (`PROOF.md` Section 2): Universal $O(j^3)$ Breakdown of Every Normal-State Fixed Point $Z \in X_+$

Under A1–A4 of the model preprint, fix one fast positive mode $(\lambda,\Omega_j=E_*j^3)$ and finitely many fixed slow negative modes $(\nu_r,\Xi_r)$ with $S=\lambda-\sum_r\nu_r<0$. With the band constants $E,a,D$ of `PROOF.md` Eq. (1), the threshold is exactly Eqs. (6)–(9):

$$
t_{\mathrm{neg}}=\sqrt{\frac{\sum_r\nu_r\Xi_r^2}{2\pi^2|S|}},\qquad
c_1=\sqrt{\frac{2\sqrt{3}\,\zeta(3/2)\lambda}{\pi^2|S|}},\qquad
K_0=\frac{\lambda D\sqrt E}{3\pi c_1^2},
$$
$$
K_1=\frac{3\lambda D}{\sqrt\pi}\left(\frac{1}{12c_1^2}+\frac{\sqrt2\,\zeta(3/2)}{2\pi^2c_1^2}\right),\qquad
C_V=\frac{26\cdot8^{1/4}H}{9\pi^{5/2}\epsilon_b\sqrt a},
$$
$$
T_{\mathrm{coul}}=\left(\frac{8\sqrt2\,C_V\sqrt{K_1}}{\sqrt\pi D|S|}\right)^{4/3}+1,\qquad
T_0=\max\left\{t_{\mathrm{neg}},\frac{4ak_F^2}{\pi},E_p,1,C_V^2,\frac{(2+K_0)^2}{K_1^2},T_{\mathrm{coul}}\right\},\qquad
t_{\mathrm{break}}(j)=\max\{T_0,c_1 E_* j^3\}.
$$

Then for every $j \ge 1$ and every $t \ge t_{\mathrm{break}}(j)$, **no element $Z \in X_+$ satisfies $T_t Z = Z$** (including inhomogeneous or large-norm $Z \in X_+$). Consequently, the free-initialized $N_1$ normal-state domain obeys

$$
\mathcal{D}_j \subset \bigl(0,\, t_{\mathrm{break}}(j)\bigr), \qquad
k_B T_{\mathrm{lin}}(j) \le \sup \mathcal{D}_j \le t_{\mathrm{break}}(j) = O(j^3).
$$

### 2. Theorem 2 (`PROOF.md` Section 3): Exact Spectral Criterion for Bounded-Gap Onset Inside $\mathcal{D}_j$

For every $j\ge1$ and $t\in\mathcal D_j$ on the free-initialized normal branch, the bounded-gap equation $K_t\phi=\phi$ (`../dependency/main-R2.tex:133-141`) has a nonzero solution in $X$ if and only if $1\in\sigma(\mathcal L_t)$ for the compact self-adjoint Hilbert-space realization $\mathcal L_t$ (Lemma 1 of `PROOF.md`). Only the Coulomb part is asserted to be Hilbert–Schmidt. In particular, if the branch never has an eigenvalue one, $T_{\mathrm{lin}}(j)=0$ under the model definition.

---

## Numerical evidence only (`replay.py`, `replay-receipt.json`)

The full dynamic Coulomb terms are included in a float64 discretization with 160 Matsubara indices and 44 Gauss–Legendre momentum nodes up to $p=10^5$. The undamped iteration uses a $10^{-10}$ stopping tolerance. ARPACK requests the ten largest-magnitude Ritz values; the second-largest positive value *among those returned* is not a certified second eigenvalue. Parameters: $H=k_F=\epsilon_b=E_p=k_{\rm TF}=E_*=\Xi_1=1$, $m=1/2$, $j=20$.

1. For $(\lambda,\nu_1)=(0.1,0.2)$, the second returned positive Ritz value is below one at the converged samples $t=5,10,20,32,64,100,200,400$. This does not exclude a crossing at an unsampled temperature or a continuum crossing.
2. For $(\lambda,\nu_1)=(1,2)$, the second returned positive Ritz value is about $0.987227$ at $t=80$ and $1.002728$ at $t=120$. This is a numerical indication only: no continuity or crossing between those samples, continuum branch existence, or bound on $T_{\mathrm{lin}}$ follows from it. The analytic ceiling is separate, with $c_1\simeq0.957553895$ and $t_{\mathrm{break}}(20)\simeq7660.43$ for these parameters.

---

## Open questions

Existence and continuity of the continuum free-initialized normal branch in the intermediate regime, and a coupling criterion for a continuum eigenvalue-one crossing, remain open.
