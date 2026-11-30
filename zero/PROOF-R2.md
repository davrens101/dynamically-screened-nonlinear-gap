# Proof of $T_{\mathrm{lin}}(j) \asymp j^4$ at Zero Net Strength ($S = 0$) -- R2

All definitions, assumptions, and auxiliary lemmas refer to the pinned model preprint source at `../dependency/main-R2.tex` (hereafter `main-R2.tex`). Throughout, we retain the exact dynamic Coulomb terms $R_l$ and $S_l$ without omission.

**Interval certification scope.** The 50-digit outward-rounded `replay.py` uses closed-form constants and no unvalidated quadrature on the proof path. It encloses the pointwise derivative-envelope integral in (14), analytic tail constants, finite-core box invariance, entry and contraction inequalities, the Schur bound, and the 16-fold refinement and eight-mode Rayleigh lower bound. The corrected R2 proof and fresh `replay-receipt-R2.json` are bound to the script by SHA-256 in `../REPLAY.md`. The finite-$j$ matrix calculation is heuristic and outside the proof.

---

## 1. Setup and Model Equations

Fix band and plasma parameters $H, m, k_F, \epsilon_b, E_p, k_{\mathrm{TF}} > 0$ per Assumption A1 (`main-R2.tex:155-157`), with derived constants
$$E = \frac{H k_F^2}{2m}, \qquad a = \frac{H}{4m}, \qquad D = \frac{\sqrt{2m/H}}{k_F}, \qquad N(0) = \frac{m k_F}{2\pi^2}, \qquad \rho(y) = D\sqrt{y+E} \quad (y \ge -E), \tag{1}$$
from `main-R2.tex:59-64` (`eq:band-params`, `eq:dos-momentum`). At temperature energy $t = k_B T > 0$, set $x_n = 2n+1$ and $\omega_n = \pi t x_n$ for $n \in \mathbb{N}_0$ (`main-R2.tex:120`).

Consider the $S = 0$ phonon spectrum under Assumption A4 (`main-R2.tex:170-172`):
$$\mathcal{P} = \{(\lambda, \Omega_j)\}, \quad \Omega_j = E_* j^3 \ (E_* > 0,\ j \ge 1); \qquad \mathcal{N} = \{(\nu_r, \Xi_r)\}_{r=1}^R, \quad \nu_r, \Xi_r > 0, \qquad S := \lambda - \sum_{r=1}^R \nu_r = 0. \tag{2}$$
Set $\nu := \sum_{r=1}^R \nu_r = \lambda$ and $M_2 := \sum_{r=1}^R \nu_r \Xi_r^2$. By `main-R2.tex:115-118` (`eq:F-transfer`), for $l \in \mathbb{N}_0$ and $t > 0$,
$$F_l(t) = \lambda f_{\Omega_j}(l; t) - \sum_{r=1}^R \nu_r f_{\Xi_r}(l; t), \qquad f_\Omega(l; t) = \frac{\Omega^2}{\Omega^2 + (2\pi t l)^2}, \tag{3}$$
so $F_0(t) = S = 0$ identically for all $t > 0$. By `main-R2.tex:96-107` (`eq:bare-A`, `eq:Rl`, `eq:Rl-bounds`, `eq:Sl-bounds`), the screened Coulomb transfers $S_l(k,p;t) = A(k,p) - R_l(k,p;t)$ satisfy
$$0 \le R_l(k,p;t) \le c_l(t) A(k,p), \qquad c_0 = 1, \qquad c_l(t) = \frac{E_p^2}{E_p^2 + (2\pi t l)^2} \le \frac{E_p^2}{4\pi^2 t^2 l^2} \quad (l \ge 1), \tag{4}$$
with $R_l$ nonincreasing in $l \in \mathbb{N}_0$, and $0 \le S_l(k,p;t) \le A(k,p)$ for all $l \in \mathbb{N}_0$.

On $X = \ell^\infty(\mathbb{N}_0; L^\infty([-E,\infty)))$ and $X_+ = \{Z \in X : Z_n(x) \ge 1 \text{ a.e.}\}$ (`main-R2.tex:120`), the normal-state map $T_t$ (`main-R2.tex:121-129`, `eq:normal-map`) is
$$(T_t Z)_n(x) = 1 + \frac{t}{\omega_n} \sum_{q=0}^\infty \int_{-E}^\infty \rho(y)\, f_{Z_q}(y; \omega_q) \Bigl[F_{|n-q|}(t) - F_{n+q+1}(t) + R_{|n-q|}(k(x),p(y);t) - R_{n+q+1}(k(x),p(y);t)\Bigr]\dd y, \tag{5}$$
where $f_z(y; w) := w z / [(w z)^2 + y^2]$ and $k(x) = p(x)$. The free-initialized normal sequence is $Z^{(0)} \equiv 1$, $Z^{(k+1)} = T_t Z^{(k)}$ (`main-R2.tex:130`, Assumption A2 at `main-R2.tex:160-162`). On any limit $Z = T_t Z \in X_+$, the linearized pairing operator $K_t$ on $X$ (`main-R2.tex:133-141`, `eq:pairing-op`) is
$$(K_t \phi)_n(x) = t \sum_{q=0}^\infty \int_{-E}^\infty \rho(y)\,\frac{\phi_q(y)}{(\omega_q Z_q(y))^2 + y^2} \Bigl[F_{|n-q|}(t) + F_{n+q+1}(t) - S_{|n-q|}(k(x),p(y);t) - S_{n+q+1}(k(x),p(y);t)\Bigr]\dd y, \tag{6}$$
and $T_{\mathrm{lin}}(j)$ is defined by `main-R2.tex:143-149` (`eq:Tlin-def`, Assumption A3 at `main-R2.tex:165-167`).

Define the $j$-dependent temperature energy scale
$$t_* := (\lambda D)^{2/3} \Omega_j^{4/3} = (\lambda D)^{2/3} E_*^{4/3} j^4, \qquad t = c\,t_* \quad (c > 0), \tag{7}$$
and the dimensionless amplitude
$$\alpha(c) := \frac{1}{4\sqrt{2}\,\pi^{3/2} c^{3/2}} = \frac{\lambda D \Omega_j^2}{4\sqrt{2}\,\pi^{3/2} t^{3/2}}. \tag{8}$$

**Why `main-R2.tex` Lemma `lem:branch`, Lemma `lem:high-t-widths`, and Theorem `thm:high-t-ceiling` do not directly apply.** Because $F_0(t) = S = 0$, the diagonal odd coefficient satisfies $F_0(t) - F_{2n+1}(t) = -F_{2n+1}(t) < 0$ for $\Omega_j > \max_r \Xi_r$ and large $t$. This violates both `eq:env-branch` (`main-R2.tex:294`) and `eq:odd-floor` (`main-R2.tex:353`), so `lem:branch`, `lem:high-t-widths`, and `thm:high-t-ceiling` cannot be invoked verbatim; we prove the corresponding normal-branch, continuity, and upper-ceiling properties directly below.

---

## 2. Asymptotic Decomposition of $T_t$ at $t = c\,t_*$

**Lemma 1 (Transfer, band-edge, and Coulomb error bounds).**
Assume $S = 0$ as in (2) and fix $c_{\mathrm{lo}} = 0.100$. For every $j$ satisfying $\Omega_j > \max_r \Xi_r$ and $t = c\,t_*$ with $c \ge c_{\mathrm{lo}}$:
1. *(Transfer matrix)* Define the $j$-independent matrix
   $$M_{n,q} := \frac{\mathbf{1}_{q \ne n}}{|n-q|^2} - \frac{1}{(n+q+1)^2} \qquad (n, q \in \mathbb{N}_0). \tag{9}$$
   Notice $M_{n,n} = -x_n^{-2} < 0$ and $M_{n,q} > 0$ for every $q \ne n$ (since $|n-q| < n+q+1$). For all $n, q \in \mathbb{N}_0$ and all $t \ge c_{\mathrm{lo}} t_*$,
   $$F_{|n-q|}(t) - F_{n+q+1}(t) = \frac{\lambda \Omega_j^2}{4\pi^2 t^2} M_{n,q}\bigl(1 + \varepsilon_{n,q}(t)\bigr), \qquad |\varepsilon_{n,q}(t)| \le \frac{\Omega_j^2}{2\pi^2 (c_{\mathrm{lo}} t_*)^2} + \frac{M_2}{\lambda \Omega_j^2} = O(j^{-2}). \tag{10}$$
   Moreover, for all $l \ge 1$ and $t \ge c_{\mathrm{lo}} t_*$,
   $$|F_l(t)| \le \frac{\lambda \Omega_j^2}{4\pi^2 t^2 l^2} \Bigl(1 + \frac{M_2}{\lambda \Omega_j^2}\Bigr). \tag{11}$$
2. *(Scalar integral scaling)* Define
   $$I_J := \int_0^\infty \frac{2 u^2}{1+u^4}\dd u = \frac{\pi}{\sqrt{2}}, \qquad g(z) := \frac{1}{I_J} \int_0^\infty \frac{2 u^2 z(u)}{z(u)^2 + u^4}\dd u \quad (z : (0,\infty) \to [1, N]), \tag{12}$$
   where for a fixed Matsubara index $q$ and width function $Z_q : [-E,\infty) \to [1, N]$, we write $z_q(u) := Z_q(\omega_q u^2)$. Then
   $$\int_{-E}^\infty \rho(y)\,f_{Z_q}(y; \omega_q)\dd y = D\sqrt{\omega_q}\,I_J\,g(z_q) + \Delta_q^{\mathrm{band}}(Z_q), \qquad 0 \le \Delta_q^{\mathrm{band}}(Z_q) \le \frac{D E^{3/2}}{\omega_q} + \frac{\pi D\sqrt{E}\,N}{2}. \tag{13}$$
   Furthermore, if $Z_q, Y_q : [-E,\infty) \to [1, N]$ satisfy $Z_q, Y_q \ge L_q \ge 1$ a.e., then
   $$|g(z_q)-g(y_q)|\le \frac{5}{3 I_J}\frac{\|Z_q-Y_q\|_{L^\infty}}{\sqrt{L_q}}. \tag{14}$$
   and $|\Delta_q^{\mathrm{band}}(Z_q) - \Delta_q^{\mathrm{band}}(Y_q)| \le \bigl(\frac{D E^{3/2}}{\omega_q} + \frac{\pi D\sqrt{E}\,N}{2}\bigr)\|Z_q - Y_q\|_{L^\infty}$.
3. *(Retarded normal Coulomb bound)* Let $C_n(x; Z)$ be the $R$-term in (5). For $t \ge \max(E_p, 4a k_F^2/\pi)$ (so $c(t) = 8$ in `main-R2.tex:204`) and $Z, Y \in [1, N]$ in $X_+$,
   $$0 \le C_n(x; Z) \le \frac{C_{\mathrm{c}} N^{1/4}}{\sqrt{t}\,x_n}, \qquad |C_n(x; Z) - C_n(x; Y)| \le \frac{C_{\mathrm{c}} N^{1/4}}{\sqrt{t}\,x_n} \sup_{q \ge 0} \|Z_q - Y_q\|_{L^\infty}, \tag{15}$$
   where $C_{\mathrm{c}} = \frac{8 H\,8^{1/4} A_0}{3\pi^2 \epsilon_b \sqrt{a\pi}}$ with $A_0 = 13/12$ is independent of $j, n, x, Z, Y$.

*Proof.*
(1) For $l \ge 1$, $f_\Omega(l; t) = \frac{\Omega^2}{4\pi^2 t^2 l^2} \bigl(1 + \frac{\Omega^2}{4\pi^2 t^2 l^2}\bigr)^{-1}$. Writing $r_+ = \frac{\Omega_j}{2\pi t}$ and $r_s = \frac{\Xi_r}{2\pi t}$, for $q = n$ we have $F_0 - F_{2n+1} = -F_{2n+1}$ with
$$F_l(t) = \frac{\lambda \Omega_j^2}{4\pi^2 t^2 l^2} \left[\frac{1}{1 + r_+^2/l^2} - \sum_{r=1}^R \frac{\nu_r \Xi_r^2}{\lambda \Omega_j^2} \frac{1}{1 + r_s^2/l^2}\right],$$
giving (11) and (10) at $q = n$ (since $r_+^2 = O(j^{-2})$ and $M_2/(\lambda\Omega_j^2) = O(j^{-6})$). For $1 \le a < b$ ($a = |n-q|$, $b = n+q+1$),
$$f_\Omega(a; t) - f_\Omega(b; t) = \frac{\Omega^2}{4\pi^2 t^2}\left(\frac{1}{a^2} - \frac{1}{b^2}\right) \frac{1}{(1 + \Omega^2/(4\pi^2 t^2 a^2))(1 + \Omega^2/(4\pi^2 t^2 b^2))}.$$
Since $(1 + r_+^2/a^2)(1 + r_+^2/b^2) \in [1, (1 + r_+^2)^2]$ and $0 \le f_{\Xi_r}(a; t) - f_{\Xi_r}(b; t) \le \frac{\Xi_r^2}{4\pi^2 t^2}(a^{-2} - b^{-2})$, subtracting the negative modes yields (10).

(2) Split $\int_{-E}^\infty = \int_{-E}^0 + \int_0^\infty$. On $[-E, 0]$, $\rho(y) \le D\sqrt{E}$ and $f_{Z_q}(y; \omega_q) \le 1/(\omega_q Z_q(y)) \le 1/\omega_q$. On $[0, \infty)$, $0 \le \rho(y) - D\sqrt{y} = D(\sqrt{y+E}-\sqrt{y}) \le D\sqrt{E}$ and $f_{Z_q}(y; \omega_q) \le \omega_q N / (\omega_q^2 + y^2)$, whose integral over $[0,\infty)$ is $\pi N/2$. In the leading integral $\int_0^\infty D\sqrt{y}\,f_{Z_q}(y; \omega_q)\dd y$, the change of variables $y = \omega_q u^2$ ($\dd y = 2\omega_q u\dd u$) produces $D\sqrt{\omega_q}\,I_J\,g(z_q)$, proving (13). For (14), differentiating $z \mapsto \frac{z}{z^2 + u^4}$ gives
$$\left|\frac{\partial}{\partial z} \frac{z}{z^2 + u^4}\right| = \frac{|u^4 - z^2|}{(z^2 + u^4)^2}.$$
For each $u$, put $v=u^2/L_q$ and $r=z/L_q\ge1$. The absolute derivative is $L_q^{-2}|v^2-r^2|/(v^2+r^2)^2$. Maximizing at fixed $v$ over $w=r^2\ge1$, the part $w\le v^2$ is decreasing, and the part $w\ge v^2$ increases up to $w=3v^2$ and then decreases (differentiate in $w$). Hence the supremum is either the value at $w=1$ or $1/(8v^2)$ when $3v^2\ge1$. For $v\le1$, the latter dominates whenever eligible, since $(1+v^2)^2-8v^2(1-v^2)=(3v^2-1)^2\ge0$. For $v\ge1$, it dominates exactly when $7v^4-10v^2-1\le0$. Thus the pointwise supremum is $H(v)=1/(8v^2)$ on $[a_*,b_*]$, where $a_*=1/\sqrt3$ and $b_*=\sqrt{(5+4\sqrt2)/7}$, and $H(v)=|v^2-1|/(1+v^2)^2$ off that interval.

Apply this bound to the derivative on the line segment between the two widths at each $u$, then integrate. The change of variable uses the fixed lower bound $L_q$, not a variable width, and gives the Lipschitz factor $I_{\rm env}/(I_J\sqrt{L_q})$, with $I_{\rm env}=\int_0^\infty\sqrt v\,H(v)\dd v$. For its closed form, put
$$B(v)=\frac{v^{3/2}}{1+v^2}-\frac12\int_0^v\frac{\sqrt s}{1+s^2}\dd s,\qquad B'(v)=\frac{\sqrt v(1-v^2)}{(1+v^2)^2}.$$
The antiderivative used in the replay is
$$\int_0^v\frac{\sqrt s}{1+s^2}\dd s=\frac12\left[\sqrt{2}\,\operatorname{atan2}(\sqrt{2v},1-v)-\frac{1}{\sqrt2}\ln\frac{1+v+\sqrt{2v}}{1+v-\sqrt{2v}}\right],$$
where the angle is in $[0,\pi)$ for finite $v\ge0$. The integral using the endpoint $w=1$ throughout is $2B(1)-B(\infty)=1+\ln(1+\sqrt2)/\sqrt2$. Replacing its contribution on $[a_*,b_*]$ gives
$$I_{\rm env}=1+\frac{\ln(1+\sqrt2)}{\sqrt2}+\frac{a_*^{-1/2}-b_*^{-1/2}}4-\bigl(2B(1)-B(a_*)-B(b_*)\bigr)<\frac53,$$
with the strict inequality verified by the outward-rounded closed-form evaluation in `replay.py`. This proves (14) for arbitrary measurable profiles. For the band remainder, $|\partial_z f_z(y;\omega_q)|=\omega_q |y^2-\omega_q^2z^2|/[(\omega_q^2z^2+y^2)^2]\le f_z(y;\omega_q)/z$. On $[1,N]$ it has the same envelope $\min\{1/\omega_q,N\omega_q/(\omega_q^2+y^2)\}$ used for (13), which gives the stated band Lipschitz bound.

(3) Since $t \ge \max(E_p, 4a k_F^2/\pi)$ gives $c(t) = 8$, `eq:Rl-bounds` (`main-R2.tex:102`) gives $0 \le R_{|n-q|} - R_{n+q+1} \le c_{|n-q|}(t) A$ for $q \ne n$ and $0 \le R_0 - R_{2n+1} \le R_0 \le c_0 A$. Applying Lemma `lem:coulomb-rad`(i) (`main-R2.tex:209-211`) with $w = \omega_q$ and summing $\sum_{q=0}^\infty c_{|n-q|}(t) x_q^{-1/2} \le 1 + 2\sum_{l=1}^\infty \frac{E_p^2}{4\pi^2 t^2 l^2} \le 1 + \frac{1}{12} = A_0$ (using $t \ge E_p$ and $\sum_{l=1}^\infty l^{-2} = \pi^2/6$, as in `main-R2.tex:376`) yields the first inequality in (15). For the second inequality, $|\partial_z f_z(y;\omega_q)| \le \sup_{\zeta \in [1, N]} f_\zeta(y;\omega_q) \le \min\{1/\omega_q, c(t) N \omega_q / (\omega_q^2 + a^2 p(y)^4)\}$, which satisfies the identical radial bound in `main-R2.tex:242-250`, proving (15). $\square$

---

## 3. Box Monotonicity Bounds for $g(z)$ and the Idealized Map $T_\infty^{(c)}$

Combining (5), (8), (10), and (13) defines the idealized ($j \to \infty$) scalar-sequence map $T_\infty^{(c)}$ on sequences $z = (z_n)_{n\ge 0} \in [1, \infty)^{\mathbb{N}_0}$:
$$(T_\infty^{(c)} z)_n := 1 + \frac{\alpha(c)}{x_n} \sum_{q=0}^\infty M_{n,q} \sqrt{x_q}\,\sqrt{z_q}, \tag{16}$$
since for a $y$-independent constant $z_q$, $g(z_q) = \sqrt{z_q}$. For measurable energy-dependent functions $Z_q : [-E,\infty) \to [L_q, U_q]$ ($1 \le L_q \le U_q$), $g(z_q)$ ranges between two explicit functions of $(L_q, U_q)$.

**Lemma 2 (Extremal bounds on $g(z)$ over $[L, U]$).**
For any $1 \le L \le U$ and any measurable $z : (0,\infty) \to [L, U]$,
$$g_{\min}(L, U) \le g(z) \le g_{\max}(L, U), \tag{17}$$
where, setting $r = \sqrt{L/U} \in (0, 1]$, $A_1^+ := \int_0^1 \frac{\sqrt{v}}{1+v^2}\dd v = \frac{\pi - 2\ln(1+\sqrt{2})}{2\sqrt{2}}$, and $A_1^- := \int_0^1 \frac{1}{\sqrt{v}(1+v^2)}\dd v = \frac{\pi + 2\ln(1+\sqrt{2})}{2\sqrt{2}}$,
$$g_{\max}(L, U) = \frac{(A_1^+ - 1)\sqrt{L} + (A_1^- + 1)\sqrt{U}}{I_J}, \qquad g_{\min}(L, U) = \frac{\sqrt{U}\int_0^r \frac{\sqrt{v}}{1+v^2}\dd v + \sqrt{L}\int_0^r \frac{1}{\sqrt{v}(1+v^2)}\dd v}{I_J}. \tag{18}$$
Moreover, for $L = 1$ and $U = 1 + \delta$ ($\delta \ge 0$), $g_{\max}(1, 1+\delta) \le 1 + \kappa_1 \delta$ where $\kappa_1 = \frac{A_1^- + 1}{2 I_J} < 0.62$ (interval-certified in `replay.py`).

*Proof.*
For fixed $u > 0$, the function $\zeta \mapsto \frac{\zeta}{\zeta^2 + u^4}$ on $[L, U]$ increases on $(0, u^2]$ and decreases on $[u^2, \infty)$.
- *Upper bound:* On $u \le \sqrt{L}$, the maximum on $[L, U]$ is at $\zeta = L$; on $u \ge \sqrt{U}$, the maximum is at $\zeta = U$; and on $\sqrt{L} < u < \sqrt{U}$, its unconstrained maximum over $\zeta > 0$ is $\frac{1}{2 u^2}$ (attained at $\zeta = u^2$). Hence
  $$I_J\,g(z) \le \int_0^{\sqrt{L}} \frac{2 u^2 L}{L^2+u^4}\dd u + \int_{\sqrt{L}}^{\sqrt{U}} \frac{2 u^2}{2 u^2}\dd u + \int_{\sqrt{U}}^\infty \frac{2 u^2 U}{U^2+u^4}\dd u.$$
  Substituting $u = \sqrt{L v}$ ($v \in (0,1)$) in the first integral gives $\sqrt{L} A_1^+$; the middle integral is $\sqrt{U} - \sqrt{L}$; substituting $u = \sqrt{U/v}$ ($v \in (0,1)$) in the third integral gives $\sqrt{U} A_1^-$. Grouping terms yields $g_{\max}(L, U)$ in (18). When $L = 1$ and $U = 1 + \delta$, note that $A_1^+ + A_1^- = \int_0^\infty \frac{\sqrt{v}}{1+v^2}\dd v = I_J$, so $g_{\max}(1, 1+\delta) = 1 + \frac{A_1^- + 1}{I_J}(\sqrt{1+\delta}-1) \le 1 + \kappa_1 \delta$ via $\sqrt{1+\delta}-1 \le \delta/2$.
- *Lower bound:* The minimum of $\zeta \mapsto \frac{\zeta}{\zeta^2 + u^4}$ on $[L, U]$ is $\min\bigl\{\frac{L}{L^2+u^4}, \frac{U}{U^2+u^4}\bigr\}$; the two endpoint values are equal at $u^4 = LU$, so the minimum equals $\frac{U}{U^2+u^4}$ for $u \le (LU)^{1/4}$ and $\frac{L}{L^2+u^4}$ for $u \ge (LU)^{1/4}$. Substituting $u = \sqrt{U v}$ on $[0, (LU)^{1/4}]$ ($v \in [0, r]$) and $u = \sqrt{L/v}$ on $[(LU)^{1/4}, \infty)$ ($v \in (0, r]$) yields $g_{\min}(L, U)$ in (18) (with closed-form antiderivatives via $s = \sqrt{r} = (L/U)^{1/4}$: $\int_0^r \frac{\sqrt{v}\pm v^{-1/2}}{1+v^2}\dd v$ evaluates to $\sqrt{2}\arctan\frac{\sqrt{2}s}{1-s^2}$ and $\frac{1}{\sqrt{2}}\ln\frac{s^2+\sqrt{2}s+1}{s^2-\sqrt{2}s+1}$). $\square$

---

## 4. Normal Branch Existence and Continuity for $t \ge 0.100\,t_*$

**Theorem 1 (Existence and continuity of the $Z \ge 1$ normal branch).**
Let $S = 0$ as in (2) and set $c_{\mathrm{lo}} = 0.100$. There exists $j_0 \ge 1$ such that for all $j \ge j_0$ and all $t \ge c_{\mathrm{lo}} t_*$:
1. The free-initialized iteration $Z^{(0)} \equiv 1$, $Z^{(k+1)} = T_t Z^{(k)}$ converges in the affine weighted Banach space defined below, and hence in $X$, to a fixed point $Z(t) = T_t Z(t) \in X_+$.
2. On any compact subinterval $[t_a, t_b] \subset [c_{\mathrm{lo}} t_*, \infty)$, the map $t \mapsto Z(t) \in X$ is continuous, and $1 \le Z_n(x; t) \le 6.6$ for a.e. $x \ge -E$ and all $n \in \mathbb{N}_0$.

*Proof.*
Cover $[c_{\mathrm{lo}}, \infty)$ by three overlapping subintervals
$$J_1 = [0.100, 0.116], \qquad J_2 = [0.114, 0.186], \qquad J_3 = [0.184, \infty), \tag{19}$$
and associate to each $J_m$ ($m = 1, 2, 3$) an explicit box $[L^{(m)}, U^{(m)}]$ of the form $L^{(m)}_n = 1$ for $n \ge 4$ and $U^{(m)}_n = 1 + C_U^{(m)} / \sqrt{x_n}$ for $n \ge 4$:
- On $J_1$: $L^{(1)}_{0..3} = (1.10, 2.02, 1.92, 1.82)$, $U^{(1)}_{0..3} = (4.16, 3.88, 3.48, 3.18)$, $C_U^{(1)} = 5.6$.
- On $J_2$: $L^{(2)}_{0..3} = (1.01, 1.48, 1.44, 1.38)$, $U^{(2)}_{0..3} = (3.40, 3.25, 2.98, 2.78)$, $C_U^{(2)} = 4.7$.
- On $J_3$: $L^{(3)}_{0..3} = (1.00, 1.00, 1.00, 1.00)$, $U^{(3)}_{0..3} = (2.15, 2.20, 2.10, 2.00)$, $C_U^{(3)} = 2.6$.

**Correct ambient space.** Let
$$X_w := \left\{u=(u_n)_{n\ge0}: u_n\in L^\infty([-E,\infty)),\ \|u\|_w := \sup_{n\ge0}\frac{\|u_n\|_{L^\infty([-E,\infty))}}{w_n}<\infty\right\},\qquad w_n := (1+0.15\mathbf1_{n=0})\left(\frac{1}{x_n}+\frac{\beta}{\sqrt{x_n}}\right),\quad \beta=0.02,$$
and let $\mathcal{A}_w := \mathbf{1}+X_w$ be the affine space with metric $d(Z,Y)=\|Z-Y\|_w$. The deviation space is a Banach space by division by the positive weights, which is an isometry to $\ell^\infty$ of the coordinate spaces. The constant sequence $\mathbf1$ belongs to $\mathcal A_w$. Each box is contained in $\mathcal A_w$ since its tail deviations are bounded by $(C_U^{(m)}/\beta) w_n$ and its head deviations are bounded. Each box is closed because weighted convergence implies coordinatewise $L^\infty$ convergence. The maximum weight is $w_0=1.173$, so
$$\|Z-Y\|_X=\sup_n\|Z_n-Y_n\|_{L^\infty}\le 1.173\|Z-Y\|_w. \tag{20}$$
This is only a continuous embedding/difference estimate; $\|\cdot\|_w$ is not a finite norm on all of $X$ and is not equivalent to the unweighted $X$ norm.

Note that $\max_{m,n} U^{(m)}_n = 4.16 < 6.6$ (and $1 + 5.6/\sqrt{9} = 2.867 < 4.16$), so $N := 5$ bounds every box element. Fix $m \in \{1, 2, 3\}$ and $c \in J_m$ ($t = c\,t_*$). Let $\alpha_{\mathrm{lo}}^{(m)} = \alpha(c_{\mathrm{lo}}^{(m)})$ and $\alpha_{\mathrm{hi}}^{(m)} = \alpha(c_{\mathrm{hi}}^{(m)})$ (with $\alpha_{\mathrm{hi}}^{(3)} := 0$). Recall $M_{n,n} = -x_n^{-2} < 0$ and $M_{n,q} > 0$ for $q \ne n$. Writing $M_{n,q}^+ = \mathbf{1}_{q\ne n} M_{n,q}$ and $M_{n,n}^- = x_n^{-2}$, we verify three properties for the idealized operator $T_\infty^{(c)}$ and then propagate them to $T_t$ via Lemma 1:
At fixed $t$, the extension of (16) to energy profiles uses $g(z_q)$ in place of $\sqrt{z_q}$, with $z_q(u)=Z_q(\omega_q u^2)$ as in (12). Its output is constant in the outgoing energy. The box and Lipschitz estimates below apply to this extension uniformly in $t$.

**Step 1 (Tail indices $n \ge 30$, analytic with interval-certified scalar inequalities).**
Let $n \ge 30$ (so $x_n \ge 61$, $L^{(m)}_n = 1$, $U^{(m)}_n = 1 + C_U^{(m)}/\sqrt{x_n}$).
- *Lower bound:* The $q=n+1$ term is positive, with $M_{n,n+1}\ge1-62^{-2}$ and $g_{\min,n+1}\ge g_{\min}(1,1+5.6/\sqrt{63})$ by monotonicity of the pointwise minimum in the admissible set. The replay gives $(1-62^{-2})g_{\min}(1,1+5.6/\sqrt{63})>0.930$, whereas the only negative term is bounded in magnitude by $x_n^{-3/2}(1+\kappa_1\cdot5.6/\sqrt{61})<0.004$. Thus $(T_\infty^{(c)}Z)_n>1+\alpha(c)(0.930\sqrt{x_n}-0.004)/x_n>1$.
- *Upper bound:* By Lemma 2, $g_{\max}(L^{(m)}_q, U^{(m)}_q) \le 1 + \kappa_1 C_U^{(m)}/\sqrt{x_q}$ for $q \ge 4$, while for $q \le 3$, $\sqrt{x_q}g_{\max,q} < 11$ (interval-certified $\le 4.9831 < 11$ across $J_1,J_2,J_3$). For $q \ge 4$ and $n \ge 30$, split $d = |n-q|$ into $1 \le d \le n$ and $d > n$: by concavity of $\sqrt{\cdot}$, $\sqrt{x_{n-d}} + \sqrt{x_{n+d}} \le 2\sqrt{x_n}$ for $1 \le d \le n$, while for $d > n$, $\sqrt{x_{n+d}} \le \sqrt{x_n} + \sqrt{2d}$ and $\sum_{d=n+1}^\infty d^{-2} \le 1/n$, $\sum_{d=n+1}^\infty d^{-3/2} \le 2/\sqrt{n}$. Hence
  $$\frac{1}{x_n} \sum_{q \ne n} M_{n,q}\sqrt{x_q}\,g_{\max,q} \le \frac{1}{\sqrt{x_n}}\left[\frac{\pi^2}{3} + \frac{1}{n} + \frac{2\sqrt{2}}{\sqrt{n x_n}} + \frac{\pi^2\kappa_1 C_U^{(m)}}{3\sqrt{x_n}} + \frac{4\cdot 11}{(n-3)^2\sqrt{x_n}}\right].$$
  The outward-rounded bounds at $n=30$ give tail upper margins $0.73/\sqrt{x_n}$ on $J_1,J_2$ and $0.96/\sqrt{x_n}$ on $J_3$. The same lower and upper bounds apply when $Z=\mathbf1$, as $g(1)=1$, $\sqrt{x_q}<11$ for $q\le3$, and the lower bound uses only $q=n,n+1$.
- *Lipschitz bound:* By (14), the weighted row bound on the profile map is
  $$\theta_n^{(m)} := \alpha_{\mathrm{lo}}^{(m)} \frac{5}{3I_J}\frac{1}{x_n w_n}\sum_{q=0}^\infty |M_{n,q}|\sqrt{x_q}\frac{w_q}{\sqrt{L_q^{(m)}}}.$$
  For $n\ge30$, $x_n w_n=1+\beta\sqrt{x_n}$ and $\sqrt{x_q}w_q/\sqrt{L_q^{(m)}}\le x_q^{-1/2}+\beta+(w_0-1-\beta)\mathbf1_{q=0}$. In the off-diagonal $x_q^{-1/2}$ sum, the pair at distance $d\le\lfloor n/2\rfloor$ is at most $(\sqrt2+1)/\sqrt{x_n}$ before multiplication by $d^{-2}$. For $d>\lfloor n/2\rfloor$, use $x_q^{-1/2}\le1$ and $2\sum_{d>\lfloor n/2\rfloor}d^{-2}\le4/(n-1)$. The $\beta$ sum contributes at most $\beta\pi^2/3$, the diagonal at most $(x_n^{-1}+\beta x_n^{-1/2})x_n^{-3/2}$, and the extra $q=0$ term at most $(w_0-1-\beta)/n^2$. The numerator bound decreases with $n$ and the denominator increases, so the replay evaluation at $n=30$ bounds all tail rows by $0.67$.

**Step 2 (Finite core indices $0 \le n \le 29$ and uniform contraction of $T_t$).**
For $0\le n\le29$, the replay uses $0\le q<400$ directly and bounds the tail analytically. With $d=q-n\ge371$, $M_{n,q}\le2x_n/d^3$ and $M_{n,q}\sqrt{x_q}\le2\sqrt2 x_n/d^{5/2}$, obtained from $M_{n,q}=d^{-2}-(d+x_n)^{-2}$. The upper tail bound for the signed value row divided by $x_n$ is $4\sqrt2/(3\cdot370^{3/2})+\kappa_1 C_U^{(m)}/370^2$; for the absolute Lipschitz sum divided by $x_n$ it is $(801^{-1/2}+\beta)4\sqrt2/(3\cdot370^{3/2})$. Outward-rounded interval arithmetic in `replay.py` and `replay-receipt-R2.json` certifies the following on each $J_m$:
- Box invariance for $T_\infty^{(c)}$: for all $0\le n\le29$ and $c\in J_m$,
  $$1 + \frac{\alpha_{\mathrm{hi}}^{(m)}}{x_n}\Bigl(\sum_q M_{n,q}^+\sqrt{x_q}g_{\min,q}-M_{n,n}^-\sqrt{x_n}g_{\max,n}\Bigr)\ge L_n^{(m)}+\eta_0,$$
  $$1 + \frac{\alpha_{\mathrm{lo}}^{(m)}}{x_n}\Bigl(\sum_q M_{n,q}^+\sqrt{x_q}g_{\max,q}-M_{n,n}^-\sqrt{x_n}g_{\min,n}\Bigr)\le U_n^{(m)}-\eta_0,$$
  with certified margins: on $J_1$, $\min(T_{\min}-L)\in[0.04348\dots,0.04349\dots]$ and $\min(U-T_{\max})\in[0.01564\dots,0.01565\dots]$; on $J_2$, $\min(T_{\min}-L)\in[0.013787\dots,0.013788\dots]>0.0137$ and $\min(U-T_{\max})\in[0.03439\dots,0.03440\dots]$; and on $J_3$, the bracket $\delta_{\min,n}^{(3)}:=x_n^{-1}(\sum_{q\ne n}M_{n,q}\sqrt{x_q}g_{\min,q}-M_{n,n}^-\sqrt{x_n}g_{\max,n})\ge\delta_{\min}^{(3)}\in[0.20441\dots,0.20442\dots]>0.204>0$ for all $0\le n\le29$, so $(T_\infty^{(c)}Z)_n\ge1+\alpha(c)\delta_{\min}^{(3)}>1=L_n^{(3)}$ for every $c\in[0.184,\infty)$, and at $c=0.184$, $U_n^{(3)}-T_{\max,n}^{(3)}\in[0.13640\dots,0.13641\dots]>0.136$. Thus $\eta_0>0.0137>0$ on $J_1,J_2$.
- First-step entry $Z^{(1)}\in[L^{(m)},U^{(m)}]$: interval-certified on $J_1,J_2$ with $Z^{(1)}_{\infty,n}(c_{\mathrm{hi}}^{(m)})\ge L_n^{(m)}+0.0349>L_n^{(m)}+0.034$ and $U_n^{(m)}-Z^{(1)}_{\infty,n}(c_{\mathrm{lo}}^{(m)})>0.264$, and on $J_3$ with $Z^{(0)}\equiv1\in[L^{(3)},U^{(3)}]$ (and $Z^{(1)}\in[L^{(3)},U^{(3)}]$ as well, margin $U^{(3)}-Z^{(1)}>0.168$).
- Weighted Lipschitz constant: the finite-core maxima are less than $0.975$, $0.86$, and $0.45$ on $J_1$, $J_2$, and $J_3$, respectively. Together with the tail bound each profile map has Lipschitz constant less than $0.975$.

Now include all finite-$j$ corrections from Lemma 1 (`(10)`, `(13)`, `(15)`). By (7), $t_*\asymp j^4$, so for all $c\ge c_{\mathrm{lo}}$, $t=c\,t_*$ satisfies:
- Transfer perturbation $|\varepsilon_{n,q}(t)|\le C_Fj^{-2}$ uniformly in $n,q$.
- Band-edge perturbation: $\frac{t}{\omega_n}\sum_{q=0}^\infty|F_{|n-q|}-F_{n+q+1}|\Delta_q^{\mathrm{band}}\le C_B\Omega_j^2t^{-2}x_n^{-1}=\alpha(c)O(t^{-1/2}x_n^{-1})=\alpha(c)O(j^{-2}x_n^{-1})$.
- Coulomb perturbation: $0\le C_n(x;Z)\le C_{\mathrm{c}}N^{1/4}t^{-1/2}x_n^{-1}=O(j^{-2}x_n^{-1})$.
- In the value rows, the transfer correction is $O(\alpha(c) j^{-2}/\sqrt{x_n})$ by the absolute row bound from Step 1 (with any finite head rows absorbed into the constant). The band correction is $O(\alpha(c)j^{-2}/x_n)$, and the nonnegative Coulomb correction is $O(j^{-2}/x_n)$. These preserve the lower margins, since Coulomb only helps and the other corrections contain $\alpha(c)$, and preserve the upper margins and free-orbit entry for sufficiently large $j$. For differences in $\|\cdot\|_w$, the transfer correction is bounded by $C_Fj^{-2}$ times the leading weighted absolute Lipschitz row bound. The band and Coulomb difference bounds in (13) and (15) cost $O(j^{-2})$ in the same metric because $x_n w_n\ge1$ and (20) bounds the unweighted difference. The total is less than $0.017$ for sufficiently large $j$.

Therefore there exists $j_0\ge1$ such that for all $j\ge j_0$, $m\in\{1,2,3\}$, and $c\in J_m$:
1. $T_t$ maps $[L^{(m)},U^{(m)}]$ into itself and is a contraction in the affine-space metric $\|Z-Y\|_w$ with constant $\le0.992<1$;
2. For $m\in\{1,2\}$, $Z^{(1)}(t)=T_t(\mathbf{1})\in[L^{(m)},U^{(m)}]$ (while for $m=3$, $Z^{(0)}\equiv\mathbf{1}\in[L^{(3)},U^{(3)}]$).

The box is nonempty and closed in the complete affine space $\mathcal A_w$, and it is mapped into itself. By the Banach fixed-point theorem, iteration from the stated entry point converges in $\|\cdot\|_w$ to a unique fixed point in the box. In $J_1,J_2$, the free iteration starts at $\mathbf{1}$ and its first iterate is in the box; in $J_3$, it starts in the box. Thus this is precisely the free-initialized sequence, and (20) implies convergence in $X$ as well.

**Step 3 (Continuity in $t$).**
Fix $j\ge j_0$ and any compact $[t_a,t_b]\subset[c_{\mathrm{lo}}t_*,\infty)$. Cover it by finitely many compact intervals inside $t_*J_1$, $t_*J_2$, and $t_*J_3\cap[t_a,t_b]$. On each subinterval, for fixed $Z\in[L^{(m)},U^{(m)}]$, `main-R2.tex:496` (specifically $|t\partial_tF_l|\le2F_l^{\mathrm{abs}}$ and $|t\partial_tR_l|\le2c_lA$ with Lemma 1 bounds) shows $t\mapsto T_tZ$ is continuous in the affine weighted metric, uniformly for $Z$ in the box (indeed locally Lipschitz in $\log t$). The parameter-dependent contraction theorem applies on the complete closed box in $\mathcal A_w$; uniform contraction factor $\le0.992$ gives continuity of the fixed point in $\|\cdot\|_w$, hence in $X$ by (20), on each piece. Because each piece's fixed point is the same free-initialized limit $\lim_{k\to\infty}T_t^k(\mathbf1)$, the limits agree on overlaps. Therefore $t\mapsto Z(t)$ is continuous on all of $[c_{\mathrm{lo}}t_*,\infty)$, with $1\le Z_n(x;t)\le\max_{m,n}U_n^{(m)}\le4.16<6.6$. $\square$

---

## 5. Upper Bound: $k_B T_{\mathrm{lin}}(j) \le c_{\mathrm{hi}} t_*$

**Theorem 2 (Schur upper bound above $c_{\mathrm{hi}}=0.30$).**
Let $S=0$ as in (2) and set $c_{\mathrm{hi}}=0.30$. For all sufficiently large $j\ge j_0$ and every $t\ge c_{\mathrm{hi}}t_*$:
1. $\|K_t\|_{X\to X}<1$ and $\|\mathcal L_t\|_{\mathcal H_t\to\mathcal H_t}<1$ (with $K_t$ and $\mathcal L_t$ including the screened Coulomb terms $S_l$).
2. $K_t\phi=\phi$ has no nonzero solution $\phi\in X$; consequently $k_BT_{\mathrm{lin}}(j)\le0.30(\lambda D)^{2/3}\Omega_j^{4/3}<\infty$.

*Proof.*
Let $t\ge c_{\mathrm{hi}}t_*$ ($j\ge j_0$ large enough that $c_{\mathrm{hi}}t_*\ge\max(\Omega_j,\max_r\Xi_r,E_p,4ak_F^2/\pi)$). By Theorem 1, the free-initialized normal branch $Z(t)\in X_+$ exists and satisfies $Z_q(y;t)\ge1$ a.e.

For any $\phi\in X$, take absolute values in (6) (`main-R2.tex:135-140`). Using $F_0(t)=0$, $0\le S_l(k,p;t)\le A(k,p)$ (`main-R2.tex:106`), and $Z_q(y)\ge1$:
$$|(K_t\phi)_n(x)|\le\|\phi\|_X\left[t\sum_{q=0}^\infty(|F_{|n-q|}(t)|+|F_{n+q+1}(t)|)\int_{-E}^\infty\rho(y)\frac{\dd y}{\omega_q^2+y^2}+2t\sum_{q=0}^\infty\int_{-E}^\infty\rho(y)\frac{A(k(x),p(y))}{\omega_q^2+y^2}\dd y\right]. \tag{21}$$
Bound the sums separately:
- *Coulomb sum:* Since $t\ge4ak_F^2/\pi$ and $\omega_q=\pi t x_q\ge\pi t$, Lemma `lem:coulomb-rad`(ii) (`main-R2.tex:214`) with $a_q(y)\equiv\omega_q$ gives
  $$2t\sum_{q=0}^\infty\int_{-E}^\infty\rho(y)\frac{A(k(x),p(y))}{\omega_q^2+y^2}\dd y\le2t\sum_{q=0}^\infty\frac{4\sqrt2H}{\epsilon_b\sqrt a}(\pi t x_q)^{-3/2}=\frac{8\sqrt2H}{\pi^{3/2}\epsilon_b\sqrt a}\left(\sum_{q=0}^\infty x_q^{-3/2}\right)t^{-1/2}=O(j^{-2}). \tag{22}$$
- *Phonon sum:* Lemma `lem:J-integral` (`main-R2.tex:184-186`) gives $J(a)=\pi D\sqrt{(\sqrt{E^2+a^2}+E)/2}\le\pi D\sqrt{(a+2E)/2}$, so
  $$\int_{-E}^\infty\rho(y)\frac{\dd y}{\omega_q^2+y^2}=\frac{J(\omega_q)}{\omega_q}\le\frac{\pi D}{\sqrt{2\omega_q}}\sqrt{1+\frac{2E}{\omega_q}}\le\frac{\pi D}{\sqrt{2\omega_q}}\left(1+\frac{E}{\pi t}\right).$$
  Multiplying the bound (11) for $l\ge1$ (while $F_0=0$) and using $\omega_q^{-1/2}=(\pi t x_q)^{-1/2}$ gives
  $$t\sum_{q=0}^\infty(|F_{|n-q|}(t)|+|F_{n+q+1}(t)|)\frac{J(\omega_q)}{\omega_q}\le\alpha(c)\left(1+\frac{M_2}{\lambda\Omega_j^2}\right)\left(1+\frac{E}{\pi t}\right)\sum_{q=0}^\infty\left(\frac{\mathbf1_{q\ne n}}{|n-q|^2}+\frac{1}{(n+q+1)^2}\right)\frac{1}{\sqrt{x_q}}. \tag{23}$$
  Since $x_q\ge1$ and each $d=|n-q|\ge1$ occurs at most twice while each $s=n+q+1\ge1$ occurs at most once, the sum is at most $3\sum_{l=1}^\infty l^{-2}=\pi^2/2$. At $c\ge0.30$, $\alpha(c)\pi^2/2\le\frac{\sqrt\pi}{8\sqrt2(0.30)^{3/2}}<0.9535<1$ (interval-certified in `replay.py`).

Combining (21)--(23), for sufficiently large $j$, $\sup_n\operatorname{ess\,sup}_x(|K_t|1)_n(x)\le0.97<1$ for all $t\ge c_{\mathrm{hi}}t_*$. Thus $\|K_t\|_{X\to X}\le0.97<1$, and Lemma `lem:hilbert-reg`(iii) (`main-R2.tex:479`) with $h_n\equiv1$ gives $\|\mathcal L_t\|_{\mathcal H_t\to\mathcal H_t}\le0.97<1$. Hence $K_t\phi=\phi$ has no nonzero solution in $X$ for these temperatures, so $k_BT_{\mathrm{lin}}(j)\le0.30t_*$ by `eq:Tlin-def` (`main-R2.tex:143-149`). $\square$

*(Remark: the additional finite-core Schur check at $c=0.18$ in `replay.py` is not used for the $c=0.30$ continuum bound.)*

---

## 6. Lower Bound: Explicit Rayleigh Witness at $t=c_{\mathrm{lo}}t_*$ and Spectral Crossing

**Theorem 3 (Lower bound above $c_{\mathrm{lo}}=0.100$ and two-sided $j^4$ scaling).**
Let $S=0$ as in (2), with $c_{\mathrm{lo}}=0.100$ and $c_{\mathrm{hi}}=0.30$. For all sufficiently large $j\ge j_0$:
1. At $t=c_{\mathrm{lo}}t_*$, $\sup\operatorname{spec}(\mathcal L_{c_{\mathrm{lo}}t_*})>1.01>1$ (with $S_l$ and $R_l$ included).
2. There exists $t_{\mathrm{crit}}\in(c_{\mathrm{lo}}t_*,c_{\mathrm{hi}}t_*)$ such that $K_{t_{\mathrm{crit}}}\phi=\phi$ has a nonzero solution $\phi\in X$ on the free-initialized normal branch $Z(t_{\mathrm{crit}})\in X_+$.
3. Consequently,
   $$0.100(\lambda D)^{2/3}E_*^{4/3}j^4<k_BT_{\mathrm{lin}}(j)\le0.30(\lambda D)^{2/3}E_*^{4/3}j^4. \tag{24}$$

*Proof.*
Let $t=c_{\mathrm{lo}}t_*$ ($c_{\mathrm{lo}}=0.100$), and let $Z(t)\in[L^{(1)},U^{(1)}]$ be the free-initialized normal branch from Theorem 1, constructed in $\mathcal A_w$ and embedded continuously in $X$ by (20). By Lemma `lem:hilbert-reg`(i) (`main-R2.tex:475-477`), $\mathcal L_t$ is self-adjoint on $\mathcal H_t=\bigoplus_{n=0}^\infty L^2([-E,\infty),\dd\mu_n)$ with $\dd\mu_n(y)=\rho(y)[(\omega_nZ_n(y))^2+y^2]^{-1}\dd y$; moreover, the proof body of Lemma `lem:hilbert-reg`(ii) (`main-R2.tex:487-498`) applies directly without `eq:env-branch` because Theorem 1 supplies $Z\ge1$ and continuity of $t\mapsto Z(t)$ in $X$, establishing compactness of $\mathcal L_t$.

**Step 1 (Controlling $Z_n(y;t)$ near the $j\to\infty$ fixed point $z^*$ on $J_1$).**
Let $z^*\in[L^{(1)},U^{(1)}]$ be the unique fixed point of the idealized $T_\infty^{(0.100)}$ in the corresponding affine scalar weighted sequence space (tail deviations are $O(x_n^{-1/2})$); the same weighted estimates prove its contraction. Let $[L^{(1,16)},U^{(1,16)}]$ denote the 16-fold interval-arithmetic refinement of the box on $0\le n<100$ (keeping the proved invariant tail $[1,1+5.6/\sqrt{x_n}]$ for $n\ge100$) under $T_\infty^{(0.100)}$ (`(16)`--`(18)`). The finite-$j$ estimates give $\|T_t z^*-T_\infty^{(0.100)}z^*\|_w=O(j^{-2})$. Since both fixed points lie in the same invariant box and the finite-$j$ contraction factor is at most $0.992$, the standard fixed-point perturbation estimate in the affine weighted metric yields
$$\|Z(t)-z^*\|_w\le\frac{1}{1-0.992}\|T_tz^*-T_\infty^{(0.100)}z^*\|_w=O(j^{-2}). \tag{25}$$
This also gives convergence in $X$ by (20), and $z^*\in[L^{(1,16)},U^{(1,16)}]$.

**Step 2 (Explicit 8-mode Rayleigh witness).**
Fix $M=8$ and choose the energy-independent trial element $\phi\in\mathcal H_t$ defined by
$$\phi_n(y)\equiv c_n:=\frac{(x_n\bar z_n)^{1/4}}{n+1}\quad(0\le n\le7),\qquad \phi_n(y)\equiv0\quad(n\ge8), \tag{26}$$
where $\bar z_n:=\frac12(L_n^{(1,16)}+U_n^{(1,16)})$ are explicit $j$-independent constants. Clearly $\phi\in X\cap\mathcal H_t$ is nonzero.

Split $\langle\phi,\mathcal L_t\phi\rangle_{\mathcal H_t}=\langle\phi,\mathcal L_t^{\mathrm{ph}}\phi\rangle_{\mathcal H_t}+\langle\phi,\mathcal L_t^{\mathrm c}\phi\rangle_{\mathcal H_t}$ (`main-R2.tex:477,487`).
- *Coulomb term:* Since $0\le S_l(k,p;t)\le A(k,p)$ (`main-R2.tex:106`) and $Z_n\ge1$, Lemma `lem:coulomb-rad`(ii) (`main-R2.tex:214`) gives
  $$|\langle\phi,\mathcal L_t^{\mathrm c}\phi\rangle_{\mathcal H_t}|\le2t\sum_{n,m=0}^7c_nc_m m_n(t)\frac{4\sqrt2H}{\epsilon_b\sqrt a}\omega_m^{-3/2}=O(t\cdot t^{-1/2}\cdot t^{-3/2})=O(t^{-1}), \tag{27}$$
  where $m_n(t)=\int\dd\mu_n$. Lemma `lem:J-integral` (`main-R2.tex:186`) and $Z_n\le4.16$ imply $m_n(t)\ge J(4.16\omega_n)/(4.16\omega_n)\ge\pi D/\sqrt{2\cdot4.16\,\omega_n}=\Omega(t^{-1/2})$ for $n\le7$. Hence
  $$\frac{|\langle\phi,\mathcal L_t^{\mathrm c}\phi\rangle|}{\|\phi\|_{\mathcal H_t}^2}=O(t^{-1/2})=O(j^{-2})\to0. \tag{28}$$
- *Phonon term:* For $n\le7$, $Z_n(y;t)\to z_n^*$ uniformly in $y$ by (25); Lemma `lem:J-integral` (`main-R2.tex:184`) gives
  $$m_n(t)=\frac{\pi D}{\sqrt{2\omega_nz_n^*}}(1+o(1))=\frac{\pi D}{\sqrt{2\pi t x_nz_n^*}}(1+o(1)) \quad(j\to\infty). \tag{29}$$
  For $n,m\le7$, $F_{|n-m|}(t)+F_{n+m+1}(t)=\frac{\lambda\Omega_j^2}{4\pi^2t^2}(\frac{\mathbf1_{m\ne n}}{|n-m|^2}+\frac{1}{(n+m+1)^2})(1+O(j^{-2}))$. Substitution into the phonon Rayleigh quotient gives
  $$\frac{\langle\phi,\mathcal L_t^{\mathrm{ph}}\phi\rangle_{\mathcal H_t}}{\|\phi\|_{\mathcal H_t}^2}\longrightarrow\frac{\alpha(0.100)\sum_{n,m=0}^7(\frac{\mathbf1_{m\ne n}}{|n-m|^2}+\frac{1}{(n+m+1)^2})\frac{c_nc_m}{\sqrt{x_nz_n^*x_mz_m^*}}}{\sum_{n=0}^7\frac{c_n^2}{\sqrt{x_nz_n^*}}}. \tag{30}$$
  Since $z_n^*\in[L_n^{(1,16)},U_n^{(1,16)}]$ and all matrix entries are nonnegative, replacing $z_n^*$ by $U_n^{(1,16)}$ in the numerator and by $L_n^{(1,16)}$ in the denominator gives a lower bound $\underline\mu_8>1.033$ on the limit (interval-certified by `replay.py` and `replay-receipt-R2.json`). Combining with (28), for sufficiently large $j$, $\sup\operatorname{spec}(\mathcal L_{c_{\mathrm{lo}}t_*})\ge\langle\phi,\mathcal L_t\phi\rangle/\|\phi\|_{\mathcal H_t}^2>1.01>1$.

**Step 3 (Norm continuity of $\widetilde{\mathcal L}_t$ and eigenvalue-one crossing).**
Fix $j\ge j_0$. By Theorem 1, $t\mapsto Z(t)$ is continuous in $X$ on $[c_{\mathrm{lo}}t_*,c_{\mathrm{hi}}t_*]$ by the continuous embedding (20), and $Z_n(y;t)\ge1$. Following `main-R2.tex:487-498` (proof body of Lemma `lem:hilbert-reg`(ii), using only continuity of $t\mapsto Z(t)$ in $X$, $Z\ge1$, $t_a>0$, and summability of $F_l^{\mathrm{abs}}$, without `eq:env-branch`), $t\mapsto\widetilde{\mathcal L}_t=U_t\mathcal L_tU_t^*$ is continuous in operator norm on $\mathcal H_0$, so $t\mapsto\sup\operatorname{spec}(\mathcal L_t)$ is continuous on this interval.

At $t=c_{\mathrm{lo}}t_*$ the supremum is $>1$ by Step 2; at $t=c_{\mathrm{hi}}t_*$ it is $<1$ by Theorem 2. The intermediate value theorem gives $t_{\mathrm{crit}}\in(c_{\mathrm{lo}}t_*,c_{\mathrm{hi}}t_*)$ with supremum $1$. Since $\mathcal L_{t_{\mathrm{crit}}}$ is compact and self-adjoint (`main-R2.tex:478` and proof body `:487-498`), $1$ is an eigenvalue with a nonzero eigenfunction $\phi\in\mathcal H_{t_{\mathrm{crit}}}$. Lemma `lem:hilbert-reg`(iv) (`main-R2.tex:480`) gives a representative in $X$ solving $K_{t_{\mathrm{crit}}}\phi=\phi$ on the free-initialized normal branch. Together with Theorem 2 this proves (24). $\square$