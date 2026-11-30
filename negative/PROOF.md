# Proof Packet: DynEscGap-SNeg (Fast Positive Mode vs. Fixed Slow Negative Modes, $S < 0$)

All citations `main-R2.tex:L` refer to the pinned model preprint source at `../dependency/main-R2.tex`. Throughout, we assume the fixed model parameters of Assumption A1 (`main-R2.tex:155-157`): $H, m, k_F, \epsilon_b, E_p, k_{\mathrm{TF}} > 0$, with derived constants (`main-R2.tex:58-61`, `eq:band-params`)
$$E = \frac{H k_F^2}{2m}, \qquad a = \frac{H}{4m}, \qquad D = \frac{\sqrt{2m/H}}{k_F}, \qquad N(0) = \frac{m k_F}{2\pi^2}, \tag{1}$$
density of states and dispersion (`main-R2.tex:62-65`, `eq:dos-momentum`) $\rho(y) = D\sqrt{y+E}$ and $p(y) = \sqrt{2m(y+E)/H}$ ($y \ge -E$), and the bare and screened Coulomb kernels (`main-R2.tex:91-107`, `eq:bare-A`--`eq:Sl-bounds`):
$$0 \le R_l(k,p;t) \le c_l(t) A(k,p), \qquad c_0 = 1, \qquad c_l(t) = \frac{E_p^2}{E_p^2 + (2\pi t l)^2} \le \frac{E_p^2}{4\pi^2 t^2 l^2} \quad (l \ge 1), \tag{2}$$
with $R_l(k,p;t)$ nonnegative and nonincreasing in $l \in \mathbb{N}_0$, and $0 \le S_l(k,p;t) = A(k,p) - R_l(k,p;t) \le A(k,p)$ for all $l \in \mathbb{N}_0$.

We consider the signed phonon spectrum (`main-R2.tex:109-118`, `eq:F-transfer`, Assumption A4 `main-R2.tex:169-171`) consisting of a single fast positive mode $\mathcal{P} = \{(\lambda, \Omega_j)\}$ ($\lambda > 0$, $\Omega_j = E_* j^3$ with $E_* > 0$ and $j \ge 1$) and a finite nonempty set of fixed slow negative modes $\mathcal{N} = \{(\nu_r, \Xi_r)\}_{r \in \mathcal{N}}$ ($\nu_r, \Xi_r > 0$ independent of $j$), satisfying
$$\Lambda_+ = \lambda, \qquad \Lambda_- = \sum_{r \in \mathcal{N}} \nu_r, \qquad S := \lambda - \Lambda_- < 0. \tag{3}$$
The transfer coefficients (`main-R2.tex:111-118`, `eq:F-transfer`) are $f_\Omega(l;t) = \Omega^2 / [\Omega^2 + (2\pi t l)^2]$ and
$$F_l(t) = \lambda f_{\Omega_j}(l;t) - \sum_{r \in \mathcal{N}} \nu_r f_{\Xi_r}(l;t), \qquad F_l^{\mathrm{abs}}(t) = \lambda f_{\Omega_j}(l;t) + \sum_{r \in \mathcal{N}} \nu_r f_{\Xi_r}(l;t). \tag{4}$$
Recall $x_n = 2n+1$, $\omega_n = \pi t x_n$ ($n \in \mathbb{N}_0$), $X = \ell^\infty(\mathbb{N}_0; L^\infty([-E,\infty)))$ with norm $\|Z\|_X = \sup_{n \ge 0} \operatorname{ess\,sup}_{x \ge -E} |Z_n(x)|$, and $X_+ = \{Z \in X : Z_n(x) \ge 1 \text{ a.e.}\}$ (`main-R2.tex:120`). On $X_+$, the exact full-band normal-state map $T_t$ (`main-R2.tex:121-129`, `eq:normal-map`) acts by
$$(T_t Z)_n(x) = 1 + \frac{t}{\omega_n} \sum_{q=0}^\infty \int_{-E}^\infty \rho(y)\,\frac{\omega_q Z_q(y)}{(\omega_q Z_q(y))^2 + y^2}\Bigl[F_{|n-q|}(t) - F_{n+q+1}(t) + R_{|n-q|}(k(x),p(y);t) - R_{n+q+1}(k(x),p(y);t)\Bigr]\dd y, \tag{5}$$
where $k(x) = p(x)$.

---

## Theorem 1 (High-Temperature Nonexistence of Any $X_+$ Fixed Point for $S < 0$ and $O(j^3)$ Upper Bound)

**Statement.** Define the $j$-independent constants
$$t_{\mathrm{neg}} := \sqrt{\frac{\sum_{r \in \mathcal{N}} \nu_r \Xi_r^2}{2\pi^2 |S|}}, \qquad c_1 := \sqrt{\frac{2\sqrt{3}\,\zeta(3/2)\,\lambda}{\pi^2 |S|}}, \tag{6}$$
$$K_0 := \frac{\lambda D \sqrt{E}}{3\pi c_1^2}, \qquad K_1 := \frac{3\lambda D}{\sqrt{\pi}} \left(\frac{1}{12 c_1^2} + \frac{\sqrt{2}\,\zeta(3/2)}{2\pi^2 c_1^2}\right), \qquad C_V := \frac{26 \cdot 8^{1/4} H}{9 \pi^{5/2} \epsilon_b \sqrt{a}}, \tag{7}$$
$$T_{\mathrm{coul}} := \left(\frac{8\sqrt{2}\,C_V \sqrt{K_1}}{\sqrt{\pi}\,D |S|}\right)^{4/3} + 1, \qquad T_0 := \max\left\{t_{\mathrm{neg}},\, \frac{4a k_F^2}{\pi},\, E_p,\, 1,\, C_V^2,\, \frac{(2 + K_0)^2}{K_1^2},\, T_{\mathrm{coul}}\right\}, \tag{8}$$
and for each $j \ge 1$, set
$$t_{\mathrm{break}}(j) := \max\bigl\{T_0,\, c_1 \Omega_j\bigr\} = \max\bigl\{T_0,\, c_1 E_* j^3\bigr\} < \infty. \tag{9}$$
Then for every fixed $j \ge 1$ and every temperature energy $t \ge t_{\mathrm{break}}(j)$, the normal-state map $T_t$ in (5) (with both direct and reflected dynamical Coulomb terms $R_{|n-q|}, R_{n+q+1}$ retained) has **no** fixed point $Z \in X_+$. Consequently:
1. The free-initialized $N_1$ normal sequence $Z^{(0)} \equiv 1$, $Z^{(k+1)} = T_t Z^{(k)}$ (`main-R2.tex:130-131`, Assumption A2 `main-R2.tex:159-161`) cannot converge in $X$ to any limit in $X_+$ for any $t \ge t_{\mathrm{break}}(j)$.
2. $t_{\mathrm{break}}(j) \le \max\{T_0, c_1 E_*\}\,j^3 = O(j^3)$ as $j \to \infty$.
3. Every bounded-gap linearized onset temperature (`main-R2.tex:143-149`, `eq:Tlin-def`) satisfies $k_B T_{\mathrm{lin}}(j) \le t_{\mathrm{break}}(j) \le \max\{T_0, c_1 E_*\}\,j^3 < \infty$.

### Proof of Theorem 1

Fix $j \ge 1$ and $t \ge t_{\mathrm{break}}(j)$, and suppose for contradiction that there exists a fixed point $Z = T_t Z \in X_+$. Put $M := \|Z\|_X$; since $Z \in X_+$ (`main-R2.tex:120`), we have $1 \le Z_n(x) \le M < \infty$ for all $n \ge 0$ and a.e. $x \ge -E$. For each $q \in \mathbb{N}_0$, define the positive scalar integral
$$G_q := \int_{-E}^\infty \rho(y)\,\frac{\omega_q Z_q(y)}{(\omega_q Z_q(y))^2 + y^2}\,\dd y > 0. \tag{10}$$

**Step 1 (Uniform negativity of the diagonal phonon term and pointwise upper bound on off-diagonal phonon and Coulomb coefficients).**
For every $n \ge 0$, using $f_\Omega(0; t) = 1$ and $2n+1 \ge 1$ in (4):
$$F_0(t) - F_{2n+1}(t) = \lambda \frac{(2\pi t (2n+1))^2}{\Omega_j^2 + (2\pi t (2n+1))^2} - \sum_{r \in \mathcal{N}} \nu_r \frac{(2\pi t (2n+1))^2}{\Xi_r^2 + (2\pi t (2n+1))^2}. \tag{11}$$
Because $x \mapsto x/(c + x)$ is nondecreasing on $[0,\infty)$ for $c > 0$, we have $\frac{(2\pi t (2n+1))^2}{\Omega_j^2 + (2\pi t (2n+1))^2} \le 1$ and $\frac{(2\pi t (2n+1))^2}{\Xi_r^2 + (2\pi t (2n+1))^2} \ge \frac{4\pi^2 t^2}{\Xi_r^2 + 4\pi^2 t^2} = 1 - \frac{\Xi_r^2}{\Xi_r^2 + 4\pi^2 t^2}$. Hence, using $S = \lambda - \Lambda_- = -|S| < 0$ from (3) and $t \ge t_{\mathrm{neg}}$ from (6), (8), (9):
$$F_0(t) - F_{2n+1}(t) \le \lambda - \sum_{r \in \mathcal{N}} \nu_r \left(1 - \frac{\Xi_r^2}{\Xi_r^2 + 4\pi^2 t^2}\right) \le -|S| + \frac{\sum_{r \in \mathcal{N}} \nu_r \Xi_r^2}{4\pi^2 t^2} \le -\frac{|S|}{2} < 0 \qquad (\forall n \ge 0). \tag{12}$$
For $q \ne n$, we have $1 \le |n-q| < n+q+1$. Since $l \mapsto f_{\Xi_r}(l;t)$ and $l \mapsto f_{\Omega_j}(l;t)$ are strictly decreasing on $l \ge 0$, $f_{\Xi_r}(|n-q|;t) - f_{\Xi_r}(n+q+1;t) > 0$ for every $r \in \mathcal{N}$, and therefore
$$F_{|n-q|}(t) - F_{n+q+1}(t) \le \lambda \bigl[f_{\Omega_j}(|n-q|;t) - f_{\Omega_j}(n+q+1;t)\bigr] \le \lambda f_{\Omega_j}(|n-q|;t) \qquad (q \ne n). \tag{13}$$
For the Coulomb terms in (5), `main-R2.tex:103-105` (`eq:Rl-bounds`) gives that $R_l(k,p;t)$ is nonnegative and nonincreasing in $l \in \mathbb{N}_0$, so for **all** $n, q \ge 0$ (including $q = n$):
$$0 \le R_{|n-q|}(k(x), p(y); t) - R_{n+q+1}(k(x), p(y); t) \le R_{|n-q|}(k(x), p(y); t) \le c_{|n-q|}(t) A(k(x), p(y)). \tag{14}$$

**Step 2 (A priori bound on $M = \|Z\|_X$ and decay of $Z_n$ as $n \to \infty$).**
By the scalar estimate in Lemma `lem:branch` (`main-R2.tex:300-313`), for any $w = \omega_q = \pi t x_q$ and $1 \le Z_q(y) \le M$, setting $f_{Z_q}(y) = w Z_q(y) / [(w Z_q(y))^2 + y^2]$, we have pointwise $f_{Z_q}(y) \le \min\bigl\{\frac{1}{w}, \frac{1}{2|y|}, \frac{M w}{y^2}\bigr\}$. Splitting $[-E,\infty)$ into $|y| \le w$, $w < |y| \le M w$, and $|y| > M w$ and using $\rho(y) = D\sqrt{y+E} \le D(\sqrt{E} + \sqrt{y_+})$ ($y_+ = \max(y,0)$), the $D\sqrt{E}$ contribution is at most $D\sqrt{E}(4 + \log M) \le 4 D \sqrt{E}\sqrt{M}$ (since $4 + \log M \le 4\sqrt{M}$ for $M \ge 1$) and the $D\sqrt{y_+}$ contribution is at most $D\sqrt{w}(2/3 + \sqrt{M} - 1 + 2\sqrt{M}) \le 3 D\sqrt{M w}$. Thus for all $q \ge 0$,
$$G_q \le D\bigl(4\sqrt{E} + 3\sqrt{\pi t x_q}\bigr)\sqrt{M}. \tag{15}$$
Notice first that $|F_{|n-q|}(t) - F_{n+q+1}(t)| \le F_{|n-q|}^{\mathrm{abs}}(t) = O(|n-q|^{-2})$ while $G_q = O(\sqrt{q})$, so the phonon series in (5) converges absolutely; the Coulomb series also converges absolutely by Lemma `lem:coulomb-rad`(i) (`main-R2.tex:209-211`, `eq:rad-fz`) and (2) as in `lem:branch` (`main-R2.tex:322-326`).

In (5), the $q = n$ phonon term is $\frac{t}{\omega_n}[F_0(t) - F_{2n+1}(t)]G_n \le 0$ by (10) and (12). Dropping this nonpositive term and applying (13), (14), (15), and Lemma `lem:coulomb-rad`(i) (`main-R2.tex:209-211`) yields, with $\frac{t}{\omega_n} = \frac{1}{\pi x_n}$ and $\sqrt{x_q} \le \sqrt{x_n} + \sqrt{2|n-q|}$ (`main-R2.tex:314-315`):
$$\begin{aligned}
1 \le Z_n(x) = (T_t Z)_n(x)
&\le 1 + \frac{\lambda}{\pi x_n} \sum_{q \ne n} f_{\Omega_j}(|n-q|; t) G_q + C_n(x) \\
&\le 1 + \frac{U_t^{\mathrm{off}} \sqrt{M}}{\sqrt{x_n}} + \frac{V_t M^{1/4}}{x_n},
\end{aligned} \tag{16}$$
where $C_n(x)$ denotes the total Coulomb contribution in (5), satisfying $0 \le C_n(x) \le \frac{V_t M^{1/4}}{x_n}$ a.e., with
$$A_t^{\mathrm{off}} := 2 \sum_{l=1}^\infty f_{\Omega_j}(l; t), \qquad B_t := 2 \sum_{l=1}^\infty \sqrt{l}\,f_{\Omega_j}(l; t), \tag{17}$$
$$U_t^{\mathrm{off}} := \frac{\lambda D}{\pi}\bigl[4\sqrt{E}\,A_t^{\mathrm{off}} + 3\sqrt{\pi t}\,(A_t^{\mathrm{off}} + \sqrt{2}\,B_t)\bigr], \qquad V_t := \frac{C_{\mathrm{rad}}(t)\,C_t}{\pi\sqrt{\pi t}}, \tag{18}$$
and $C_t = 1 + \frac{E_p^2}{12 t^2}$, $C_{\mathrm{rad}}(t) = \frac{8 H c(t)^{1/4}}{3\pi\epsilon_b\sqrt{a}}$ (`main-R2.tex:204,210,290`).

Taking the supremum over $n \ge 0$ and essential supremum over $x \ge -E$ in (16) gives $M \le 1 + (U_t^{\mathrm{off}} + V_t)\sqrt{M}$, which implies (cf. `main-R2.tex:330`: if $\sqrt{M} > 2(1 + U_t^{\mathrm{off}} + V_t)$ then $1 + (U_t^{\mathrm{off}} + V_t)\sqrt{M} < M/2 + M/2 = M$)
$$M \le 4\bigl(1 + U_t^{\mathrm{off}} + V_t\bigr)^2. \tag{19}$$
Now use $t \ge t_{\mathrm{break}}(j) \ge c_1 \Omega_j$ and $t \ge \max\{4a k_F^2/\pi, E_p\}$ from (8)--(9):
- Since $f_{\Omega_j}(l;t) \le \frac{\Omega_j^2}{4\pi^2 t^2 l^2}$, we have $A_t^{\mathrm{off}} \le \frac{\Omega_j^2}{2\pi^2 t^2}\sum_{l=1}^\infty l^{-2} = \frac{\Omega_j^2}{12 t^2} \le \frac{1}{12 c_1^2}$ and $B_t \le \frac{\Omega_j^2}{2\pi^2 t^2}\sum_{l=1}^\infty l^{-3/2} = \frac{\zeta(3/2)\,\Omega_j^2}{2\pi^2 t^2} \le \frac{\zeta(3/2)}{2\pi^2 c_1^2}$. Thus $U_t^{\mathrm{off}} \le K_0 + K_1 \sqrt{t}$ with $K_0, K_1$ from (7).
- Since $t \ge 4a k_F^2 / \pi$, `main-R2.tex:204` gives $c(t) = 8$; since $t \ge E_p$, $C_t \le 1 + 1/12 = 13/12$. Hence $V_t \le C_V t^{-1/2}$ with $C_V$ from (7).
- Since $t \ge T_0 \ge \max\{1, C_V^2, (2+K_0)^2/K_1^2\}$ by (8), we have $1 + K_0 + V_t \le 2 + K_0 \le K_1 \sqrt{t}$, so $1 + U_t^{\mathrm{off}} + V_t \le 2 K_1 \sqrt{t}$. By (19), $M \le 16 K_1^2 t$, whence
$$M^{1/4} \le 2 \sqrt{K_1}\,t^{1/4}, \qquad V_t M^{1/4} \le 2 C_V \sqrt{K_1}\,t^{-1/4}. \tag{20}$$

**Step 3 (Weighted $G_n/\sqrt{x_n}$ contraction vs. $n \to \infty$ asymptotics).**
Define $H_n := G_n / \sqrt{x_n}$ ($n \ge 0$). By (15), $0 < H_n \le D(4\sqrt{E} + 3\sqrt{\pi t})\sqrt{M}$ uniformly in $n$, so $H_{\max} := \sup_{q \ge 0} H_q \in (0,\infty)$.

Because $Z \in X_+$ satisfies $Z_n(x) \ge 1$ a.e. for every $n \ge 0$, multiplying $Z_n(x) - 1 \ge 0$ in (5) by $\pi x_n = \omega_n / t$ and separating the $q = n$ phonon term gives
$$0 \le \pi x_n (Z_n(x) - 1) = \bigl[F_0(t) - F_{2n+1}(t)\bigr] G_n + \sum_{q \ne n} \bigl[F_{|n-q|}(t) - F_{n+q+1}(t)\bigr] G_q + \pi x_n C_n(x). \tag{21}$$
Using (12) on the $q = n$ term, (13) and $G_q > 0$ on every $q \ne n$ term, and $C_n(x) \le V_t M^{1/4}/x_n$ from (16) on the Coulomb term:
$$\frac{|S|}{2} G_n \le \lambda \sum_{q \ne n} f_{\Omega_j}(|n-q|; t) G_q + \pi V_t M^{1/4}. \tag{22}$$
Dividing both sides by $\sqrt{x_n} \ge 1$ and substituting $G_q = \sqrt{x_q} H_q \le \sqrt{x_q} H_{\max}$, we use the weight inequality $\sqrt{x_q / x_n} \le \sqrt{1 + 2|n-q|} \le \sqrt{3|n-q|}$ for $q \ne n$ (`main-R2.tex:420`):
$$\frac{|S|}{2} H_n \le \lambda H_{\max} \sum_{q \ne n} f_{\Omega_j}(|n-q|; t)\sqrt{3|n-q|} + \pi V_t M^{1/4} \le \lambda H_{\max} \cdot 2\sum_{l=1}^\infty \frac{\Omega_j^2 \sqrt{3 l}}{4\pi^2 t^2 l^2} + \pi V_t M^{1/4}. \tag{23}$$
Since $\sum_{l=1}^\infty l^{-3/2} = \zeta(3/2)$ and $t \ge c_1 \Omega_j$ with $c_1$ in (6), the coefficient of $H_{\max}$ on the right-hand side of (23) is
$$\frac{\sqrt{3}\,\zeta(3/2)\,\lambda}{2\pi^2} \frac{\Omega_j^2}{t^2} \le \frac{\sqrt{3}\,\zeta(3/2)\,\lambda}{2\pi^2 c_1^2} = \frac{|S|}{4}. \tag{24}$$
Taking the supremum over $n \ge 0$ in (23) yields $\frac{|S|}{2} H_{\max} \le \frac{|S|}{4} H_{\max} + \pi V_t M^{1/4}$, and therefore, using (20),
$$H_{\max} \le \frac{4\pi V_t M^{1/4}}{|S|} \le \frac{8\pi C_V \sqrt{K_1}}{|S|} \, t^{-1/4}. \tag{25}$$

On the other hand, by (16), $1 \le Z_n(y) \le 1 + \delta_n$ a.e. where $\delta_n := U_t^{\mathrm{off}}\sqrt{M} x_n^{-1/2} + V_t M^{1/4} x_n^{-1} \to 0$ as $n \to \infty$ (since $M < \infty$ at fixed $t$). Pointwise for $1 \le Z_n(y) \le 1 + \delta_n$, we have $\frac{\omega_n Z_n(y)}{(\omega_n Z_n(y))^2 + y^2} \ge \frac{1}{1+\delta_n}\frac{\omega_n}{\omega_n^2 + y^2}$, so integrating against $\rho(y)\dd y$ and applying Lemma `lem:J-integral` (`main-R2.tex:184-187`, `eq:J-exact`) gives
$$H_n = \frac{G_n}{\sqrt{x_n}} \ge \frac{J(\omega_n)}{(1 + \delta_n)\sqrt{x_n}} \ge \frac{\pi D}{(1 + \delta_n)\sqrt{x_n}} \sqrt{\frac{\pi t x_n}{2}} = \frac{\pi D}{1 + \delta_n} \sqrt{\frac{\pi t}{2}}. \tag{26}$$
Letting $n \to \infty$ gives
$$H_{\max} \ge \limsup_{n \to \infty} H_n \ge \pi D \sqrt{\frac{\pi t}{2}}. \tag{27}$$
Combining (25) and (27) implies
$$\pi D \sqrt{\frac{\pi t}{2}} \le \frac{8\pi C_V \sqrt{K_1}}{|S|} \, t^{-1/4} \implies t^{3/4} \le \frac{8\sqrt{2}\,C_V \sqrt{K_1}}{\sqrt{\pi}\,D |S|} < T_{\mathrm{coul}}^{3/4} \le t^{3/4}, \tag{28}$$
which is a strict contradiction because $t \ge T_0 \ge T_{\mathrm{coul}}$ by (8)--(9). Thus no fixed point $Z \in X_+$ of $T_t$ exists for any $t \ge t_{\mathrm{break}}(j)$.

**Step 4 (Verification of items 1--3 without relying on `lem:branch`).**
For $N\ge 1$, the formula (5) also defines a continuous map on the positive box $[1/2,N]$. To see this, interpolate $Z_s=\exp((1-s)\log Z+s\log Y)$ inside the box. With $f_z(y)=\omega_q z/[(\omega_q z)^2+y^2]$, one has $|\partial_s f_{Z_{s,q}}(y)|\le f_{Z_{s,q}}(y)\|\log Z-\log Y\|_X$ and $f_z(y)\le\max\{z,z^{-1}\}f_1(y)\le\max\{N,2\}f_1(y)$. The absolute coefficient bounds $|F_{|n-q|}-F_{n+q+1}|\le 2F_{|n-q|}^{\rm abs}$ and $0\le R_{|n-q|}-R_{n+q+1}\le c_{|n-q|}(t)A$ have finite uniform weighted sums against $f_1$: use the phonon majorant at $N=1$ in `main-R2.tex:300-321` with the absolute phonon strengths and Lemma `lem:coulomb-rad`(i) at $N=1$. Thus integration along $s$ gives
$$\|T_t Z-T_t Y\|_X\le L_{t,N}\|\log Z-\log Y\|_X\le 2L_{t,N}\|Z-Y\|_X,\qquad L_{t,N}<\infty.\tag{29}$$
If the free-initialized sequence converged in $X$ to $Z\in X_+$, then all sufficiently late iterates would lie in some $[1/2,N]$. Equation (29) implies $Z=\lim_k Z^{(k+1)}=\lim_k T_t Z^{(k)}=T_t Z$, contradicting fixed-point exclusion for $t\ge t_{\rm break}(j)$. This proves item 1 for any well-defined sequence, including the iteration restricted to the model domain $X_+$. Item 2 follows from (9) and $j^3\ge1$; item 3 follows from the onset definition (`main-R2.tex:143-149`). $\square$

---

## Remark 1 (General Finite Signed Spectra with $S < 0$)
The proof of Theorem 1 uses only $\Lambda_+ = \sum_{p \in \mathcal{P}} \lambda_p$, $\Omega_{\max} := \max_{p \in \mathcal{P}} \Omega_p$, $\Lambda_- = \sum_{r \in \mathcal{N}} \nu_r$ with $S = \Lambda_+ - \Lambda_- < 0$, replacing $\lambda$ by $\Lambda_+$, $\Omega_j$ by $\Omega_{\max}$, and $\sum_{r \in \mathcal{N}} \nu_r \Xi_r^2$ in $t_{\mathrm{neg}}$. Hence for **any** finite signed spectrum (`main-R2.tex:109-118`) with $S < 0$, $T_t$ has no fixed point in $X_+$ for all $t \ge \max\{T_0, c_1 \Omega_{\max}\}$.

---

## Secondary Analysis: Behavior of $T_{\mathrm{lin}}(j)$ and Collapse Under Early Branch Breakdown

We now give the exact spectral characterization of $k_B T_{\mathrm{lin}}(j)$ (`main-R2.tex:143-149`) on the free-initialized normal-branch domain and prove what happens when the normal branch breaks before an eigenvalue crossing.

### Lemma 1 (Exact $X \leftrightarrow \mathcal{H}_t$ Spectral Equivalence on the Normal Branch)
Let $t > 0$ be any temperature at which the free-initialized $N_1$ normal branch $Z = T_t Z \in X_+$ exists (`main-R2.tex:130-131,159-161`). Let $\mathcal{H}_t = \bigoplus_{n=0}^\infty L^2([-E,\infty), \dd\mu_n)$ with $d_n(y) = [(\omega_n Z_n(y))^2 + y^2]^{-1}$, $\dd\mu_n(y) = \rho(y)d_n(y)\dd y$, and let $\mathcal{L}_t$ be the compact self-adjoint operator on $\mathcal{H}_t$ defined in Lemma `lem:hilbert-reg`(i),(ii) (`main-R2.tex:475-478`). Then:
1. $K_t(X) \subset \mathcal{H}_t$, where $K_t$ is the exact linearized pairing operator in `eq:pairing-op` (`main-R2.tex:133-141`).
2. There exists $\phi \in X \setminus \{0\}$ such that $K_t \phi = \phi$ if and only if $1 \in \operatorname{spec}(\mathcal{L}_t)$.
3. Defining the normal-branch domain
$$\mathcal{D}_j := \bigl\{t > 0 : \text{the free-initialized sequence } Z^{(0)}\equiv 1,\ Z^{(k+1)} = T_t Z^{(k)} \text{ converges in } X \text{ to } Z \in X_+\bigr\}, \tag{30}$$
we have $\mathcal{D}_j \subset (0, t_{\mathrm{break}}(j))$ by Theorem 1, and
$$k_B T_{\mathrm{lin}}(j) = \sup\bigl\{t \in \mathcal{D}_j : 1 \in \operatorname{spec}(\mathcal{L}_t)\bigr\}. \tag{31}$$

#### Proof of Lemma 1
Let $\phi \in X$ and split $K_t \phi = K_t^{\mathrm{ph}}\phi - K_t^{\mathrm{c}}\phi$ (`main-R2.tex:133-141`, `eq:pairing-op`) into its phonon and screened-Coulomb parts:
$$(K_t^{\mathrm{ph}}\phi)_n(x) = t \sum_{m=0}^\infty [F_{|n-m|}(t) + F_{n+m+1}(t)] \int_{-E}^\infty \phi_m(y)\dd\mu_m(y), \tag{32}$$
$$(K_t^{\mathrm{c}}\phi)_n(x) = t \sum_{m=0}^\infty \int_{-E}^\infty \phi_m(y)\,[S_{|n-m|}(k(x),p(y);t) + S_{n+m+1}(k(x),p(y);t)]\dd\mu_m(y). \tag{33}$$
For the phonon part (32), recall from `main-R2.tex:494` (`lem:hilbert-reg`(ii)) that $m_m(t) = \int_{-E}^\infty \dd\mu_m(y) \le C_3(t) x_m^{-1/2}$. Since the phonon list is finite, $|F_l(t)| \le F_l^{\mathrm{abs}}(t) \le C_F(t)(1+l^2)^{-1}$ (`main-R2.tex:117`). Splitting the sum in (32) into $m \le n/2$ (where $|n-m| \ge n/2$, giving $\sum_{m \le n/2} (1+(n-m)^2)^{-1} x_m^{-1/2} = O(n^{-3/2})$) and $m > n/2$ (where $x_m^{-1/2} \le x_{\lfloor n/2 \rfloor}^{-1/2} = O(x_n^{-1/2})$ and $\sum_{l=0}^\infty F_l^{\mathrm{abs}}(t) < \infty$), we obtain $|(K_t^{\mathrm{ph}}\phi)_n(x)| \le C_{\mathrm{ph}}(t)\|\phi\|_X x_n^{-1/2}$. Hence
$$\|K_t^{\mathrm{ph}}\phi\|_{\mathcal{H}_t}^2 = \sum_{n=0}^\infty \int_{-E}^\infty |(K_t^{\mathrm{ph}}\phi)_n(y)|^2 \dd\mu_n(y) \le C_{\mathrm{ph}}(t)^2 \|\phi\|_X^2 \sum_{n=0}^\infty x_n^{-1} m_n(t) \le C_{\mathrm{ph}}(t)^2 C_3(t) \|\phi\|_X^2 \sum_{n=0}^\infty x_n^{-3/2} < \infty. \tag{34}$$
For the Coulomb part (33), `main-R2.tex:106-107` (`eq:Sl-bounds`) gives $0 \le S_{|n-m|} + S_{n+m+1} \le 2 A(k(x),p(y))$, and `main-R2.tex:489` gives $\sum_{m=0}^\infty d_m(y) \le C_1(t)/(1 + p(y)^2)$. Changing variables via $\rho(y)\dd y = \frac{H}{m k_F} p^2\dd p$ (`main-R2.tex:62-64`, `eq:dos-momentum`) and substituting `eq:bare-A` (`main-R2.tex:92-96`) yields, for $k = k(x) > 0$,
$$\bigl|(K_t^{\mathrm{c}}\phi)_n(x)\bigr| \le 2t\|\phi\|_X \int_{-E}^\infty \rho(y) A(k,p(y))\left(\sum_{m=0}^\infty d_m(y)\right)\dd y \le \frac{4\pi N(0) H C_1(t) t}{\epsilon_b m k_F} \|\phi\|_X I(k), \tag{35}$$
where $I(k) := \int_0^\infty \frac{p^2}{1+p^2} \frac{1}{kp}\log\frac{k+p}{|k-p|}\dd p$. Note that for $0 < u \le 1/2$, $\log\frac{1+u}{1-u} = 2\sum_{r=0}^\infty \frac{u^{2r+1}}{2r+1} \le 3u$:
- If $0 < k \le 1$, splitting at $p = 2k$ gives $I(k) \le \int_0^2 u\log\frac{1+u}{|1-u|}\dd u + 3\int_{2k}^\infty \frac{\dd p}{1+p^2} \le C_0 < \infty$ (and at $k=0$, $A(0,p) = \frac{4\pi N(0)}{\epsilon_b p^2}$ by `main-R2.tex:96`, giving $I(0) = \pi$).
- If $k > 1$, splitting into $[0,k/2]$, $(k/2,2k)$, and $[2k,\infty)$ gives
$$I(k) \le \frac{3}{k^2}\int_0^{k/2} 1\dd p + \frac{2}{k}\int_{1/2}^2 \log\frac{1+u}{|1-u|}\dd u + 3\int_{2k}^\infty \frac{\dd p}{p^2} \le \frac{C_0'}{k}.$$
Thus $|(K_t^{\mathrm{c}}\phi)_n(x)| \le \frac{C_{\mathrm{c}}(t)\|\phi\|_X}{1+k(x)}$ uniformly in $n \ge 0$, and therefore
$$\|K_t^{\mathrm{c}}\phi\|_{\mathcal{H}_t}^2 \le C_{\mathrm{c}}(t)^2 \|\phi\|_X^2 \int_0^\infty \frac{H}{m k_F} \frac{p^2 C_1(t)}{(1+p^2)(1+p)^2}\dd p < \infty. \tag{36}$$
Combining (34) and (36) proves $K_t(X) \subset \mathcal{H}_t$, establishing item 1. Consequently, any $\phi \in X \setminus \{0\}$ with $K_t\phi = \phi$ automatically satisfies $\phi = K_t\phi \in \mathcal{H}_t$, so $\mathcal{L}_t\phi = \phi$ by Lemma `lem:hilbert-reg`(i) (`main-R2.tex:477`) and $1 \in \operatorname{spec}(\mathcal{L}_t)$. Conversely, if $1 \in \operatorname{spec}(\mathcal{L}_t)$, compactness of $\mathcal{L}_t$ (`lem:hilbert-reg`(ii), `main-R2.tex:478`) gives a nonzero eigenfunction $\phi \in \mathcal{H}_t \setminus \{0\}$ with $\mathcal{L}_t\phi = \phi$, which belongs to $X \setminus \{0\}$ and solves $K_t\phi = \phi$ by Lemma `lem:hilbert-reg`(iv) (`main-R2.tex:480`). This proves item 2, and (31) then follows directly from `eq:Tlin-def` (`main-R2.tex:143-149`). $\square$

---

### Theorem 2 (Exact Collapse of $T_{\mathrm{lin}}(j)$ Under Early Normal-Branch Breakdown, and Spectral Mechanism)
Let $\mathcal{D}_j \subset (0, t_{\mathrm{break}}(j))$ be the free-initialized normal-branch domain (30).
1. **(Collapse to $T_{\mathrm{lin}}(j) = 0$ when the normal branch breaks before an eigenvalue crossing.)** If there exists $t_{\mathrm{free}}(j) \le t_{\mathrm{break}}(j)$ such that $\mathcal{D}_j \subset (0, t_{\mathrm{free}}(j))$ and $1 \notin \operatorname{spec}(\mathcal{L}_t)$ for every $t \in \mathcal{D}_j$, then the set in (31) (equivalently `eq:Tlin-def`, `main-R2.tex:143-149`) is empty, and hence
$$T_{\mathrm{lin}}(j) = 0. \tag{37}$$
2. **(Supercritical gap-equation mechanism: $\mu_0(t) > 1 > \mu_1(t)$ across $\mathcal{D}_j$ yields $T_{\mathrm{lin}}(j) = 0$.)** By Lemma `lem:hilbert-reg`(ii) (`main-R2.tex:478`), $\mathcal{L}_t$ is compact and self-adjoint on $\mathcal{H}_t$, so its positive eigenvalues (if any) form a nonincreasing sequence $\mu_0(t) \ge \mu_1(t) \ge \cdots > 0$ converging to $0$. Because `eq:Tlin-def` requires an **exact** solution $K_t \phi = \phi$ (eigenvalue $1$), rather than $\sup\operatorname{spec}(\mathcal{L}_t) \ge 1$, if for all $t \in \mathcal{D}_j$ one has
$$\mu_0(t) > 1 \qquad\text{and}\qquad \mu_1(t) < 1 \quad (\text{or } \mathcal{L}_t \text{ has at most one positive eigenvalue}), \tag{38}$$
then $1 \notin \operatorname{spec}(\mathcal{L}_t)$ for all $t \in \mathcal{D}_j$, so $T_{\mathrm{lin}}(j) = 0$ even though $\sup\operatorname{spec}(\mathcal{L}_t) > 1$ throughout $\mathcal{D}_j$.

#### Proof of Theorem 2
By Lemma 1, $k_B T_{\mathrm{lin}}(j) = \sup\{t \in \mathcal{D}_j : 1 \in \operatorname{spec}(\mathcal{L}_t)\}$ with $\sup \emptyset = 0$ (`main-R2.tex:149`). If $1 \notin \operatorname{spec}(\mathcal{L}_t)$ for all $t \in \mathcal{D}_j$, the supremum is over $\emptyset$, giving $T_{\mathrm{lin}}(j) = 0$ (item 1). Because $\mathcal{L}_t$ is compact and self-adjoint (`main-R2.tex:478`), every nonzero element of $\operatorname{spec}(\mathcal{L}_t)$ is an eigenvalue; hence (38) implies $1 \notin \operatorname{spec}(\mathcal{L}_t)$ for all $t \in \mathcal{D}_j$, yielding item 2. $\square$

---

## Remark 2 (Numerical finite-grid diagnostics; intermediate regime open)

The floating-point replay uses 160 Matsubara indices and 44 Gauss–Legendre momentum nodes up to $p=10^5$, with both dynamic Coulomb folds retained in the discretization. It returns the positive Ritz values among the ten largest-magnitude values requested from ARPACK, not certified eigenvalue counts or ordered continuum eigenvalues. At $j=20$, for $(\lambda,\nu_1)=(0.1,0.2)$ the second returned positive Ritz value is below one at each of eight converged samples. For $(1,2)$ it is approximately $0.987227$ at $t=80$ and $1.002728$ at $t=120$. See `RESULT.md` for parameters and `replay-receipt.json` for the sampled grid. This change of sign relative to one is numerical only: the samples do not certify a crossing, a no-crossing regime, or an interval for $k_B T_{\mathrm{lin}}$.

Existence and continuity of the continuum free-initialized normal branch in the intermediate regime, and a coupling criterion for a continuum eigenvalue-one crossing, remain open.
