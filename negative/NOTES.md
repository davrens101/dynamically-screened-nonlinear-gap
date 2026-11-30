# Technical Notes: `DynEscGap-SNeg`

The explicit threshold is `PROOF.md` Eqs. (6)–(9), repeated in `RESULT.md` and evaluated by `replay.py`. The fixed-parameter terms $t_{\mathrm{neg}},T_{\mathrm{coul}},T_0,c_1$ are independent of $j$.

1. At $t\ge t_{\mathrm{neg}}$, the signed diagonal satisfies $F_0-F_{2n+1}\le-|S|/2$ uniformly in $n$. The separate condition $t\ge c_1\Omega_j$ bounds the off-diagonal coefficient in Eq. (24) by $|S|/4$.
2. Dropping the negative diagonal for an upper bound gives Eq. (16), retaining the Coulomb contribution $0\le C_n(x)\le V_t M^{1/4}/x_n$. For each hypothetical $Z\in X_+$, its norm $M=\|Z\|_X$ is finite by definition. Equations (19)–(20) bound it by $4(1+U_t^{\mathrm{off}}+V_t)^2\le16K_1^2t$. This is temperature dependent; no uniform $M<4$ bound or energy-homogeneity assumption is used.
3. Equations (25)–(28) compare an upper bound on the weighted scalar integral $\sup_n G_n/\sqrt{x_n}$ with its large-Matsubara-index lower bound. The strict contradiction uses $t\ge T_{\mathrm{coul}}$; it does not use an outgoing-energy limit or require any intermediate normal branch.

The finite-grid replay is a numerical diagnostic, not a proof of a continuum crossing or its absence.
