# PC-011951: Exact Obstructions, Diophantine Classification, and Two-Loop Lifting of Flat Directions in Perturbative Nonsupersymmetric CFTs

**Claim type:** `partial_result`

## 1. Scope and Status

The full open question asks whether a single local, unitary, interacting conformal field theory with no supersymmetry can possess an exact continuous family of Poincaré-invariant ground states at zero temperature at fixed finite microscopic couplings, after quotienting by continuous internal symmetries (see [1, 2, 3]; for the minimal supersymmetric mechanism via discrete $\mathbb{Z}_2$ $R$-symmetry in 3d $\mathcal{N}=1$ SCFTs see [14], and for large-$N$ approximate flat directions see [15, 16]). This question remains **open** in full non-perturbative generality (in particular, strongly coupled CFTs without a small coupling or $\varepsilon$ expansion are not ruled out here).

This note establishes a **partial result** consisting of five self-contained, rigorously verified analytical results covering (i) a complete audit and two-loop disqualification of the supplied one-loop Coleman–Weinberg diagnostic dataset (12,288 records), (ii) a complete Diophantine classification and two-loop lifting proof for the $x$-axis flat-direction ansatz ($\tilde\lambda_x = 0$, $\tilde g > 0$) of the $O(N_y)$-generalized scalar–Yukawa family in $d = 4 - \varepsilon$ (alongside an explicit verified mixed-ray one-loop witness at $(N_W, N_y) = (16, 2)$) together with coordinate-axis uniqueness of the supersymmetric point (and the formal-continuation diagonal flat branch at $N_\psi = 1/16$) in the generalized real $ABC$ model, (iii) an all-orders perturbative decoupling theorem for purely scalar fixed points in $d = 4 - \varepsilon$ extending Rychkov–Stergiou [6], (iv) a general one-loop gauge–Yukawa–scalar supertrace identity, a purely bosonic gauge–scalar one-loop decoupling theorem in $d = 4 - \varepsilon$, and a quantitative verification check of the Litim–Mojaza–Sannino stability result [9] (Sec. 3.2) for the Litim–Sannino four-dimensional UV fixed point [8], and (v) exact finite-$N$ vacuum-lifting formulas, curvature ratios, and a normalization audit relative to Section 3.5 of [2] built on the known $O(N)\times O(N)$ biconical ($MN$-model) fixed point and positivity analysis of Osborn–Stergiou [17] (`arXiv:1707.06165v7`, Eq. (5.100) with $n = 2$ and Sec. 5.2.2).

All algebraic derivations, symbolic two-loop $\beta$-functions, combinatorial diagram bounds, Diophantine checks, and outward-rounded `flint.arb`/`Decimal` numerical enclosures are reproduced by [verify.sh](verify.sh) and [verify.py](verify.py) using only the scrubbed local archive [data/audited_samples.json.gz](data/audited_samples.json.gz).

---

## 2. Theorem 1 — Complete Audit and Two-Loop Disqualification of the One-Loop Diagnostic

### 2.1 Model and Data Audit

The diagnostic script models two real scalars $(x, y)$ with classical potential
$$V_0(x, y) = \frac{\lambda_x}{4} x^4 + \frac{g}{2} x^2 y^2 + \frac{\lambda_y}{4} y^4$$
(with $\lambda_x = \lambda_y = 0$ omitted from the tree-level formula and $\lambda_x$ introduced only via a single local counterterm) coupled to $n \in \{1, 2, 3, 4, 5, 6\}$ four-dimensional Dirac fermions ($N_W = 4n$ two-component spinor degrees of freedom) via a real Yukawa interaction $h x \sum_{a=1}^n \bar\psi_a \psi_a$. Along the classical ray $y = 0$, the background-dependent squared masses are $m_x^2 = 0$, $m_y^2 = g x^2$, and $m_\psi^2 = h^2 x^2$, so the $\overline{\mathrm{MS}}$ one-loop Coleman–Weinberg potential [4] at $\mu = 1$ is
$$V_1(x) = \frac{x^4}{64\pi^2}\left[g^2\Bigl(\ln(g x^2) - \frac{3}{2}\Bigr) - 4 n h^4\Bigl(\ln(h^2 x^2) - \frac{3}{2}\Bigr)\right].$$
Subtracting a single quartic counterterm $c_{\mathrm{ct}} x^4$ fixed by $V_1(1) = c_{\mathrm{ct}}$ gives the exact identity
$$V_1(x) - c_{\mathrm{ct}} x^4 = \frac{g^2 - 4nh^4}{64\pi^2}\, x^4 \ln(x^2) = 2\,\mathrm{logcoef}\cdot x^4 \ln x.$$

The archived dataset `data/audited_samples.json.gz` contains all $6 \times 2048 = 12{,}288$ parameter points: $n \in \{1,\dots,6\}$, $g_m = 10^{-3 + 2m/63}$ ($m = 0,\dots,63$), and $h = (g^2/(4n))^{1/4}(1 + 10^{-3} k)$ ($k = -16,\dots,15$). Independent verification in `verify.py` establishes:

1. **Exact reproduction:** All six numerical columns (`g`, `h`, `logcoef`, `counterterm`, `residual`, `max_lift`) match the defining formulas to `0.0` maximum absolute error across all 12,288 rows.
2. **Factor-of-2 convention note:** The reported quantity `logcoef` $= (g^2 - 4nh^4)/(64\pi^2)$ is the coefficient of $x^4 \ln(x^2)$, i.e., **half** the coefficient of $x^4 \ln x$.
3. **Exact residual structure:** On the $6 \times 64 = 384$ supertrace-cancellation rows ($k = 0$), $V_1(x) - c_{\mathrm{ct}} x^4 \equiv 0$ identically; the reported residuals lie strictly inside the outward-rounded interval $[1.185\times 10^{-20},\, 3.609\times 10^{-16}]$ and are pure IEEE-754 double-precision cancellation roundoff. On all $11{,}904$ detuned rows ($k \neq 0$), the function $|x^4 \ln(x^2)|$ on $[0.01, 10]$ has its unique interior local extremum at $x = e^{-1/4}$ with value $1/(2e) \approx 0.18394$, left-boundary value $10^{-8}\ln(10^4) \approx 9.21\times 10^{-8}$, and right-boundary supremum $10^4 \ln(100) \approx 46{,}051.7$ at $x = 10$; thus the exact analytical residual is $10^4 \ln(100)\,|\mathrm{logcoef}|$, matching all 11,904 reported values to maximum relative error $2.707\times 10^{-13}$ (the small discrepancy reflects finite-precision rounding in the subtracted `V_1(10) - ct*10^4`).
4. **Universal negative quartic counterterm:** On the $k = 0$ locus, $g = 2\sqrt{n}\,h^2$, so
   $$c_{\mathrm{ct}} = \frac{g^2}{64\pi^2}\ln\frac{g}{h^2} = \frac{g^2}{64\pi^2}\ln(2\sqrt{n}) > 0.$$
   Cancelling $V_1(x)$ requires setting the renormalized quartic coupling at $\mu = 1$ to $\lambda_x(1) = -4 c_{\mathrm{ct}} < 0$, which renders the tree-level potential unbounded below along $y = 0$. Across the entire dataset, **12,288 / 12,288** rows satisfy `counterterm` $= -c_{\mathrm{ct}} < 0$, with $c_{\mathrm{ct}}$ lying strictly inside the outward-rounded `flint.arb` interval $[1.097351449\times 10^{-9},\, 2.515657624\times 10^{-5}]$ on $k = 0$.

### 2.2 Absence of Weakly Coupled Conformal Fixed Points in $d = 4$ and in $d = 4 - \varepsilon$

Rescaling couplings by $(4\pi)^2 = 16\pi^2$ ($\tilde\lambda_x = \lambda_x/(4\pi)^2$, $\tilde g = g/(4\pi)^2$, $\tilde\lambda_y = \lambda_y/(4\pi)^2$, $\tilde h = h/(4\pi)$, $\tilde H = \tilde h^2$) and using the general two-loop renormalization group equations of Machacek–Vaughn [10, 11, 12] and Jack–Osborn [13] (in the form tabulated in Appendix A of Fei–Giombi–Klebanov–Tarnopolsky [5]), we derive the exact one-loop and two-loop $\beta$-functions of the more general $O(N_y)$-symmetric model with $N_y$ real scalars $\vec{y} = (y_1,\dots,y_{N_y})$ and $N_W$ two-component fermion components ($N_W = 4n$ for $n$ Dirac fermions),
$$\mathcal{L} = \frac{1}{2}(\partial x)^2 + \frac{1}{2}(\partial \vec{y})^2 + \bar\psi\slashed\partial\psi + h x\bar\psi\psi + \frac{\lambda_x}{4} x^4 + \frac{g}{2} x^2 \vec{y}^2 + \frac{\lambda_y}{4}(\vec{y}^2)^2.$$
(In the tensor convention $V = \frac{1}{4!}g_{ijkl}\phi_i\phi_j\phi_k\phi_l$, the nonzero entries are $g_{0000} = 6\lambda_x$, $g_{00aa} = 2g$, $g_{aaaa} = 6\lambda_y$, and $g_{aabb} = 2\lambda_y$ for $a \neq b \in \{1,\dots,N_y\}$.) In units of $(4\pi)^{-2}$ per loop, the exact $\beta$-functions are:
$$\begin{aligned}
\beta_{\tilde\lambda_x} &= -\varepsilon\tilde\lambda_x + \bigl(18\tilde\lambda_x^2 + 2N_y\tilde g^2 + 2N_W\tilde h^2\tilde\lambda_x - 2N_W\tilde h^4\bigr) \\
&\quad + \bigl(-204\tilde\lambda_x^3 - 20N_y\tilde g^2\tilde\lambda_x - 16N_y\tilde g^3 - 18N_W\tilde h^2\tilde\lambda_x^2 + 7N_W\tilde h^4\tilde\lambda_x + 16N_W\tilde h^6\bigr), \\
\beta_{\tilde g} &= -\varepsilon\tilde g + \bigl(6\tilde\lambda_x + 2(N_y+2)\tilde\lambda_y + 8\tilde g + N_W\tilde h^2\bigr)\tilde g \\
&\quad - 4N_W\tilde g^2\tilde h^2 - \frac{1}{2}N_W\tilde g\tilde h^4 - 6N_W\tilde g\tilde h^2\tilde\lambda_x - (2N_y + 34)\tilde g^3 \\
&\quad - 24(N_y + 2)\tilde g^2\tilde\lambda_y - 10(N_y + 2)\tilde g\tilde\lambda_y^2 - 72\tilde g^2\tilde\lambda_x - 30\tilde g\tilde\lambda_x^2, \\
\beta_{\tilde\lambda_y} &= -\varepsilon\tilde\lambda_y + \bigl(2(N_y + 8)\tilde\lambda_y^2 + 2\tilde g^2\bigr) \\
&\quad + \bigl(-12(3N_y + 14)\tilde\lambda_y^3 - 20\tilde g^2\tilde\lambda_y - 16\tilde g^3 - 2N_W\tilde g^2\tilde h^2\bigr), \\
\beta_{\tilde h} &= -\frac{\varepsilon}{2}\tilde h + \frac{N_W + 6}{2}\tilde h^3 + \Bigl(-\frac{3}{4}(4N_W + 3)\tilde h^5 - 12\tilde\lambda_x\tilde h^3 + 3\tilde\lambda_x^2\tilde h + N_y\tilde g^2\tilde h\Bigr).
\end{aligned}$$

*Cross-checks verified symbolically in `verify.py`:*
1. Setting $N_y = 0$ reproduces the Gross–Neveu–Yukawa (GNY) one- and two-loop $\beta$-functions of [5] (Sec. 2, label `betasGNY`) identically.
2. Applying the same general formula to the two-scalar pseudoscalar/scalar Yukawa model reproduces the Nambu–Jona-Lasinio–Yukawa (NJLY) one- and two-loop $\beta$-functions of [5] (Sec. 3, label `NJLYbeta`) identically.
3. The polynomials interpolated from $N_y \in \{1, 2, 3, 4\}$ match the direct tensor evaluation at $N_y = 5$ identically for all four $\beta$-functions.
4. Setting $\tilde\lambda_x = \tilde g = \tilde\lambda_y = \lambda, \tilde h = 0$ matches the exact $O(N_y + 1)$ two-loop $\beta$-function $-12(3N_y + 17)\lambda^3$.

From these equations, for the diagnostic model ($N_y = 1$, $N_W = 4n$):
- **No weakly coupled $d = 4$ fixed point with nonzero Yukawa coupling ($\varepsilon = 0$):** At $\varepsilon = 0$ and $N_y = 1$, $N_W = 4n$, the Yukawa $\beta$-function satisfies $\beta_{\tilde h}^{(1)} = (2n + 3)\tilde h^3 > 0$ strictly for all $\tilde h > 0$ and $n > 0$ (by the discrete symmetry $x \to -x$, $\tilde h \to -\tilde h$, we may take $\tilde h > 0$ without loss of generality for any $\tilde h \neq 0$). Including the two-loop contribution yields the exact algebraic identity (verified in `verify.py`)
  $$\beta_{\tilde h}\big|_{\varepsilon=0,\,N_y=1,\,N_W=4n} = \tilde h\left[3(\tilde\lambda_x - 2\tilde h^2)^2 + \tilde g^2 + \tilde h^2\Bigl(2n + 3 - \frac{48n + 57}{4}\tilde h^2\Bigr)\right] + \text{(3-loop and higher)},$$
  whose one- and two-loop sum is strictly positive for all real $(\tilde\lambda_x, \tilde g)$ whenever $0 < \tilde h^2 < \frac{4(2n + 3)}{48n + 57}$. Because the positive leading coefficient $(2n + 3)$ controls only a perturbative neighborhood of the Gaussian point $(\tilde\lambda_x, \tilde g, \tilde\lambda_y, \tilde h) = (0, 0, 0, 0)$ (where three-loop and higher-order terms are subleading), this excludes **weakly coupled** $d = 4$ fixed points with nonzero Yukawa coupling; the strong-coupling question remains open.
- **No $d = 4 - \varepsilon$ one-loop $x$-axis flat-direction CFT for any real $n > 0$:** Imposing $\beta_{\tilde h}^{(1)} = \beta_{\tilde\lambda_x}^{(1)} = \beta_{\tilde g}^{(1)} = 0$ on the $x$-axis ansatz $\tilde\lambda_x = 0$, $\tilde g > 0$ (required for vacuum stability $V_0 \ge 0$ with the $x$-axis as a flat ray), and $s = \sqrt{n} > 0$ uniquely yields
  $$\tilde H_* = \frac{\varepsilon}{2(2s^2 + 3)}, \qquad \tilde g_* = \frac{s\,\varepsilon}{2s^2 + 3}, \qquad \tilde\lambda_{y*} = -\frac{8s - 3}{6(2s^2 + 3)}\,\varepsilon.$$
  For all $s > 3/8$ (in particular all integer $n \ge 1$), $\tilde\lambda_{y*} < 0$ already violates stability along $x = 0$. Moreover, substituting into $\beta_{\tilde\lambda_y}^{(1)}$ yields for **all** real $s > 0$:
  $$\beta_{\tilde\lambda_y}^{(1)} = \frac{P_1(s)}{3(2s^2 + 3)^2}\,\varepsilon^2, \qquad P_1(s) = 8s^3 + 99s^2 - 60s + 9 = (10s - 3)^2 + s^2(8s - 1).$$
  For $s \ge 1/8$, both terms are non-negative and do not vanish simultaneously; for $0 < s < 1/8$, $(10s - 3)^2 > 49/16$ while $s^2(8s - 1) > -1/64$, so $P_1(s) > 195/64 > 0$. (Its exact global minimum on $s > 0$ occurs at $s_{\min} = (\sqrt{1249} - 33)/8 \in [0.292649261768, 0.292649261769]$ with $P_1(s_{\min}) = (44145 - 1249\sqrt{1249})/32 \in [0.120268012919, 0.120268012920] > 0$.) Thus **no** one-loop flat-direction fixed point in the $x$-axis ansatz ($\tilde\lambda_x = 0$, $\tilde g > 0$) exists for any real $n > 0$ when $N_y = 1$. (Mixed rays with $\tilde\lambda_x > 0$, $\tilde\lambda_y > 0$, and $\tilde g = -\sqrt{\tilde\lambda_x\tilde\lambda_y} < 0$ are not excluded here; see Section 3.1 for a verified mixed-ray one-loop solution at $(N_W, N_y) = (16, 2)$.)

### 2.3 Exact Two-Loop Lifting on the Supertrace Locus

On the general one-loop supertrace locus $\tilde\lambda_x = 0$, $N_y \tilde g^2 = N_W \tilde h^4$ ($\tilde g = \sqrt{N_W/N_y}\,\tilde h^2 > 0$), the two-loop quartic $\beta$-function simplifies to the exact closed form
$$\beta_{\tilde\lambda_x}^{(2)}\Big|_{\tilde\lambda_x=0,\,N_y\tilde g^2=N_W\tilde h^4} = 16 N_W \tilde h^6\left(1 - \sqrt{\frac{N_W}{N_y}}\right).$$
For the diagnostic model ($N_y = 1$, $N_W = 4n$), this is
$$\beta_{\tilde\lambda_x}^{(2)}\Big|_{\tilde\lambda_x=0,\,\tilde g^2=4n\tilde h^4} = 64 n\bigl(1 - 2\sqrt{n}\bigr)\,\tilde h^6 < 0 \qquad (\forall\, n \ge 1).$$
Furthermore, because the diagnostic model is not at a weakly coupled fixed point with $\tilde h \neq 0$ in $d = 4$, RG running of the supertrace combination generates a non-vanishing $x^4 \ln^2 x$ term at two loops governed by
$$\tilde g\,\beta_{\tilde g}^{(1)} - 2N_W \tilde h^3 \beta_{\tilde h}^{(1)}\Big|_{\tilde\lambda_x=0,\,\tilde g=\sqrt{N_W}\tilde h^2} = N_W \tilde h^4\left[6\tilde\lambda_y + \bigl(8\sqrt{N_W} - 6\bigr)\tilde h^2\right] > 0$$
for every $n \ge 1$ ($N_W = 4n \ge 4$, so $8\sqrt{N_W} - 6 \ge 10 > 0$) and every stability-admissible $\tilde\lambda_y \ge 0$; in the effective potential $V_{\mathrm{eff}}(x,0)$, the resulting $x^4\ln^2 x$ coefficient is $\frac{N_W h^4[6\lambda_y + (8\sqrt{N_W} - 6)h^2]}{2(4\pi)^4} > 0$ in untilded couplings. (Setting $\tilde\lambda_x(1) = -4\tilde c_{\mathrm{ct}} = -N_W \tilde h^4 \ln(2\sqrt{n}) < 0$ in $\beta_{\tilde\lambda_x}^{(1)}$ adds $-2N_W^2 \tilde h^6 \ln(2\sqrt{n}) + O(\tilde h^8) < 0$, which reinforces the negative $\beta_{\tilde\lambda_x}^{(2)}$ term.) Hence one-loop supertrace cancellation does not survive two-loop corrections.

---

## 3. Theorem 2 — Complete Diophantine Classification and Two-Loop Lifting in the $O(N_y)$-Generalized Model

### 3.1 Unique Integer One-Loop $x$-Axis Flat-Direction Fixed Point

Consider the $O(N_y)$-generalized model above in $d = 4 - \varepsilon$ with $(N_W, N_y) \in \mathbb{N}^2$. Restricting to the $x$-axis flat-direction ansatz ($\vec{y} = 0$, $x \neq 0$), boundedness from below of $V_0(x, \vec{y}) = \frac{g}{2}x^2\vec{y}^2 + \frac{\lambda_y}{4}(\vec{y}^2)^2$ at $\tilde\lambda_x = 0$ requires $\tilde g \ge 0$ and $\tilde\lambda_y \ge 0$; excluding the decoupled free scalar $\tilde g = 0$ leaves $\tilde\lambda_x = 0$, $\tilde g > 0$. (A second nonnegative boundary consists of mixed rays $\tilde\lambda_x > 0$, $\tilde\lambda_y > 0$, $\tilde g = -\sqrt{\tilde\lambda_x\tilde\lambda_y} < 0$, discussed in the remark below.) Setting $\varepsilon = 1$ by rescaling all couplings by $\varepsilon$:
$$\beta_{\tilde h}^{(1)} = 0 \implies \tilde H_* = \frac{1}{N_W + 6}, \qquad \beta_{\tilde\lambda_x}^{(1)} = 0 \implies \tilde g_* = \sqrt{\frac{N_W}{N_y}}\,\tilde H_*,$$
$$\beta_{\tilde g}^{(1)} = 0 \implies \tilde\lambda_{y*} = \frac{1 - 8\tilde g_* - N_W\tilde H_*}{2(N_y + 2)}.$$
Substituting into $\beta_{\tilde\lambda_y}^{(1)} = -\tilde\lambda_{y*} + 2(N_y + 8)\tilde\lambda_{y*}^2 + 2\tilde g_*^2$ and clearing the strictly positive denominator $2 N_y (N_y + 2)^2 (N_W + 6)^2$ gives
$$-2 E(N_W, N_y) + 8\sqrt{N_W N_y}\,O_{\mathrm{red}}(N_W, N_y) = 0,$$
where
$$\begin{aligned}
E(N_W, N_y) &= N_W N_y^2 - 34 N_W N_y - 264 N_W - 108 N_y, \\
O_{\mathrm{red}}(N_W, N_y) &= N_W N_y + 2 N_W - 6 N_y - 84 = (N_W - 6)(N_y + 2) - 72.
\end{aligned}$$

**Proof that $(N_W, N_y) = (1, 4)$ is the unique solution in $\mathbb{N}^2$ within the $x$-axis ansatz $\tilde\lambda_x = 0$, $\tilde g > 0$ (even without imposing $\tilde\lambda_{y*} \ge 0$):**

*Case 1: $N_W N_y$ is not a perfect square.* Then $\sqrt{N_W N_y} \notin \mathbb{Q}$, so $E(N_W, N_y) = 0$ and $O_{\mathrm{red}}(N_W, N_y) = 0$ must hold simultaneously. From $(N_W - 6)(N_y + 2) = 72$ with $N_y \ge 1$, the divisor $d = N_y + 2 \ge 3$ must divide $72$, yielding exactly $10$ pairs $(N_W, N_y) = (6 + 72/d,\, d - 2)$. Direct integer evaluation shows $E \neq 0$ for all $10$ pairs (verified in `verify.py`).

*Case 2: $N_W N_y$ is a perfect square.* Write $N_W = u p^2$ and $N_y = u q^2$ with integers $u, p, q \ge 1$ and $u$ squarefree. Setting $X = N_W \ge 1$ and $r = q/p = \sqrt{N_y/N_W} > 0$, the equation factors as $-2 X P(X, r) = 0$, where
$$P(X, r) = r^3(r - 4) X^2 + 2r(12r^2 - 17r - 4) X - 12(9r^2 - 28r + 22).$$
1. Expanding around $r = 4$ with $r = 4 + \delta$ ($\delta \ge 0$):
   $$P(X, 4 + \delta) = X^2 \delta^4 + 12 X(X + 2)\delta^3 + 2(24X^2 + 127X - 54)\delta^2 + 8(8X^2 + 109X - 66)\delta + 24(40X - 27).$$
   For every $X \ge 1$, all five coefficients are strictly positive (at $X = 1$: $1, 36, 194, 408, 312$, and each is non-decreasing in $X$ on $X \ge 1$). Therefore $P(X, r) > 0$ for all $r \ge 4$, so $0 < r < 4$, i.e., $4p - q \ge 1$.
2. For all $r \in (0, 4)$, the quadratic coefficient $A(r) = r^3(r - 4)$ is strictly negative, and the constant term $C(r) = -12\bigl(9(r - \frac{14}{9})^2 + \frac{2}{9}\bigr) \le -\frac{8}{3}$ is strictly negative. Thus $P(X, r) = 0$ with $X > 0$ requires $B(r) X = -A(r) X^2 - C(r) > -A(r) X^2 > 0$, whence
   $$X(4 - r) < \frac{-B(r)(4 - r)}{A(r)} = 24 - \frac{34}{r} - \frac{8}{r^2} < 24 - \frac{34}{4} - \frac{8}{16} = 15,$$
   because $24 - 34/r - 8/r^2$ is strictly increasing on $r > 0$.
3. Substituting $X = u p^2$ and $4 - r = (4p - q)/p$ with $4p - q \ge 1$ gives
   $$u p \le u p(4p - q) = X(4 - r) < 15 \implies u p \le 14.$$
Checking all $589$ triples $(u, p, q)$ with $u \ge 1$ squarefree, $p \ge 1$, $up \le 14$, and $1 \le q \le 4p - 1$ yields the **unique** solution $(u, p, q) = (1, 1, 2)$, i.e., $(N_W, N_y) = (1, 4)$.

**Corollary.** *Within the $x$-axis ansatz $\tilde\lambda_x = 0$, $\tilde g > 0$, no genuine four-dimensional integer fermion multiplicity ($N_W \in 2\mathbb{N}$, i.e., Weyl, Majorana, or Dirac fermions) admits a one-loop flat-direction fixed point in this family for any $N_y \in \mathbb{N}$. The unique integer $x$-axis solution $(N_W, N_y) = (1, 4)$ corresponds to one 3d two-component Majorana fermion (continued from $4 - \varepsilon$ as in [5, 3]) coupled to one real scalar $x$ and an $O(4)$ quartet $\vec{y}$—a nonsupersymmetric system (5 real bosons vs 1 Majorana fermion)—with exact rational one-loop fixed point*
$$\tilde H_* = \frac{\varepsilon}{7}, \qquad \tilde g_* = \frac{\varepsilon}{14}, \qquad \tilde\lambda_{y*} = \frac{\varepsilon}{42}, \qquad \tilde\lambda_{x*} = 0.$$

**Remark (Mixed-ray branch and counterexample witness).** *Beyond the $x$-axis ansatz $\tilde\lambda_x = 0$, $\tilde g > 0$, a bounded nonnegative potential with a flat direction also occurs on the mixed-ray locus $\tilde\lambda_x > 0$, $\tilde\lambda_y > 0$, $\tilde g = -\sqrt{\tilde\lambda_x\tilde\lambda_y} < 0$, where $V_0(x, \vec{y}) = \frac{1}{4}(\sqrt{\lambda_x}\,x^2 - \sqrt{\lambda_y}\,\vec{y}^2)^2 \ge 0$ vanishes on the cone $\sqrt{\lambda_x}\,x^2 = \sqrt{\lambda_y}\,\vec{y}^2$. In particular, for the even fermion multiplicity $(N_W, N_y) = (16, 2)$ ($n = 4$ Dirac fermions), in the displayed loop units,*
$$(\tilde\lambda_x, \tilde g, \tilde\lambda_y, \tilde H) = \frac{\varepsilon}{22}(1, -1, 1, 1)$$
*solves all four one-loop fixed-point equations $\beta_{\tilde\lambda_x}^{(1)} = \beta_{\tilde g}^{(1)} = \beta_{\tilde\lambda_y}^{(1)} = \beta_{\tilde h}^{(1)} = 0$ identically (verified symbolically in `verify.py`) and yields the bounded potential $V_0(x, \vec{y}) = \frac{(4\pi)^2\varepsilon}{88}(x^2 - \vec{y}^2)^2 \ge 0$. A full classification and higher-loop lifting analysis of mixed-ray solutions (combining both one-loop Coleman–Weinberg corrections and two-loop fixed-point shifts along the flat cone) is not performed here.*

### 3.2 Exact Two-Loop Lifting of $(N_W, N_y) = (1, 4)$

Writing $\tilde\kappa_* = \tilde\kappa_1 \varepsilon + \tilde\kappa_2 \varepsilon^2 + O(\varepsilon^3)$ for $\tilde\kappa \in (\tilde\lambda_x, \tilde g, \tilde\lambda_y, \tilde H)$, the $O(\varepsilon^3)$ fixed-point condition is the linear system $J\,\vec{\kappa}_2 = -\vec{\beta}^{(2)}(\vec{\kappa}_1)$, where at $(N_W, N_y) = (1, 4)$:
$$J = \begin{pmatrix} -5/7 & 8/7 & 0 & -4/7 \\ 3/7 & 4/7 & 6/7 & 1/14 \\ 0 & 2/7 & 1/7 & 0 \\ 0 & 0 & 0 & 1 \end{pmatrix}, \qquad \det J = \frac{16}{343} > 0, \qquad \vec{\beta}^{(2)}(\vec{\kappa}_1) = \begin{pmatrix} 8/343 \\ -40/1029 \\ -43/3087 \\ -17/686 \end{pmatrix}.$$
(The one-loop stability eigenvalues are given by the exact factored characteristic polynomial $\det(tI - J) = \frac{1}{343}(t - 1)(343 t^3 - 399 t - 16)$, yielding four real eigenvalues—two positive and two negative—corresponding to a bicritical/tricritical fixed point with two relevant quartic directions.) The unique rational two-loop fixed-point shift is
$$\tilde\lambda_{x,2} = \frac{229}{1176}, \qquad \tilde g_2 = \frac{7487}{65856}, \qquad \tilde\lambda_{y,2} = -\frac{12829}{98784}, \qquad \tilde H_2 = \frac{17}{686}.$$
Along $y = 0$, the RG-improved effective potential at $\mu^{1-\varepsilon/2} = x$ receives both the tree-level shift $\frac{1}{4}\tilde\lambda_{x,2}(4\pi)^2\varepsilon^2 x^{d/\Delta_x^{(0)}}$ and the finite one-loop Coleman–Weinberg term
$$V_1(x, 0) = \frac{(4\pi)^2\varepsilon^2}{4}\left[N_y \tilde g_1^2\Bigl(\ln(\tilde g_1 \varepsilon) - \frac{3}{2}\Bigr) - N_W \tilde H_1^2\Bigl(\ln(\tilde H_1 \varepsilon) - \frac{3}{2}\Bigr)\right] x^{d/\Delta_x^{(0)}}.$$
Because $N_y \tilde g_1^2 = N_W \tilde H_1^2$ at the one-loop fixed point, $\ln\varepsilon$, $\ln\mu^2$, and the subtraction constant $-3/2$ (as well as any $O(\varepsilon)$ shift of the finite subtraction constant) all cancel identically, while two-loop vacuum diagrams $V_2(x, 0)$ enter at $O(\varepsilon^3)$. Thus the $O(\varepsilon^2)$ effective-potential coefficient is completely scheme-independent:
$$V_{\mathrm{eff}}(x, 0) = (4\pi)^2 \varepsilon^2 c_2\, x^{d/\Delta_x^{(0)}} + O(\varepsilon^3 x^4), \qquad c_2(N_W) = \frac{1}{4}\left[\tilde\lambda_{x,2} + N_y \tilde g_1^2 \ln\frac{\tilde g_1}{\tilde H_1}\right].$$
At $(N_W, N_y) = (1, 4)$, $N_y \tilde g_1^2 = 1/49$ and $\tilde g_1/\tilde H_1 = 1/2$, giving the exact certified enclosure
$$c_2(1) = \frac{229}{4704} - \frac{\ln 2}{196} \in [0.045145507582177,\, 0.045145507582178] > 0.$$
Thus the unique integer nonsupersymmetric $x$-axis one-loop flat direction is **strictly lifted** at two loops, stabilizing the symmetric vacuum $x = \vec{y} = 0$.

### 3.3 Continuous Branch, Global Pole/Crossing Uniqueness, Sign Partition, and Exact Large-$N_W$ Asymptotics

Along the formal continuous continuation $(N_W, N_y) \in (0, \infty)^2$, change variables via the smooth bijection $X = N_W > 0$, $r = \sqrt{N_y/N_W} > 0$ (inverse $N_y = X r^2$). Substituting $\tilde H_1 = 1/(X + 6)$, $\tilde g_1 = 1/[r(X + 6)]$, and $\tilde\lambda_{y,1} = (1 - 8\tilde g_1 - X\tilde H_1)/[2(X r^2 + 2)]$ into $\beta_{\tilde\lambda_y}^{(1)} = -\tilde\lambda_{y,1} + 2(X r^2 + 8)\tilde\lambda_{y,1}^2 + 2\tilde g_1^2$ yields
$$\beta_{\tilde\lambda_y}^{(1)} = -\frac{P(X, r)}{r^2(X + 6)^2(X r^2 + 2)^2}, \qquad P(X, r) = A(r) X^2 + B(r) X + C(r),$$
with $A(r) = r^3(r - 4)$, $B(r) = 2r(12r^2 - 17r - 4)$, and $C(r) = -12(9r^2 - 28r + 22) \le -\frac{8}{3} < 0$ for all $r \in \mathbb{R}$. All symbolic identities, resultants, exact squarefree Sturm sequences (cross-checked against SymPy `Poly.count_roots`), and outward-rounded `flint.arb` enclosures below are verified in `verify.py`.

**1. Global existence, uniqueness, and real-analyticity of the positive-root branch $N_y^*(N_W)$.** The discriminant of $P(X, r)$ in $X$ factors exactly as
$$D_X(r) = B(r)^2 - 4A(r)C(r) = 4r^2(3r - 4)^2 U(r), \qquad U(r) = 28r^2 - 56r + 1 = 28(r - 1)^2 - 27.$$
Let $r_B = \frac{17 + \sqrt{481}}{24}$ be the positive root of $12r^2 - 17r - 4 = 0$, and let $r_* = 1 + \frac{3\sqrt{21}}{14}$ be the larger root of $U(r) = 0$. Exact integer comparisons ($481 > 19^2$, $50^2 \cdot 481 < 1526^2$, $150^2 \cdot 21 > 686^2$, $9 \cdot 21 < 14^2$) establish $\frac{4}{3} < \frac{3}{2} < r_B < \frac{99}{50} < r_* < 2 < 4$, with $r_* \in [1.981980506061965,\, 1.981980506061966]$.
- For $0 < r \le r_B$: $A(r) < 0$, $B(r) \le 0$, $C(r) < 0$, so $P(X, r) < 0$ for all $X > 0$.
- For $r_B < r < r_*$: $3r - 4 > 0$ and $U(r) < 0$, so $D_X(r) < 0$ and no real root $X$ exists.
- At $r = r_*$: $D_X(r_*) = 0$ gives the unique positive double root $X_* = -\frac{B(r_*)}{2A(r_*)} = \frac{-8316 + 1816\sqrt{21}}{5} \in [1.191492407961090,\, 1.191492407961091]$ (from $\mathrm{Res}_r(P, U) = 9(5X^2 + 16632X - 19824)^2$).
- For $r > r_*$: the entire positive solution set of $P(X, r) = 0$ consists of the two branches
  $$X_-(r) = \frac{-2C(r)}{B(r) + 2r(3r - 4)\sqrt{U(r)}} \quad (r \ge r_*), \qquad X_+(r) = \frac{B(r) + 2r(3r - 4)\sqrt{U(r)}}{2r^3(4 - r)} \quad (r \in [r_*, 4)).$$
  (For $r \in (r_*, 4)$, $A < 0, B > 0, C < 0$ give both roots positive with $X_- < X_+$; at $r = 4$, $U(4) = 225$ and $X_-(4) = \frac{27}{40}$ is the unique root; for $r > 4$, $A > 0, B > 0, C < 0$ leave $X_-$ as the unique positive root, smoothly continuing across $r = 4$ because $B + 2r(3r - 4)\sqrt{U} > 0$ for all $r \ge r_*$.) Moreover, $\partial_X P(X_-(r), r) = +2r(3r - 4)\sqrt{U(r)} > 0$ for all $r > r_*$, and $\partial_X P(X_+(r), r) = -2r(3r - 4)\sqrt{U(r)} < 0$ for all $r \in (r_*, 4)$.

Eliminating $X$ between $P$ and $\partial_r P$ gives
$$\mathrm{Res}_X(P, \partial_r P) = 192 r^3 (3r - 4)^2 Q_{\mathrm{fold}}(r), \qquad Q_{\mathrm{fold}}(r) = 63r^5 - 518r^4 + 1880r^3 - 3528r^2 + 2750r - 44.$$
Exact Sturm root counting shows $Q_{\mathrm{fold}}$ has **zero** real roots on $[\frac{99}{50}, +\infty) \supset [r_*, +\infty)$, so $\partial_r P$ never vanishes on either branch for $r \ge r_*$. Evaluating at $r = 2 \in (r_*, 4)$ (where $X_-(2) = 1$, $X_+(2) = 3/2$) gives $\partial_r P(1, 2) = 32 > 0$ and $\partial_r P(3/2, 2) = 84 > 0$ (and $\partial_r P(27/40, 4) = 2244/25 > 0$). By continuity, $\partial_r P > 0$ on both branches everywhere on $r \ge r_*$, so $X_-'(r) = -\partial_r P/\partial_X P < 0$ on $(r_*, +\infty)$ and $X_+'(r) = -\partial_r P/\partial_X P > 0$ on $(r_*, 4)$. Together with $X_\pm(r_*) = X_*$, $\lim_{r\to+\infty} r X_-(r) = 6(\sqrt{7} - 2)$ (hence $X_-(r) \to 0^+$), and $\lim_{r\to 4^-} X_+(r) = +\infty$, the maps $X_- : [r_*, +\infty) \to (0, X_*]$ and $X_+ : [r_*, 4) \to [X_*, +\infty)$ are continuous strictly monotone bijections (smooth on the open intervals). Consequently, for **every** real $N_W > 0$, $\beta_{\tilde\lambda_y}^{(1)} = 0$ admits a **unique** positive root $r^*(N_W) \in [r_*, +\infty)$ (and hence a unique positive root $N_y^*(N_W) = N_W r^*(N_W)^2$): $r^*(N_W) = X_-^{-1}(N_W)$ for $0 < N_W < X_*$, $r^*(X_*) = r_*$, and $r^*(N_W) = X_+^{-1}(N_W) \in (r_*, 4)$ for $N_W > X_*$. Because $\partial_r P(N_W, r^*(N_W)) > 0$ everywhere on $(0, \infty)$, $r^*(N_W)$ and $N_y^*(N_W)$ are real-analytic on all of $(0, \infty)$. Since $P(X, 0) = -264 < 0$ and $P(X, r) \to +\infty$ as $r \to +\infty$, we have $\beta_{\tilde\lambda_y}^{(1)} > 0$ for $0 < N_y < N_y^*(N_W)$ and $\beta_{\tilde\lambda_y}^{(1)} < 0$ for $N_y > N_y^*(N_W)$, rigorously justifying the bisection in `_solve_Ny_arb`.

**2. Uniqueness of the Jacobian zero $N_W^{(\mathrm{pole})}$ and nonvanishing of the Cramer numerator.** Since the fourth row of $J$ is $(0, 0, 0, 1)$, we have $\tilde H_2 = -\beta_{\tilde H}^{(2)} = \frac{8X + 9}{2(X + 6)^3}$ and $\det J = \det J_{3\times 3} = \frac{\mathcal{D}_J(X, r)}{r^2(X + 6)^3(X r^2 + 2)}$, where
$$\mathcal{D}_J(X, r) = 8(2X^3 r^4 - X^3 r^3 - 12 X^2 r^4 + 60 X^2 r^3 - 14 X^2 r^2 - 2 X^2 r - 36 X r^3 - 132 X r^2 + 480 X r - 132 X - 504 r + 792).$$
Eliminating $X$ gives $\mathrm{Res}_X(P, \mathcal{D}_J) = 110592\, r^6 (3r - 4)^2 Q_{\mathrm{det}}(r)$, where
$$Q_{\mathrm{det}}(r) = 171r^8 - 1296r^7 + 4923r^6 - 9033r^5 + 3926r^4 + 8702r^3 - 11042r^2 + 4070r - 484.$$
Exact Sturm root counting shows $Q_{\mathrm{det}}$ has **exactly one** real root $r_{\mathrm{pole}}$ on $[\frac{99}{50}, +\infty)$, isolated in $[\frac{202}{100}, \frac{203}{100}]$ with $Q_{\mathrm{det}}(\frac{202}{100}) < 0 < Q_{\mathrm{det}}(\frac{203}{100})$; certified `flint.arb` bisection gives $r_{\mathrm{pole}} \in [2.022759689434755,\, 2.022759689434756]$. Checking signs on both branches:
- On $X_+$ ($r \in [r_*, 4)$): $\mathcal{D}_J(X_+(2), 2) = 3168 > 0$, certified `arb` evaluation gives $\mathcal{D}_J(X_+(r_{\mathrm{pole}}), r_{\mathrm{pole}}) > 0$, and $\mathcal{D}_J(X_+(3), 3) > 0$; thus $\det J > 0$ for all $N_W \ge X_*$.
- On $X_-$ ($r \in [r_*, +\infty)$): $\mathcal{D}_J(X_-(2), 2) = \mathcal{D}_J(1, 2) = 384 > 0$ and $\mathcal{D}_J(X_-(3), 3) < 0$.

Therefore $\det J$ has a **unique** zero on all of $(0, \infty)$, namely $N_W^{(\mathrm{pole})} = X_-(r_{\mathrm{pole}}) < X_*$, certified both via $X_-(r_{\mathrm{pole}})$ and via direct `flint.arb` bisection to lie in
$$N_W^{(\mathrm{pole})} \in [0.937274690404875,\, 0.937274690404876],$$
with $\det J < 0$ for all $N_W \in (0, N_W^{(\mathrm{pole})})$ and $\det J > 0$ for all $N_W \in (N_W^{(\mathrm{pole})}, +\infty)$.

By Cramer's rule on the $3 \times 3$ block, $\tilde\lambda_{x,2} = \frac{\mathcal{N}_{\mathrm{Cr}}(X, r)}{r^3(X + 6)^6(X r^2 + 2)^2 \det J}$, where the denominator factor $r^3(X + 6)^6(X r^2 + 2)^2 > 0$ on $(0, \infty)^2$. Eliminating $X$ gives
$$\mathrm{Res}_X(P, \mathcal{N}_{\mathrm{Cr}}) = -331776\, r^{12}(3r - 4)^4 f_1(r) f_2(r) f_3(r),$$
with $f_1 = 9r^2 - 28r + 22$, $f_2 = 3r^4 - 24r^3 + 8r^2 + 32r - 22$, and $f_3 = 177237r^8 - 1561188r^7 + 2448050r^6 + 8557056r^5 - 41112464r^4 + 75634768r^3 - 63841728r^2 + 15799424r + 3965184$. Exact Sturm root counting shows $f_1, f_2, f_3$ all have **zero** real roots on $[\frac{99}{50}, \frac{203}{100}] \ni r_{\mathrm{pole}}$ (and on $[\frac{99}{50}, 4]$, only $f_3$ has a single root, between $\frac{203}{100}$ and $4$, with $f_3(\frac{203}{100}) > 0 > f_3(4)$). Hence $\mathcal{N}_{\mathrm{Cr}}(N_W^{(\mathrm{pole})}, r_{\mathrm{pole}}) \neq 0$ strictly; certified `flint.arb` evaluation confirms $\mathcal{N}_{\mathrm{Cr}}(N_W^{(\mathrm{pole})}, r_{\mathrm{pole}}) > 0$. Since $\det J$ changes sign from negative to positive across $N_W^{(\mathrm{pole})}$ while $N_y \tilde g_1^2 \ln(\tilde g_1/\tilde H_1) = -\frac{X}{(X + 6)^2}\ln r$ is smooth, we obtain the exact pole limits
$$\lim_{N_W \to (N_W^{(\mathrm{pole})})^+} c_2(N_W) = +\infty, \qquad \lim_{N_W \to (N_W^{(\mathrm{pole})})^-} c_2(N_W) = -\infty.$$

**3. Exact monotonicity, uniqueness of $N_W^{(0)}$, and complete sign partition for $N_W > N_W^{(\mathrm{pole})}$.** Since $N_y \tilde g_1^2 = \frac{X}{(X + 6)^2}$ and $\tilde g_1/\tilde H_1 = 1/r$, we may factor out a strictly positive prefactor:
$$c_2(N_W) = \frac{N_W}{4(N_W + 6)^2}\, F(N_W), \qquad F(N_W) := \Phi(X, r) - \ln r, \qquad \Phi(X, r) := \frac{(X + 6)^2}{X}\,\tilde\lambda_{x,2}(X, r).$$
Reducing the rational function $\Phi(X, r)$ modulo the quadratic $P(X, r) = 0$ and substituting $X_\pm(r)$ yields the exact closed-form representations (verified symbolically in `verify.py` via exact pseudo-remainder modulo $P$)
$$\Phi_\pm(r) = R(r) \mp S(r)\sqrt{U(r)}, \qquad R(r) = \frac{R_{\mathrm{num}}(r)}{48 Q_{\mathrm{det}}(r)}, \qquad S(r) = \frac{S_{\mathrm{num}}(r)}{48 Q_{\mathrm{det}}(r)},$$
where
$$\begin{aligned}
R_{\mathrm{num}}(r) &= -(3240r^8 - 58935r^7 + 261599r^6 - 660189r^5 + 1102044r^4 - 867106r^3 - 35832r^2 + 345504r - 89920), \\
S_{\mathrm{num}}(r) &= (3r - 4)(723r^6 - 4813r^5 + 9503r^4 + 1020r^3 - 29346r^2 + 28752r - 5056).
\end{aligned}$$
(Independently confirming the pole divergence, `flint.arb` gives $R_{\mathrm{num}}(r_{\mathrm{pole}}) + S_{\mathrm{num}}(r_{\mathrm{pole}})\sqrt{U(r_{\mathrm{pole}})} < 0$, while $Q_{\mathrm{det}}$ passes from negative to positive across $r_{\mathrm{pole}}$.) Differentiating $F_\pm(r) = R(r) \mp S(r)\sqrt{U(r)} - \ln r$ eliminates the logarithm completely:
$$F_\pm'(r) = \Bigl(R'(r) - \frac{1}{r}\Bigr) \mp \frac{M(r)}{\sqrt{U(r)}}, \qquad M(r) := S'(r) U(r) + \frac{1}{2} S(r) U'(r).$$
Thus any critical point $F_\pm'(r) = 0$ on $(r_*, 4) \setminus \{r_{\mathrm{pole}}\}$ must satisfy $G_{18}(r) = 0$, where $G_{18}(r)$ is the exact primitive squarefree degree-18 integer numerator of $(R'(r) - 1/r)^2 U(r) - M(r)^2$ (with denominator $576 r^2 Q_{\mathrm{det}}(r)^2 > 0$ on $(r_*, 4) \setminus \{r_{\mathrm{pole}}\}$):
$$\begin{aligned}
G_{18}(r) &= 471598848 r^{18} - 4141059552 r^{17} + 28408078647 r^{16} - 158899897098 r^{15} + 321803117388 r^{14} \\
&\quad + 1485646859916 r^{13} - 11165278986492 r^{12} + 31595582279196 r^{11} - 48458143302884 r^{10} \\
&\quad + 40977991574296 r^9 - 16879434029220 r^8 + 3710489585368 r^7 - 4010433101672 r^6 \\
&\quad + 2854448308992 r^5 - 38132771840 r^4 - 75213499712 r^3 - 194503230720 r^2 - 5055452160 r + 134931456.
\end{aligned}$$
Exact Sturm root counting proves that $G_{18}$ has **zero** real roots on $[\frac{99}{50}, \frac{203}{100}] \supset (r_*, r_{\mathrm{pole}}]$ and **exactly one** real root $r_c$ on $[\frac{99}{50}, 4]$, isolated in $[\frac{27}{10}, \frac{28}{10}]$ (with $G_{18}(\frac{27}{10}) < 0 < G_{18}(\frac{28}{10})$); certified `flint.arb` bisection gives $r_c \in [2.722244943403223,\, 2.722244943403224]$, where certified evaluation establishes $F_+'(r_c) < 0$.
- **On $(N_W^{(\mathrm{pole})}, X_*]$** (branch $X_-$, $r \in [r_*, r_{\mathrm{pole}})$): $F_-'$ is continuous and nonvanishing on $(r_*, r_{\mathrm{pole}})$, and $F_-'(2) > 0$, so $F_-'(r) > 0$ on all of $(r_*, r_{\mathrm{pole}})$. Since $X_-$ is strictly decreasing, $F(N_W)$ is **strictly decreasing** on $(N_W^{(\mathrm{pole})}, X_*]$, descending from $+\infty$ to $F(X_*) = R(r_*) - \ln r_* \in [3.99325951867734,\, 3.99325951867735] > 0$.
- **On $[X_*, +\infty)$** (branch $X_+$, $r \in [r_*, 4)$): $F_+$ is continuous on all of $[r_*, 4)$ (including across $r_{\mathrm{pole}}$, since $\det J(X_+(r), r) > 0$ everywhere on $[r_*, 4)$). Since $G_{18}$ has no roots in $(r_*, r_{\mathrm{pole}})$ and $F_+'(2) < 0$, we have $F_+'(r) < 0$ on $(r_*, r_{\mathrm{pole}})$. Since $r_c$ is the only root of $G_{18}$ in $(r_{\mathrm{pole}}, 4)$, $F_+'(r_c) < 0$, and $F_+'(3) < 0$, we have $F_+'(r) < 0$ on $(r_{\mathrm{pole}}, 4)$ as well. By the Mean Value Theorem on $[r_*, r_{\mathrm{pole}}]$ and $[r_{\mathrm{pole}}, 4)$, $F_+(r)$ is **strictly decreasing** on all of $[r_*, 4)$. Since $X_+$ is strictly increasing, $F(N_W)$ is **strictly decreasing** on $[X_*, +\infty)$, descending from $F(X_*) > 0$ to $\lim_{r\to 4^-} F_+(r) = R(4) - 15 S(4) - \ln 4 = \frac{10783}{9083} - 15\cdot\frac{340}{27249} - 2\ln 2 = 1 - 2\ln 2 < 0$.

Combining both segments at $X_*$, $F(N_W)$ is continuous and **strictly decreasing** on all of $(N_W^{(\mathrm{pole})}, +\infty)$ from $+\infty$ to $1 - 2\ln 2 < 0$. Therefore $c_2(N_W) = 0$ has a **unique** zero $N_W^{(0)}$ on $(N_W^{(\mathrm{pole})}, +\infty)$, bracketed by certified `flint.arb` bisection to
$$N_W^{(0)} \in [33.745369535474939,\, 33.745369535474940],$$
establishing the exact global sign partition above the Jacobian zero:
$$c_2(N_W) > 0 \quad \forall\, N_W \in \bigl(N_W^{(\mathrm{pole})},\, N_W^{(0)}\bigr), \qquad c_2(N_W) < 0 \quad \forall\, N_W \in \bigl(N_W^{(0)},\, +\infty\bigr).$$
(Below $N_W^{(\mathrm{pole})}$, certified point evaluations of $c_2(N_W)$ show additional sign changes—negative at $N_W = 0.5$, positive at $N_W = 0.7$ and $0.8$, and negative at $N_W = 0.85$ and $0.93$; no global sign-partition claim is made for $N_W < N_W^{(\mathrm{pole})}$.)

**4. Exact large-$N_W$ asymptotics.** Setting $z = 1/N_W \to 0^+$ yields the exact series verified symbolically in `verify.py`:
$$N_y^*(N_W) = 16 N_W - 120 + \frac{591}{N_W} + O(N_W^{-2}),$$
$$\tilde\lambda_{x,2} = z - 2z^2 + O(z^3), \qquad \tilde g_2 = -\frac{z}{16} + \frac{33 z^2}{64} + O(z^3), \qquad \tilde\lambda_{y,2} = -\frac{3z^2}{16} + \frac{7z^3}{32} + O(z^4), \qquad \tilde H_2 = 4z^2 - \frac{135z^3}{2} + O(z^4),$$
and $N_y \tilde g_1^2 \ln(\tilde g_1/\tilde H_1) = -z\ln 4 + O(z^2)$. Consequently,
$$c_2(N_W) = \frac{1 - 2\ln 2}{4 N_W} + O(N_W^{-2}), \qquad \frac{1 - 2\ln 2}{4} \in [-0.096573590279973,\, -0.096573590279972] < 0.$$
(Note that $\tilde g_1 = \frac{z}{4} + O(z^2)$ and $\tilde\lambda_{y,1} = \frac{z^2}{8} - \frac{z^3}{16} + O(z^4)$, so $\tilde g_2/\tilde g_1 = -\frac{1}{4} + \frac{3}{2}z + O(z^2) \to -\frac{1}{4}$ and $\tilde\lambda_{y,2}/\tilde\lambda_{y,1} = -\frac{3}{2} + z + O(z^2) \to -\frac{3}{2}$ remain $O(1)$ as $N_W \to \infty$; hence perturbative control uniformly requires $\varepsilon \ll 1$.)

### 3.4 Coordinate-Axis Uniqueness and Diagonal Flat Branch in the Generalized Real $ABC$ Family

In the real $ABC$ model of Cuomo–Rastelli–Sharon [3] (Sec. 3.3), generalized to $N_\psi$ four-component Dirac flavors ($N_W = 4N_\psi$), with Yukawa term $\frac{y}{2}[a(\bar{\tilde b}\tilde c + \bar{\tilde c}\tilde b) + \mathrm{cyc.}]$ and potential $V_0 = \frac{\lambda_x}{4}(a^4+b^4+c^4) + \frac{g_q}{2}(a^2b^2+b^2c^2+c^2a^2)$, the one-loop $\beta$-functions (in units of $(4\pi)^{-2}$) are
$$\beta_y^{(1)} = (N_\psi + 1)y^3, \qquad \beta_{\lambda_x}^{(1)} = 18\lambda_x^2 + 4g_q^2 + 4N_\psi y^2\lambda_x - N_\psi y^4, \qquad \beta_{g_q}^{(1)} = 12\lambda_x g_q + 10g_q^2 + 4N_\psi y^2 g_q - N_\psi y^4.$$
Global nonnegativity $V_0(a, b, c) \ge 0$ holds if and only if $\lambda_x \ge 0$ and $g_q \ge -\frac{1}{2}\lambda_x$ (excluding $\lambda_x = g_q = 0$, which forces $N_\psi y_*^4 = 0$), leaving two flat-direction boundary branches:

1. **Coordinate-axis ansatz ($\lambda_x = 0$, $g_q > 0$; flat rays along the $a, b, c$ axes):** On $\lambda_x = 0$, $g_q = \frac{\sqrt{N_\psi}}{2}y^2$ (with $y_*^2 = \frac{\varepsilon}{2(N_\psi + 1)}$), letting $s_p = \sqrt{N_\psi} > 0$, we obtain
   $$\beta_{g_q}\Big|_{\lambda_x=0,\,\mathrm{STr}=0} = \frac{s_p(s_p + 2)(2s_p - 1)}{8(s_p^2 + 1)^2}\,\varepsilon^2.$$
   Thus $s_p = 1/2$, i.e., $N_\psi = 1/4$ (3d $\mathcal{N}=1$ supersymmetry, reproducing $y_*^2 = \frac{2}{5}\varepsilon$ and $g_{q*} = \frac{1}{10}\varepsilon$ from [3]), is the **unique** value with $N_\psi > 0$ admitting a one-loop flat-direction fixed point within the coordinate-axis ansatz $\lambda_x = 0$, $g_q > 0$.
2. **Diagonal flat branch ($\lambda_x > 0$, $g_q = -\frac{1}{2}\lambda_x$; formal continuation to all real $N_\psi > 0$):** Here $V_0(a, b, c) = \frac{\lambda_x}{8}\bigl[(a^2 - b^2)^2 + (b^2 - c^2)^2 + (c^2 - a^2)^2\bigr] \ge 0$, vanishing along $|a| = |b| = |c|$ (in particular $a = b = c$). Substituting $g_q = -\lambda_x/2$, $y_*^2 = \frac{\varepsilon}{2(s_p^2 + 1)}$, and $N_\psi = s_p^2$ ($s_p > 0$) into $\beta_{\lambda_x}^{(1)} - \beta_{g_q}^{(1)} = 0$ yields
   $$\frac{3\lambda_x\bigl(15(s_p^2 + 1)\lambda_x + (s_p^2 - 1)\varepsilon\bigr)}{2(s_p^2 + 1)} = 0.$$
   Since $\lambda_x = 0$ leaves $\beta_{\lambda_x}^{(1)} = -\frac{s_p^2}{4(s_p^2 + 1)^2}\varepsilon^2 \neq 0$, this forces $\lambda_{x*} = \frac{1 - s_p^2}{15(s_p^2 + 1)}\varepsilon$; substituting back into $\beta_{\lambda_x}^{(1)} = 0$ yields
   $$\frac{(s_p - 4)(s_p + 4)(4s_p - 1)(4s_p + 1)}{900(s_p^2 + 1)^2}\,\varepsilon^2 = 0.$$
   The root $s_p = 4$ ($N_\psi = 16$) gives $\lambda_{x*} = -\frac{1}{17}\varepsilon < 0$ (unbounded below), whereas $s_p = \frac{1}{4}$, i.e., $N_\psi = \frac{1}{16}$ (a formal non-integer continuation with $N_W = 4N_\psi = 1/4$), yields the unique nonnegative diagonal flat-branch fixed point:
   $$(\lambda_{x*}, g_{q*}, y_*^2) = \varepsilon\left(\frac{1}{17},\, -\frac{1}{34},\, \frac{8}{17}\right), \qquad V_0(a, b, c) = \frac{(4\pi)^2\varepsilon}{136}\bigl[(a^2 - b^2)^2 + (b^2 - c^2)^2 + (c^2 - a^2)^2\bigr] \ge 0,$$
   verified directly against all three leading fixed-point equations in `verify.py`. Higher-loop lifting along this formal $N_\psi = 1/16$ diagonal branch is not analyzed here.

---

## 4. Theorem 3 — All-Orders Perturbative Decoupling for Purely Scalar Fixed Points in $d = 4 - \varepsilon$

Rychkov and Stergiou [6] (Sec. 2) proved that at **one loop** in $d = 4 - \varepsilon$, any real multiscalar fixed point with $\lambda_{1111}^{(1)} = 0$ satisfies $\lambda_{1jmn}^{(1)} = 0$ for all $j, m, n$, so $\phi_1$ decouples as a free scalar at $O(\varepsilon)$. The following theorem extends this decoupling statement to **all orders** in the formal $\varepsilon$-expansion.

**Theorem 3.** *Let $\lambda_{ijkl}(\varepsilon) = \sum_{r=1}^\infty \lambda_{ijkl}^{(r)}\varepsilon^r$ be any real formal power-series solution to $\beta_{ijkl}(\lambda(\varepsilon)) = 0$ (all loop orders, in $\overline{\mathrm{MS}}$) for $N$ real scalars in $d = 4 - \varepsilon$, with finite $N$. Fix a unit vector $e_1$ (after any formal $O(N)$ rotation $R(\varepsilon)$ mapping a candidate ray to $e_1$). If $\phi_1$ is not completely decoupled to all orders in $\varepsilon$, let*
$$k := \min\bigl\{r \ge 1 : \exists\, j,m,n \in \{1,\dots,N\},\; \lambda_{1jmn}^{(r)} \neq 0\bigr\} < \infty,$$
$$s := \min\bigl\{r \ge 1 : \exists\, m,n \in \{1,\dots,N\},\; \lambda_{11mn}^{(r)} \neq 0\bigr\},$$
$$t := \min\bigl\{r \ge 1 : \exists\, e \neq 1,\; \lambda_{111e}^{(r)} \neq 0\bigr\}, \qquad r_0 := \min\bigl\{r \ge 1 : \lambda_{1111}^{(r)} \neq 0\bigr\}.$$
*(Using $\min \emptyset = +\infty$.) Then:*
1. $k \le s \le 2k - 1$;
2. $t \ge s + k - 1$ *and* $r_0 \ge 2s - 1$;
3. *For $k = 1$ (so $s = 1$), $\lambda_{1111}^{(1)} = \frac{3}{16\pi^2}\sum_{m,n=1}^N (\lambda_{11mn}^{(1)})^2 > 0$. For $k \ge 2$, $\lambda_{1111}^{(r)} = 0$ for all $1 \le r < 2s - 1$ and*
   $$\lambda_{1111}^{(2s - 1)} = \frac{3}{16\pi^2}\sum_{m,n=2}^N \bigl(\lambda_{11mn}^{(s)}\bigr)^2 > 0.$$
*In particular, $\lambda_{1111}(\varepsilon) \equiv 0$ to all orders in $\varepsilon$ if and only if $\lambda_{1jmn}(\varepsilon) \equiv 0$ for all $j, m, n$ and all orders in $\varepsilon$.*

**Proof.** Rescale $\lambda \mapsto (4\pi)^2\lambda$ so that $\beta_{ijkl} = -\varepsilon\lambda_{ijkl} + \Lambda_{ijkl} + \sum_{L\ge 2}\beta_{ijkl}^{(L)} + (\gamma_{im}\lambda_{mjkl} + \text{3 perms}) = 0$. Let $a_j$ ($j \in \{0,1,2,3,4\}$) denote the number of vertices in a connected 1PI graph carrying exactly $j$ indices equal to $1$, and $I_1 \ge 0$ the number of internal $\phi_1$ propagators. Then $\sum_{j=0}^4 a_j = L + 1$ for an $L$-loop 4-point graph, and $\sum_{j=1}^4 j a_j = n_{\mathrm{ext},1} + 2I_1$. Every vertex has $\varepsilon$-order at least $1, k, s, t, r_0$ for $j = 0,1,2,3,4$, respectively. In any 1PI wavefunction-renormalization diagram contributing to $\gamma_{1m}$ ($L \ge 2$), the two external legs cannot attach to the same quartic vertex (the diagram would be momentum-independent and vanish in $\overline{\mathrm{MS}}$), so the external $1$-leg sits on a vertex of order $\ge k$ and the other external leg sits on a distinct vertex of order $\ge k$ (if $m = 1$) or $\ge 1$ (if $m \neq 1$). Hence $\operatorname{ord}(\gamma_{11}) \ge 2k$, $\operatorname{ord}(\gamma_{1m}) \ge k + 1$ ($m \neq 1$), and $\operatorname{ord}(\gamma_{em}) \ge 2$ ($e,m \neq 1$).

*(1) Proof of $k \le s \le 2k - 1$.* Clearly $s \ge k$. Suppose for contradiction that $s \ge 2k$, and examine $\beta_{11ab} = 0$ ($a, b \in \{1,\dots,N\}$) at order $\varepsilon^{2k}$:
- $-\varepsilon\lambda_{11ab}$ has order $\ge 2k + 1$.
- For any $L \ge 2$ graph ($\sum a_j \ge 3$, $\sum j a_j \ge 2$), if $a_2 + a_3 + a_4 \ge 1$ then $E \ge 2k + 2$; otherwise $a_1 \ge 2$ and $\sum a_j \ge 3$, giving $E \ge 2k + 1$.
- All anomalous-dimension terms have order $\ge \min(2k + 2k, (k+1) + k, 2 + 2k) = 2k + 1$.
- At $L = 1$, $\Lambda_{11ab} = \lambda_{11mn}\lambda_{abmn} + 2\lambda_{1amn}\lambda_{1bmn}$, where the first term has order $\ge 2k + 1$.
Thus $0 = 2\sum_{m,n=1}^N \lambda_{1amn}^{(k)}\lambda_{1bmn}^{(k)}$ for all $a, b$. Tracing over $a = b$ gives $\sum_{a,m,n}(\lambda_{1amn}^{(k)})^2 = 0$, contradicting the definition of $k$.

*(2) Proof of $r_0 \ge 2s - 1$ and $t \ge s + k - 1$.* For $k = 1$, $s = 1$, so $2s - 1 = s + k - 1 = 1$, which is immediate from $r_0, t \ge s$. Now assume $k \ge 2$. First note that $r_0 \ge s$ and $t \ge s$ by definition of $s$.
- Consider $\beta_{1111} = 0$ at order $r_0 + 1$ assuming $r_0 < 2s - 1$: $-\varepsilon\lambda_{1111}^{(r_0)}$ has order $r_0 + 1$. Any connected $L \ge 1$ graph with $a_4 \ge 1$ cannot consist solely of the $a_4$ vertex, so it has at least one additional vertex of order $\ge 1$, giving $E \ge r_0 + 1$ — and since all four legs of the $a_4$ vertex carry index $1$, connectedness requires $I_1 \ge 1$ and hence a second vertex with $j \ge 1$ of order $\ge k \ge 2$, giving $E \ge r_0 + k \ge r_0 + 2$. Any $L = 1$ graph with $a_4 = 0$ either has $a_2 = 2$ ($E = 2s \ge r_0 + 2$), $a_3 = 2$ ($E = 2t \ge 2s \ge r_0 + 2$), or $(a_3, a_1) = (1, 1)$ (impossible for a connected 1PI graph at $L = 1$: with $I_1 = 0$ all four external $1$-legs cannot attach—the $a_3$ vertex takes three and the $a_1$ vertex takes one, leaving $1$ and $3$ remaining legs respectively, which cannot form two internal lines between the two vertices without a tadpole/1PR topology). Any $L \ge 2$ graph with $a_4 = 0$ satisfies: if $a_3 \ge 2$, $E \ge 2t + 1 \ge 2s + 1$; if $a_3 = 1, a_2 \ge 1$, $E \ge t + s + 1 \ge 2s + 1$; if $a_3 = 1, a_2 = 0$, then $a_1 \ge 1$ so $E \ge t + k + 1 \ge r_0 + k + 1 \ge r_0 + 3$ (if $r_0 \le t$) or $E \ge (s + k - 1) + k + 1 = s + 2k \ge 2s + 1$ (if $t \ge s + k - 1$); if $a_3 = 0$, then $a_2 \ge 2$ gives $E \ge 2s + 1$, $a_2 = 1$ forces $a_1 \ge 2$ giving $E \ge s + 2k \ge 2s + 1$, and $a_2 = 0$ forces $a_1 \ge 4$ giving $E \ge 4k \ge 2s + 2$. Finally, $\gamma_{11}\lambda_{1111}$ has order $\ge r_0 + 2k$, and $\gamma_{1e}\lambda_{e111}$ ($e \neq 1$) has order $\ge k + 1 + t$ (which exceeds $r_0 + 1$ whenever $r_0 \le t$ or $t \ge s + k - 1$).
- Consider $\beta_{111e} = 0$ ($e \neq 1$) at order $t + 1$ assuming $t < s + k - 1$ and $t < r_0$: $-\varepsilon\lambda_{111e}^{(t)}$ has order $t + 1$. Any $L \ge 1$ graph with $a_3 \ge 1$ has $E \ge t + 2$ (if $a_3 = 1$ and $L = 1$, a 4-point graph cannot carry 3 external $1$-legs and 1 external $e$-leg on one vertex and remain connected). Any graph with $a_4 \ge 1$ cannot put the external $e$-leg on the $a_4$ vertex, so $I_1 \ge 1$ and $\sum j a_j \ge 5$, forcing a second vertex with $j \ge 1$ and hence $E \ge r_0 + k \ge t + k + 1 \ge t + 3$. Any graph with $a_3 = a_4 = 0$ has $2a_2 + a_1 \ge 3$, so either $a_2 \ge 2$ ($E \ge 2s \ge s + k$), $a_2 = 1, a_1 \ge 1$ ($E \ge s + k$), or $a_1 \ge 3$ ($E \ge 3k \ge s + k + 1$), all strictly greater than $t + 1$. The $\gamma$-terms have orders $\ge \min(2k + t,\, k + 1 + s,\, k + 1 + r_0,\, 2 + t) \ge t + 2$.
Combining both cases yields a contradiction unless $r_0 \ge 2s - 1$ and $t \ge s + k - 1$ (since if $r_0 \ge 2s - 1$, then $r_0 \ge s + k - 1$, so any $t < s + k - 1$ automatically satisfies $t < r_0$).

*(3) Positivity of $\lambda_{1111}^{(2s-1)}$.* Setting order $2s$ in $\beta_{1111} = 0$ using (2) and the exact same vertex-count bounds (every $L \ge 2$ graph has $E \ge 2s + 1$, every $\gamma$-term has order $\ge 2s + 1$, and for $k \ge 2$ every $L = 1$ graph except $a_2 = 2$ has $E \ge 2s + 1$; for $k = 1$ the $a_2 = 2$ sum includes $m,n = 1$ terms) gives
$$\lambda_{1111}^{(2s-1)} = \frac{3}{16\pi^2}\sum_{m,n}\bigl(\lambda_{11mn}^{(s)}\bigr)^2 > 0,$$
with the sum running over $m, n \in \{2,\dots,N\}$ for $k \ge 2$ and over $\{1,\dots,N\}$ for $k = 1$. $\square$

`verify.py` cross-checks all $147{,}732$ integer vertex-distribution tuples $(a_0,\dots,a_4)$ for $1 \le k \le 12$, $k \le s \le 2k - 1$, $2 \le L \le 7$, plus exact SymPy two-loop tensor evaluations at $N = 3$ for $(k, s) \in \{(1,1), (2,2), (2,3), (3,5)\}$.

**Honest scope remark (connection to $V_{\mathrm{eff}}$):** For $s = 1$, $V_0(e_1) = \frac{1}{24}\lambda_{1111}^{(1)}\varepsilon > 0$ strictly dominates $V_1(e_1) = O(\varepsilon^2\ln\varepsilon)$ and all higher loops. For $k \ge 2$ ($s \in [k, 2k - 1]$), every $L$-loop 1PI vacuum bubble built from massive propagators at scale $M^2 = O(\varepsilon^s)$, $n_3$ cubic vertices ($O(\varepsilon^k)$), and $n_4$ quartic vertices ($O(\varepsilon)$) scales at least as $O(\varepsilon^{2s}\ln\varepsilon)$ (for $n_3 \le 4$: $kn_3 + n_4 + \frac{s}{2}(4 - n_3) = 2s + n_4 + n_3(k - s/2) \ge 2s$), strictly subleading to $\frac{1}{24}\lambda_{1111}^{(2s-1)}\varepsilon^{2s-1}$. If $\ker M^{(s)}$ contains interacting massless modes not gapped by $O(\varepsilon^{2k-1})$, possible non-analytic IR resummations are outside the pure formal $\beta$-function statement above.

---

## 5. Theorem 4 — General One-Loop Gauge–Yukawa–Scalar Supertrace Identity, Bosonic No-Go, and Litim–Sannino Check

Consider a general renormalizable unitary gauge–Yukawa–scalar theory in $d = 4 - \varepsilon$ with real scalars $\phi_a$ ($a = 1,\dots,N$), Weyl fermions $\psi_I$, and compact gauge group $G$ with couplings $g_A$ and purely imaginary antisymmetric Hermitian generators $\theta^A = i T^A$ (any Abelian kinetic mixing is first removed by a $GL(r)$ transformation on the $U(1)$ factors). In the normalization $V_0 = \frac{1}{4!}\lambda_{abcd}\phi_a\phi_b\phi_c\phi_d$ and Landau gauge, the Machacek–Vaughn one-loop quartic $\beta$-function [12] is
$$(4\pi)^2\beta_{abcd}^{(1)} = -(4\pi)^2\varepsilon\lambda_{abcd} + \Lambda_{abcd} - 2 H_{abcd} + 3 G_{abcd} + \bigl(\gamma_{am}^{(1)}\lambda_{mbcd} + \text{3 perms}\bigr),$$
where $\Lambda_{abcd} = \frac{1}{8}\sum_{\mathrm{perm}}\lambda_{abmn}\lambda_{cdmn}$, $H_{abcd} = \frac{1}{2}\sum_{\mathrm{perm}}\operatorname{Tr}(Y_a Y_b^\dagger Y_c Y_d^\dagger)$ (for two-component Weyl spinors with $\mathcal{L}_Y = -\frac{1}{2}Y_{IJ}^a\phi_a\psi_I\psi_J + \mathrm{h.c.}$), $G_{abcd} = \frac{1}{8}\sum_{\mathrm{perm}}\sum_{A,B} g_A^2 g_B^2 \{\theta^A,\theta^B\}_{ab}\{\theta^A,\theta^B\}_{cd}$, and $\gamma_{ae}^{(1)} = \frac{1}{2}\operatorname{Tr}(Y_a^\dagger Y_e + Y_e^\dagger Y_a) - 3\sum_A g_A^2(\theta^A\theta^A)_{ae}$ [10, 12].

Contracting $\beta_{abcd}^{(1)} = 0$ with any classical flat ray $v$ satisfying $V_0(v) = 0$ and $\nabla V_0(v) = 0$ ($\lambda_{abcd}v_bv_cv_d = 0$) annihilates both the $-\varepsilon\lambda$ and $\gamma^{(1)}\lambda$ terms and yields identically the one-loop Coleman–Weinberg supertrace condition:
$$0 = 12\Bigl[\operatorname{Tr}\bigl(M_S(v)^4\bigr) + 3\operatorname{Tr}\bigl(M_V(v)^4\bigr) - 2\operatorname{Tr}\bigl(M_F(v)^4\bigr)\Bigr] = 12\,\operatorname{STr}\bigl(\mathcal{M}(v)^4\bigr),$$
where $(M_S^2(v))_{mn} = \frac{1}{2}\lambda_{abmn}v_av_b$, $(M_V^2(v))^{AB} = \frac{1}{2}g_Ag_B v^T\{\theta^A,\theta^B\}v$, and $(M_F^\dagger M_F(v))_{IJ} = (Y_a^\dagger Y_b)_{IJ}v_av_b$.

**Corollary (Purely Bosonic Gauge–Scalar One-Loop Decoupling Theorem).** *In any unitary purely bosonic gauge–scalar theory ($Y_a \equiv 0$) in $d = 4 - \varepsilon$, at any one-loop fixed point $\beta_{abcd}^{(1)} = 0$, every classical flat ray $v \neq 0$ with $V_0(v) = 0$ and $\nabla V_0(v) = 0$ forces the field along $v$ (rotated to $e_1$) to be a completely decoupled free gauge-singlet scalar:* $\theta^A e_1 = 0$ *(for all active generators with $g_A \neq 0$) and $\lambda_{1jmn} = 0$ for all $j, m, n$.*

**Proof.** Rotate $v \mapsto e_1$. Since $\operatorname{Tr}(M_S(e_1)^4) + 3\operatorname{Tr}(M_V(e_1)^4) = 0$ is a sum of squares of real symmetric matrices, $M_S(e_1) = 0$ (hence $\lambda_{11mn} = 0$ for all $m, n$) and $M_V(e_1)^2 = 0$. From $(M_V^2(e_1))^{AA} = g_A^2 \|\theta^A e_1\|^2 = 0$, every active generator satisfies $\theta^A e_1 = 0$ (equivalently $g_A \theta^A e_1 = 0$ for all $A$; hence $(\theta^A)_{1k} = 0$ by Hermiticity for all active $A$, so $g_A^2 g_B^2 \{\theta^A, \theta^B\}_{1k} = 0$ and $g_A^2 (\theta^A\theta^A)_{1k} = 0$ for all $A, B, k$). Evaluating $\beta_{11jj}^{(1)} = 0$ for each $j \in \{1,\dots,N\}$, the $-\varepsilon\lambda$, $\gamma^{(1)}\lambda$, and $G_{11jj}$ terms all vanish identically, leaving $2\sum_{m,n=1}^N \lambda_{1jmn}^2 = 0$ and thus $\lambda_{1jmn} = 0$ for all $j, m, n$. $\square$

`verify.py` confirms the exact $G_{abcd}$ coefficients against Coleman–Weinberg scalar QED ($6q^4 e^4$) and the Standard Model $SU(2)\times U(1)_Y$ Higgs doublet ($\frac{9}{8}g_2^4 + \frac{3}{4}g_2^2 g_1^2 + \frac{3}{8}g_1^4$), the exact Weyl-Yukawa coefficients against both a single Dirac fermion ($-2H_{0000} = -48h^4$, $\gamma_{00}^{(1)} = 2h^2$) and the Standard Model top Yukawa ($-2H_{3333} = -36y_t^4$, $\gamma_{33,Y}^{(1)} = 3y_t^2$), and exact vanishing of $G_{00jj}$ and $\gamma_{0j}^{(1)}$ for generic 4-component purely imaginary antisymmetric generators annihilating $e_0$.

**Explicit $d = 4$ Gauge–Yukawa–Scalar Verification Check (Litim–Sannino UV CFT [8] / Litim–Mojaza–Sannino [9]).** In the Veneziano-limit $SU(N_c)$ gauge–Yukawa–scalar CFT with $\varepsilon_{\mathrm{LS}} = N_f/N_c - 11/2 \ll 1$, the unique stable perturbative UV fixed point `FP_1` satisfies (at leading order in $\varepsilon_{\mathrm{LS}}$, subsection "Next-to-next-to-leading order" of [8]; Eq. (2.9) of [9]):
$$\alpha_{y}^* = \frac{4}{19}\varepsilon_{\mathrm{LS}}, \qquad \alpha_{h1}^* = \frac{\sqrt{23} - 1}{19}\varepsilon_{\mathrm{LS}}, \qquad \alpha_{v1}^* = -\frac{2\sqrt{23} - \sqrt{20 + 6\sqrt{23}}}{19}\varepsilon_{\mathrm{LS}}.$$
Vacuum stability and the absence of flat directions ($\alpha_{h1}^* > 0$ and $\alpha_{h1}^* + \alpha_{v1}^* > 0$ for $\varepsilon_{\mathrm{LS}} > 0$) were already established in Section 3.2 (Eq. (3.4) and Table II; labeled Sec. III.B in the `arXiv:1501.03061v2` PDF) of Litim–Mojaza–Sannino [9], together with the Coleman–Weinberg radiative stability analysis in subsequent subsections of [9]. As an independent algebraic and ball-arithmetic check of that result, the identity $(20 + 6\sqrt{23}) - (\sqrt{23} + 1)^2 = 4(\sqrt{23} - 1) > 0$ verifies $\alpha_{h1}^* + \alpha_{v1}^* > 0$ directly, with outward-rounded `flint.arb` enclosures:
$$\alpha_{h1}^*/\varepsilon_{\mathrm{LS}} \in [0.19978060649014,\, 0.19978060649015], \qquad \alpha_{v1}^*/\varepsilon_{\mathrm{LS}} \in [-0.13725019708060,\, -0.13725019708059],$$
$$(\alpha_{h1}^* + \alpha_{v1}^*)/\varepsilon_{\mathrm{LS}} \in [0.06253040940954,\, 0.06253040940955], \qquad \frac{\alpha_{h1}^* + \alpha_{v1}^*}{\alpha_{h1}^*} \in [0.31299539283674,\, 0.31299539283675].$$

---

## 6. Theorem 5 — Exact Finite-$N$ Lifting and Normalization Audit in the $O(N) \times O(N)$ Biconical Model ($d = 4 - \varepsilon$)

To quantify the lifting noted qualitatively in Section 3.5 of [2] (see also [7, 15, 16] for related large-$N$ approximate flat directions), write the $O(N)\times O(N)$-symmetric quartic potential as
$$V(\vec\phi_1, \vec\phi_2) = \frac{\ell}{4}\bigl((\vec\phi_1^2)^2 + (\vec\phi_2^2)^2\bigr) + \frac{g}{2}\vec\phi_1^2\vec\phi_2^2.$$
In units of $(4\pi)^{-2}$, the exact one-loop $\beta$-functions (cross-checked by tensor evaluation at $N = 2, 3$ in `verify.py`) are
$$\beta_{\tilde\ell}^{(1)} = -\varepsilon\tilde\ell + 2(N + 8)\tilde\ell^2 + 2N\tilde g^2, \qquad \beta_{\tilde g}^{(1)} = -\varepsilon\tilde g + 4(N + 2)\tilde\ell\tilde g + 8\tilde g^2.$$

**Known fixed point and positivity (Osborn–Stergiou [17]).** This $S_2 \ltimes O(N)^2$ theory is the $n = 2$, $m = N$ (total field count $N_{\mathrm{tot}} = 2N$) specialization of the $MN$ model analyzed by Osborn and Stergiou (`arXiv:1707.06165v7` [17], Eq. (5.100) and Section 5.2.2). In their convention $V = \frac{1}{8}\lambda(\vec\phi_1^2 + \vec\phi_2^2)^2 + \frac{1}{24}g\bigl[(\vec\phi_1^2)^2 + (\vec\phi_2^2)^2 - \frac{N+2}{2N+2}(\vec\phi_1^2 + \vec\phi_2^2)^2\bigr]$ (rescaled by $(4\pi)^2$), Eq. (5.100) gives
$$\lambda_{*-} = \frac{6(N_{\mathrm{tot}} - m)}{(N_{\mathrm{tot}} + 2)\bigl((m + 8)N_{\mathrm{tot}} - 16(m - 1)\bigr)}\,\varepsilon = \frac{3N}{2(N + 1)(N^2 + 8)}\,\varepsilon, \qquad g_{*-} = \frac{3(N_{\mathrm{tot}} - 4)}{(m + 8)N_{\mathrm{tot}} - 16(m - 1)}\,\varepsilon = \frac{3(N - 2)}{N^2 + 8}\,\varepsilon,$$
and Section 5.2.2 establishes strict positivity of the potential via $\lambda_{*-} > 0$ (since $(m + 8)N_{\mathrm{tot}} > 16(m - 1)$ for all $m, n > 1$) and $3n(N_{\mathrm{tot}} + 2)\lambda_{*-} > 2(n - 1)g_{*-}$ (when $g_{*-} > 0$, i.e., $N \ge 3$ at $n = 2$). Under the exact linear map $\tilde\ell = \frac{1}{2}\lambda + \frac{N}{12(N+1)}g$, $\tilde g = \frac{1}{2}\lambda - \frac{N+2}{12(N+1)}g$ (verified symbolically in `verify.py`), this known biconical fixed point (distinct from the Gaussian, decoupled $O(N)\oplus O(N)$, and isotropic $O(2N)$ fixed points for every finite $N \ge 3$ with $N \neq 4$, merging with $O(4)$ at $N = 2$ and with the decoupled $O(4)\oplus O(4)$ fixed point at $N = 4$) takes the form
$$\tilde\ell_* = \frac{N}{4(N^2 + 8)}\,\varepsilon, \qquad \tilde g_* = \frac{4 - N}{4(N^2 + 8)}\,\varepsilon,$$
with Osborn–Stergiou's positivity gap (at $n = 2$) reducing identically to $6(2N + 2)\lambda_{*-} - 2g_{*-} = 12(N + 1)(\tilde\ell_* + \tilde g_*) = \frac{12(N + 1)}{N^2 + 8}\varepsilon > 0$. Thus strict positivity $\tilde\ell_* > 0$ and $\tilde\ell_* + \tilde g_* = \frac{\varepsilon}{N^2 + 8} > 0$ for every finite $N \ge 3$ follows directly from [17].

**New explicit lifting, curvature-ratio, and normalization results beyond [17]:**
1. **Explicit lifting value and determinant margin:** At the known fixed point above, $\tilde\ell_*^2 - \tilde g_*^2 = \frac{N - 2}{2(N^2 + 8)^2}\varepsilon^2 > 0$, so the large-$N$ flat ray $|\vec\phi_1| = |\vec\phi_2| = v$ acquires the explicit positive potential $V_*(v, v) = \frac{(4\pi)^2\varepsilon}{2(N^2 + 8)}v^4 > 0$ for all finite $N \ge 3$.
2. **Exact curvature ratios:** In polar coordinates $(r_1, r_2) = R(\cos\theta, \sin\theta)$ around the fixed-radius minimum $\theta = \pi/4$, the ratio of radial-dilaton curvature to angular curvature is $\frac{V_{RR}}{R^{-2}V_{\theta\theta}} = \frac{3(\tilde\ell_* + \tilde g_*)}{2(\tilde\ell_* - \tilde g_*)} = \frac{3}{N - 2} > 0$; the ratio of the two Cartesian radial Hessian eigenvalues at $r_1 = r_2 = v$ is $\frac{3(\tilde\ell_* + \tilde g_*)}{3\tilde\ell_* - \tilde g_*} = \frac{3}{N - 1} > 0$. Both vanish only as $N \to \infty$.
3. **Normalization audit against Section 3.5 of [2]:** Mapping to $V = \frac{\lambda_{11}}{8N}(\vec\phi_1^2)^2 + \frac{\lambda_{22}}{8N}(\vec\phi_2^2)^2 + \frac{\lambda_{12}}{4N}\vec\phi_1^2\vec\phi_2^2$ gives $\lambda_{11} = \lambda_{22} = 2N\ell$ and $\lambda_{12} = 2Ng$, so
   $$\lambda_{11}^* = \frac{N^2}{2(N^2 + 8)}(16\pi^2\varepsilon) \xrightarrow{N\to\infty} 8\pi^2\varepsilon, \qquad \lambda_{11}^* + \lambda_{12}^* = \frac{2N}{N^2 + 8}(16\pi^2\varepsilon) = \frac{4}{N}\lambda_{11}^*.$$
   Writing $V = \frac{\lambda}{8N}(\vec\phi_1^2 - \vec\phi_2^2)^2 + \frac{\lambda'}{4N^2}\vec\phi_1^2\vec\phi_2^2$ therefore yields $\lambda = 8\pi^2\varepsilon$ and $\lambda' = 4\lambda = 32\pi^2\varepsilon$ at leading order in $\varepsilon$ and $1/N$ (whereas Section 3.5 of [2] prints $\lambda = 16\pi^2\varepsilon$ and $\lambda' = 8\lambda$, reflecting a factor-of-2 difference in both $\lambda$ and $\lambda'/\lambda$).

---

## 7. Honest Limitations and Open Questions

- **Not a general non-perturbative resolution:** None of Theorems 1–5 excludes a strongly coupled, non-perturbative, nonsupersymmetric CFT with an exact moduli space (e.g., in $d = 3$ or $d = 4$ outside the $\varepsilon$-expansion and without weak gauge/Yukawa coupling).
- **Yukawa + fermion generalizations and mixed/diagonal flat branches:** Theorem 4 rules out purely bosonic gauge–scalar one-loop flat directions, and Theorems 1–2 exhaust only the $x$-axis ansatz ($\tilde\lambda_x = 0$, $\tilde g > 0$) in the single-$O(N_y)$-quartet scalar–Yukawa family (the mixed-ray branch $\tilde\lambda_x > 0$, $\tilde\lambda_y > 0$, $\tilde g = -\sqrt{\tilde\lambda_x\tilde\lambda_y} < 0$, which admits the $(N_W, N_y) = (16, 2)$ one-loop solution $(\tilde\lambda_x, \tilde g, \tilde\lambda_y, \tilde H) = \varepsilon(1, -1, 1, 1)/22$, is not classified or lifted here); likewise, Section 3.4 does not analyze two-loop lifting on the formal-continuation diagonal flat branch $N_\psi = 1/16$ of the generalized real $ABC$ model. More general multiscalar–Yukawa–gauge theories with $2\operatorname{Tr}(M_F^4) = \operatorname{Tr}(M_S^4) + 3\operatorname{Tr}(M_V^4)$ at one loop are not classified here.
- **IR caveat in Theorem 3:** The all-orders decoupling proof is completely unconditional as a statement about $\beta_{ijkl}(\lambda(\varepsilon)) = 0$ and $\lambda_{1111}(\varepsilon)$, while linking $\lambda_{1111}^{(2s-1)} > 0$ directly to $V_{\mathrm{eff}}(e_1) > 0$ for $s \ge 2$ assumes no non-analytic IR resummation from un-gapped interacting modes in $\ker M^{(s)}$.
- **Physical 3d continuation of $(N_W, N_y) = (1, 4)$:** The unique integer $x$-axis solution $(N_W, N_y) = (1, 4)$ is a formal continuation from $d = 4 - \varepsilon$ to $d = 3$; its lifting is proved at $O(\varepsilon^2)$ (not non-perturbatively at $\varepsilon = 1$).
- **Large-$N_W$ perturbative control:** Along $(N_W, N_y^*(N_W))$ as $N_W \to \infty$, $\tilde g_2/\tilde g_1 \to -1/4$ and $\tilde\lambda_{y,2}/\tilde\lambda_{y,1} \to -3/2$ remain $O(1)$, so the two-loop expansion requires $\varepsilon \ll 1$ uniformly in $N_W$.

---

## 8. References

1. D. Poland and L. Rastelli, *Snowmass Topical Summary: Formal QFT*, Snowmass 2021 TF03 Summary (2022), https://arxiv.org/abs/2210.03128.
2. G. Cuomo, L. Rastelli, and A. Sharon, *Moduli spaces in CFT: large charge operators*, J. High Energ. Phys. **2024** (09) 185, https://doi.org/10.1007/JHEP09(2024)185, https://arxiv.org/abs/2406.19441.
3. G. Cuomo, L. Rastelli, and A. Sharon, *Moduli spaces in CFT: bootstrap equation in a perturbative example*, J. High Energ. Phys. **2024** (12) 144, https://doi.org/10.1007/JHEP12(2024)144, https://arxiv.org/abs/2406.02679.
4. S. Coleman and E. Weinberg, *Radiative Corrections as the Origin of Spontaneous Symmetry Breaking*, Phys. Rev. D **7**, 1888–1910 (1973), https://doi.org/10.1103/PhysRevD.7.1888.
5. L. Fei, S. Giombi, I. R. Klebanov, and G. Tarnopolsky, *Yukawa conformal field theories and emergent supersymmetry*, Prog. Theor. Exp. Phys. **2016**, 12C105, https://doi.org/10.1093/ptep/ptw120, https://arxiv.org/abs/1607.05316.
6. S. Rychkov and A. Stergiou, *General properties of multiscalar RG Flows in $d = 4 - \varepsilon$*, SciPost Phys. **6**, 008 (2019), https://doi.org/10.21468/SciPostPhys.6.1.008, https://arxiv.org/abs/1810.10541.
7. N. Chai, S. Chaudhuri, C. Choi, Z. Komargodski, E. Rabinovici, and M. Smolkin, *Thermal order in conformal theories*, Phys. Rev. D **102**, 065014 (2020), https://doi.org/10.1103/PhysRevD.102.065014, https://arxiv.org/abs/2005.03676.
8. D. F. Litim and F. Sannino, *Asymptotic safety guaranteed*, J. High Energ. Phys. **2014** (12) 178, https://doi.org/10.1007/JHEP12(2014)178, https://arxiv.org/abs/1406.2337.
9. D. F. Litim, M. Mojaza, and F. Sannino, *Vacuum stability of asymptotically safe gauge-Yukawa theories*, J. High Energ. Phys. **2016** (01) 081, https://doi.org/10.1007/JHEP01(2016)081, https://arxiv.org/abs/1501.03061.
10. M. E. Machacek and M. T. Vaughn, *Two-loop renormalization group equations in a general quantum field theory: (I). Wave function renormalization*, Nucl. Phys. B **222**, 83–103 (1983), https://doi.org/10.1016/0550-3213(83)90610-7.
11. M. E. Machacek and M. T. Vaughn, *Two-loop renormalization group equations in a general quantum field theory: (II). Yukawa couplings*, Nucl. Phys. B **236**, 221–232 (1984), https://doi.org/10.1016/0550-3213(84)90533-9.
12. M. E. Machacek and M. T. Vaughn, *Two-loop renormalization group equations in a general quantum field theory: (III). Scalar quartic couplings*, Nucl. Phys. B **249**, 70–92 (1985), https://doi.org/10.1016/0550-3213(85)90040-9.
13. I. Jack and H. Osborn, *Analogs of the $c$-theorem for four-dimensional renormalisable field theories*, Nucl. Phys. B **343**, 647–688 (1990), https://doi.org/10.1016/0550-3213(90)90584-Z.
14. D. Gaiotto, Z. Komargodski, and J. Wu, *Curious aspects of three-dimensional $\mathcal{N}=1$ SCFTs*, J. High Energ. Phys. **2018** (08) 004, https://doi.org/10.1007/JHEP08(2018)004, https://arxiv.org/abs/1804.02018.
15. E. Rabinovici, B. Saering, and W. A. Bardeen, *Critical surfaces and flat directions in a finite theory*, Phys. Rev. D **36**, 562–567 (1987), https://doi.org/10.1103/PhysRevD.36.562.
16. W. A. Bardeen, M. Moshe, and M. Bander, *Spontaneous Breaking of Scale Invariance and the Ultraviolet Fixed Point in $\mathrm{O}(N)$-Symmetric ($\varphi_3^6$) Theory*, Phys. Rev. Lett. **52**, 1188–1191 (1984), https://doi.org/10.1103/PhysRevLett.52.1188.
17. H. Osborn and A. Stergiou, *Seeking fixed points in multiple coupling scalar theories in the $\varepsilon$ expansion*, J. High Energ. Phys. **2018** (05) 051, https://doi.org/10.1007/JHEP05(2018)051, https://arxiv.org/abs/1707.06165.
