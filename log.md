# Verification Log — PC-011951

## 1. Duplicate Check

- Checked local accepted archive (`accepted.json`) and submission log (`submissions.json`) for `11951`, `vacuum moduli`, `nonsupersymmetric CFT`, `dilaton`, and `exact moduli`: **0 prior duplicates**.
- Checked live GitHub repository `OpenRSI-Foundation/physics-commons` (all issue and PR states) for `11951`, `PC-011951`, `moduli`, `dilaton`, `flat direction`, `nonsupersymmetric`, `non-supersymmetric`, `Coleman-Weinberg`, `supertrace`, `moduli space`, `2406.19441`, `2210.03128`, and `vacuum moduli`: **0 prior duplicates** (`#4089` is `PC-11953`, 4d $\mathcal{N}=2$ Coulomb branch classification; `#521` is `PC-4385`; `#2553` is `PC-4190`; `#730` is a JT receiver problem).

## 2. Literature Verification

Fetched and inspected primary arXiv TeX sources (`2210.03128`, `2406.02679`, `2406.19441`, `1607.05316`, `1810.10541`, `2005.03676`, `1406.2337`) plus the INSPIRE PDF for `2406.02679`. Crossref-verified DOIs for all cited journal articles and corrected two initial JHEP article numbers prior to writing (`2406.02679` is JHEP **12** (2024) 144, `2406.19441` is JHEP **09** (2024) 185, `1501.03061` is JHEP **01** (2016) 081). Confirmed HTTP 200 on all 10 cited arXiv/INSPIRE URLs.

## 3. Data Audit & Analytical Derivation

- Scrubbed all 6 input shards ($6 \times 2048 = 12{,}288$ rows) into `data/audited_samples.json.gz` (673,208 bytes), stripping all run/path/identifier metadata; verified zero forbidden substrings inside the compressed archive.
- Verified `verify.py` reproduces all 6 columns of all 12,288 rows with `0.0` maximum absolute error, flags the `logcoef` factor-of-2 convention ($\ln(x^2)$ vs $\ln x$), confirms all 384 supertrace-locus rows are IEEE-754 roundoff (strictly outward interval $[1.185\times 10^{-20}, 3.609\times 10^{-16}]$), confirms all 11,904 detuned rows match $10^4\ln(100)|\mathrm{logcoef}|$ to relative error $\le 2.707\times 10^{-13}$, and confirms 12,288 / 12,288 rows have negative tree-level quartic counterterm $\lambda_x(1) = -4c_{\mathrm{ct}} < 0$ ($c_{\mathrm{ct}} \in [1.097351449\times 10^{-9}, 2.515657624\times 10^{-5}]$ on $k=0$).
- Caught and resolved three subtle bugs during derivation/verification:
  1. Factor-of-2 cross-term in $\beta_g^{(1)}$ ($8g^2$ rather than $4g^2$, cross-checked against $O(2)$ symmetry and $O(N_y + 1)$ limit).
  2. In `O(N) x O(N)` Hessian ratios, distinguished the polar curvature ratio $3/(N-2)$ from the Cartesian radial Hessian ratio $3/(N-1)$ and verified both against SymPy.
  3. In Theorem 3, separated the $k = s = 1$ case (where $\lambda_{1111}^{(1)}, \lambda_{111e}^{(1)}$ enter the positive sum) from $k \ge 2$ (where they are strictly higher order) and enforced the exact contradiction hypothesis $\operatorname{ord}(\lambda_{11mn}) \ge 2k$ in the $\beta_{11ab}$ combinatorial check.
- Also noted the factor-of-2 normalization difference in `arXiv:2406.19441` Sec. 3.5 ($\lambda = 8\pi^2\varepsilon$, $\lambda' = 4\lambda$ vs printed $\lambda = 16\pi^2\varepsilon$, $\lambda' = 8\lambda$) and the exact large-$N_W$ shift $\tilde H_2 = 4N_W^{-2} + O(N_W^{-3})$ (partial cancellation of $-6N_W\tilde H_1^3$ by $+2N_y\tilde g_1^2\tilde H_1$).
- Caught and cleaned a draft formula typo inside `proof.md` Sec. 2.2 ($\beta_{\tilde g}^{(2)}$) before final verification, verified exact section/label references in `1607.05316`, `1406.2337`, `1810.10541`, `2210.03128`, and `2406.02679`, and corrected Reference 1 (`2210.03128`) authors to D. Poland and L. Rastelli directly from the arXiv TeX source.

## 4. Verification & Tamper Tests

- `sh verify.sh` exited `0`, byte-identical to `check_output.txt`, emitting `SUMMARY_JSON` with `"status": "PASS"` and `4/4` internal tamper tests passed.
- External tamper test in scratch directory (mutating one archived value in `data/audited_samples.json.gz`) exited non-zero, confirming the verifier rejects corrupted data.
- Verified zero trailing whitespace and zero private paths/emails/usernames/job IDs/task markers across all deliverable files including inside `data/audited_samples.json.gz`.

## 5. Independent Audit Remediation

Addressed all 4 substantive defects and 7 minor items identified during independent referee review:
1. Corrected large-$N_W$ ratio $\tilde\lambda_{y,2}/\tilde\lambda_{y,1} \to -3/2$ (was $-2$) and added symbolic + $N_W = 10^5$ numerical assertions for both $\tilde g_2/\tilde g_1 \to -1/4$ and $\tilde\lambda_{y,2}/\tilde\lambda_{y,1} \to -3/2$ in `verify.py`.
2. Corrected Theorem 4 two-component Weyl Machacek–Vaughn factors to $H_{abcd} = \frac{1}{2}\sum_{\mathrm{perm}}\operatorname{Tr}(Y_a Y_b^\dagger Y_c Y_d^\dagger)$ and $\gamma_{ae}^{(1)} = \frac{1}{2}\operatorname{Tr}(Y_a^\dagger Y_e + Y_e^\dagger Y_a) - 3\sum_A g_A^2(\theta^A\theta^A)_{ae}$, adding Dirac and SM top-Yukawa checks in `verify.py`.
3. Qualified Theorem 5 distinctness as $N \ge 3$ with $N \neq 4$ (merging with $O(4)$ at $N=2$ and decoupled $O(4)\oplus O(4)$ at $N=4$), with assertions in `verify.py`.
4. Replaced nearest-rounded `on_locus_abs_ct_bounds` and `on_locus_res` endpoints with strictly outward `Decimal` `ROUND_FLOOR`/`ROUND_CEILING` helpers (`arb_floor_sci`, `arb_ceil_sci`, `float_floor_sci`, `float_ceil_sci`, hardened `arb_bounds` at 80 dps with containment assertions): `on_locus_res_bounds = ["1.185e-20", "3.609e-16"]` and `on_locus_abs_ct_bounds = ["1.097351449e-9", "2.515657624e-5"]`.
5. Folded in all 7 minor fixes: `N_W` and `2(4\pi)^4` prefactor in `candidate.json`; `+ O(\tilde h^8)` in `proof.md` §2.3; bracket-scoped uniqueness and sign changes of $c_2$ below $N_W^{(\mathrm{pole})}$; connectedness and `L = 1` `(a_3, a_1) = (1, 1)` clarifications in Theorem 3; active-generator qualification in Theorem 4; body citations of Refs. [14, 15, 16]; exact characteristic polynomial `(t - 1)(343t^3 - 399t - 16)/343` with 2-positive / 2-negative real-eigenvalue assertions in `verify.py`.

## 6. Revision 1 Remediation

Addressed all three points raised in review on Physics Commons issue `#4307`:
1. **Scalar–Yukawa mixed-ray scope (Theorems 1–2, even-$N_W$ corollary):** Restricted all one-loop flat-direction exclusions and uniqueness statements in Theorems 1–2 (including the $N_y = 1$ exclusion and the even-$N_W$ corollary) strictly to the $x$-axis ansatz $\tilde\lambda_x = 0$, $\tilde g > 0$. Added direct SymPy verification in `verify.py` of the mixed-ray witness $(N_W, N_y) = (16, 2)$ with $(\tilde\lambda_x, \tilde g, \tilde\lambda_y, \tilde H) = \varepsilon(1, -1, 1, 1)/22$ (all four one-loop fixed-point equations vanish identically, $V_0 = \frac{(4\pi)^2\varepsilon}{88}(x^2 - \vec{y}^2)^2 \ge 0$).
2. **Real $ABC$ diagonal flat branch (Section 3.4):** Restricted the $N_\psi = 1/4$ uniqueness statement strictly to the coordinate-axis ansatz ($\lambda_x = 0$, $g_q > 0$). Added exact SymPy analysis and verification of the diagonal flat branch $g_q = -\lambda_x/2$, $\lambda_x > 0$ in formal continuation to all real $N_\psi > 0$, confirming the unique nonnegative solution $N_\psi = 1/16$ at $(\lambda_x, g_q, y^2) = \varepsilon(1/17, -1/34, 8/17)$ with $V_0 = \frac{(4\pi)^2\varepsilon}{136}[(a^2-b^2)^2 + (b^2-c^2)^2 + (c^2-a^2)^2] \ge 0$ vanishing along $|a| = |b| = |c|$.
3. **Prior-result attribution (Theorems 4 and 5):** Downloaded and inspected `arXiv:1707.06165v7` (TeX source + PDF, plus Crossref metadata for `10.1007/JHEP05(2018)051`) and `arXiv:1501.03061` (TeX source + PDF, plus Crossref metadata for `10.1007/JHEP01(2016)081`) outside the repository. Credited Osborn–Stergiou [17] (`arXiv:1707.06165v7`, Eq. (5.100) with $n = 2$ and Section 5.2.2) explicitly for the biconical $MN$-model fixed point and its strict positivity (verified symbolically in `verify.py`), isolating the new contributions (finite-$N$ lifting potential $V_*(v,v)$, determinant margin, polar/Cartesian curvature ratios, and factor-of-2 normalization audit vs `arXiv:2406.19441` Sec. 3.5). Reframed the Litim–Sannino positive ratio in Theorem 4 as an independent algebraic and ball-arithmetic check of Litim–Mojaza–Sannino `arXiv:1501.03061` Sec. 3.2 (Eq. (3.4) and Table II; Sec. III.B in the `arXiv:1501.03061v2` PDF).
