# PC-011951: Exact Obstructions, Diophantine Classification, and Two-Loop Lifting of Flat Directions in Perturbative Nonsupersymmetric CFTs

**Claim type:** `partial_result`

This package gives a rigorous partial resolution of **PC-011951** (*Exact vacuum moduli in an interacting nonsupersymmetric CFT*). The full non-perturbative question for general local, unitary, interacting nonsupersymmetric CFTs remains open.

## Key Results

1. **Complete audit and two-loop disqualification of the one-loop Coleman–Weinberg diagnostic (`data/audited_samples.json.gz`, 12,288 rows):** Reproduces all 6 columns across all $6 \times 2048$ parameter points to `0.0` maximum error; documents the factor-of-2 `logcoef` convention ($\ln(x^2)$ vs $\ln x$), shows that all 384 supertrace-locus residuals lie strictly inside the outward-rounded interval $[1.185\times 10^{-20}, 3.609\times 10^{-16}]$ (pure IEEE-754 cancellation roundoff) while all 11,904 detuned residuals equal $10^4\ln(100)|\mathrm{logcoef}|$; proves that all 12,288 / 12,288 rows require a negative tree-level quartic counterterm $\lambda_x(1) = -4c_{\mathrm{ct}} < 0$ ($c_{\mathrm{ct}} \in [1.097351449\times 10^{-9}, 2.515657624\times 10^{-5}]$ on $k=0$); proves no fixed point exists in $d = 4$, and no one-loop fixed point exists on the $x$-axis ansatz ($\tilde\lambda_x = 0$, $\tilde g > 0$) in $d = 4 - \varepsilon$ for $N_y = 1$ and any real $n > 0$ (via $P_1(s) = (10s - 3)^2 + s^2(8s - 1) > 0$); and derives the exact two-loop lifting $\beta_{\tilde\lambda_x}^{(2)} = 64n(1 - 2\sqrt{n})\tilde h^6 < 0$ plus positive $x^4\ln^2 x$ RG-improvement coefficient for all $n \ge 1, \tilde\lambda_y \ge 0$.
2. **Complete Diophantine classification ($x$-axis ansatz) and two-loop lifting in the $O(N_y)$-generalized scalar–Yukawa model ($d = 4 - \varepsilon$):** Proves that over all $(N_W, N_y) \in \mathbb{N}^2$, within the $x$-axis ansatz $\tilde\lambda_x = 0$, $\tilde g > 0$, $(N_W, N_y) = (1, 4)$ is the **unique** integer one-loop flat-direction fixed point (so zero integer 4d fermion counts $N_W \in 2\mathbb{N}$ qualify on this ansatz; outside it, the mixed-ray witness $(N_W, N_y) = (16, 2)$ with $(\tilde\lambda_x, \tilde g, \tilde\lambda_y, \tilde H) = \varepsilon(1, -1, 1, 1)/22$ solves all four one-loop fixed-point equations with $V_0 = \frac{(4\pi)^2\varepsilon}{88}(x^2 - \vec{y}^2)^2 \ge 0$); proves the unique $x$-axis integer point $(1, 4)$ is strictly lifted at two loops with scheme-independent effective-potential coefficient $c_2(1) = \frac{229}{4704} - \frac{\ln 2}{196} \in [0.045145507582177, 0.045145507582178] > 0$; derives exact large-$N_W$ asymptotics $c_2(N_W) = \frac{1 - 2\ln 2}{4N_W} + O(N_W^{-2}) < 0$ with outward-rounded enclosures of the Jacobian pole $N_W^{(\mathrm{pole})} \in [0.937274690404875, 0.937274690404876]$ and smooth zero $N_W^{(0)} \in [33.745369535474939, 33.745369535474940]$; and in the generalized real $ABC$ family proves $N_\psi = 1/4$ (3d $\mathcal{N}=1$ SUSY) is unique on the coordinate-axis ansatz ($\lambda_x = 0$, $g_q > 0$), while the formal continuation to all real $N_\psi > 0$ also admits the unique nonnegative diagonal flat branch $N_\psi = 1/16$ at $(\lambda_x, g_q, y^2) = \varepsilon(1/17, -1/34, 8/17)$ vanishing along $|a| = |b| = |c|$.
3. **All-orders purely scalar perturbative decoupling theorem ($d = 4 - \varepsilon$):** Extends Rychkov–Stergiou (`arXiv:1810.10541`, Sec. 2) from one loop to all loop orders in the formal $\varepsilon$-expansion: for any finite $N$ and any real fixed point $\lambda(\varepsilon) = \sum_{r\ge 1}\lambda^{(r)}\varepsilon^r$, $\lambda_{1111}(\varepsilon) \equiv 0$ to all orders iff $\phi_1$ completely decouples ($\lambda_{1jmn}(\varepsilon) \equiv 0$ for all $j, m, n$ and all orders); otherwise $\lambda_{1111}^{(2s-1)} = \frac{3}{16\pi^2}\sum_{m,n}(\lambda_{11mn}^{(s)})^2 > 0$ at the minimal $s \in [k, 2k - 1]$.
4. **General one-loop gauge–Yukawa–scalar supertrace identity, bosonic no-go, and Litim–Sannino stability check:** Contracting $\beta_{abcd}^{(1)} = 0$ with any classical flat ray yields $\operatorname{STr}(\mathcal{M}(v)^4) = 0$; consequently, in any unitary purely bosonic gauge–scalar theory in $d = 4 - \varepsilon$, a one-loop flat ray forces a decoupled free gauge-singlet scalar. As a quantitative check of the stability result established in Section 3.2 of Litim–Mojaza–Sannino (`arXiv:1501.03061`, Eq. (3.4) and Table II) for the Litim–Sannino 4d UV fixed point (`arXiv:1406.2337`), $(\alpha_{h1}^* + \alpha_{v1}^*)/\alpha_{h1}^* \in [0.31299539283674, 0.31299539283675] > 0$.
5. **Exact finite-$N$ lifting and normalization audit of the $O(N)\times O(N)$ biconical fixed point ($d = 4 - \varepsilon$):** Translates the known $MN$-model fixed point and strict positivity of Osborn–Stergiou (`arXiv:1707.06165v7`, Eq. (5.100) with $n = 2$ and Sec. 5.2.2) into $\tilde\ell_* = \frac{N}{4(N^2+8)}\varepsilon$, $\tilde g_* = \frac{4-N}{4(N^2+8)}\varepsilon$ (distinct from $O(2N)$ and $O(N)\oplus O(N)$ for all $N \ge 3$ with $N \neq 4$; merging with $O(4)$ at $N = 2$ and $O(4)\oplus O(4)$ at $N = 4$), adding the explicit finite-$N$ lifting potential $V_*(v, v) = \frac{(4\pi)^2\varepsilon}{2(N^2+8)}v^4$, stability determinant $\tilde\ell_*^2 - \tilde g_*^2 = \frac{N-2}{2(N^2+8)^2}\varepsilon^2 > 0$, exact curvature ratios $\frac{3}{N-2}$ (polar) and $\frac{3}{N-1}$ (Cartesian), and a factor-of-2 normalization audit relative to Section 3.5 of `arXiv:2406.19441` ($\lambda = 8\pi^2\varepsilon$, $\lambda' = 4\lambda$).

## Files

- `proof.md` — Complete mathematical proofs, data audit, normalization checks, honest limitations, and verified bibliography.
- `verify.py` — Self-contained SymPy + `python-flint` (`arb`) + `Decimal` verifier covering all 6 sections and 4 tamper tests.
- `verify.sh` — POSIX shell runner invoking `python3 -B verify.py`.
- `check_output.txt` — Exact stdout of `sh verify.sh` (ending with `SUMMARY_JSON` and `"status": "PASS"`).
- `data/audited_samples.json.gz` — Scrubbed archive of all 12,288 audited one-loop Coleman–Weinberg diagnostic records.
- `candidate.json` — Structured submission metadata.
- `log.md` — Reproducible verification and audit log.

## Verification

```sh
sh verify.sh
```

Exits `0`, reproduces `check_output.txt` byte-for-byte, and reports `SUMMARY_JSON` with `"status": "PASS"`. Dependencies: Python 3.13, `numpy`, `sympy`, `python-flint`.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
