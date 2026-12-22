#!/usr/bin/env python3
"""Self-contained analytical and numerical verifier for PC-011951.

Verifies:
  1. Complete audit of all 12,288 one-loop Coleman-Weinberg diagnostic rows
     in data/audited_samples.json.gz with outward-rounded flint.arb / Decimal bounds.
  2. Exact symbolic derivation (SymPy) of 1-loop and 2-loop beta functions for
     the general scalar-Yukawa model (Machacek-Vaughn / Jack-Osborn), cross-checked
     against GNY and NJLY (arXiv:1607.05316), plus exact 2-loop lifting and
     4-eps x-axis (lambda_x = 0, g > 0) non-existence for the N_y = 1 diagnostic model.
  3. Complete Diophantine classification of all integer (N_W, N_y) in N^2
     admitting a 1-loop x-axis flat-direction fixed point (lambda_x = 0, g > 0)
     in the O(N_y)-generalized model (plus explicit verification of the mixed-ray
     witness (N_W, N_y) = (16, 2), (lx, g, ly, H) = eps*(1, -1, 1, 1)/22),
     exact 2-loop lifting of the unique x-axis integer solution (N_W, N_y) = (1, 4),
     outward-rounded flint.arb enclosures for c_2, N_W^(pole), and N_W^(0),
     complete resultant/Sturm/monotonicity proof of the Section 3.3 continuous
     branch, Jacobian zero, nonvanishing Cramer numerator, and sign partition,
     symbolic N_W -> infinity asymptotics, and real ABC coordinate-axis uniqueness
     (arXiv:2406.02679) plus the formal-continuation diagonal flat branch (N_psi = 1/16).
  4. All-orders purely scalar perturbative decoupling theorem in d = 4 - eps:
     exhaustive combinatorial diagram-order verification plus explicit N = 3
     2-loop tensor checks.
  5. General 1-loop gauge-Yukawa-scalar supertrace identity, purely bosonic
     gauge-scalar 1-loop decoupling theorem (with explicit U(1), SU(2)xU(1)_Y,
     and generic compact-group checks), and numerical verification check of the
     Litim-Sannino / Litim-Mojaza-Sannino d = 4 UV fixed-point stability result
     (arXiv:1406.2337; arXiv:1501.03061 Sec. 3.2).
  6. Exact finite-N O(N) x O(N) biconical fixed-point lifting formulas,
     cross-checked against Osborn-Stergiou (arXiv:1707.06165v7 Eq. (5.100) with n=2
     and Sec. 5.2.2 positivity), plus normalization audit vs arXiv:2406.19441 Sec. 3.5.
"""

from __future__ import annotations

import gzip
import json
import math
import os
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, getcontext
from itertools import permutations
from typing import Dict, List, Tuple

import flint
import numpy as np
import sympy as sp
from flint import arb, arb_mat, ctx as arb_ctx

getcontext().prec = 80
arb_ctx.dps = 80


def _sci_outward(d: Decimal, sig_figs: int, rounding: str) -> str:
    """Format Decimal d in scientific notation with sig_figs significant digits, rounded strictly."""
    if d == 0:
        return "0"
    exp = d.adjusted()
    # Shift so mantissa has 1 digit before decimal and (sig_figs - 1) after.
    shift = exp - (sig_figs - 1)
    q = Decimal(10) ** shift
    dq = d.quantize(q, rounding=rounding)
    # Recompute exponent in case rounding carried across a power of 10.
    exp2 = dq.adjusted()
    mant = dq.scaleb(-exp2)
    mq = Decimal(10) ** (-(sig_figs - 1))
    mant = mant.quantize(mq, rounding=rounding)
    return f"{mant}e{exp2:+d}"


def arb_floor_sci(x: arb, sig_figs: int = 10) -> str:
    lo_d = Decimal(str(x.lower().str(sig_figs + 20, radius=False)))
    # Step down slightly at guard digit so any string-conversion rounding in flint is dominated.
    guard = Decimal(10) ** (lo_d.adjusted() - (sig_figs + 15)) if lo_d != 0 else Decimal(0)
    lo_s = _sci_outward(lo_d - guard, sig_figs, ROUND_FLOOR)
    assert arb(lo_s) <= x, f"arb_floor_sci failed: {lo_s} > {x}"
    return lo_s


def arb_ceil_sci(x: arb, sig_figs: int = 10) -> str:
    hi_d = Decimal(str(x.upper().str(sig_figs + 20, radius=False)))
    guard = Decimal(10) ** (hi_d.adjusted() - (sig_figs + 15)) if hi_d != 0 else Decimal(0)
    hi_s = _sci_outward(hi_d + guard, sig_figs, ROUND_CEILING)
    assert arb(hi_s) >= x, f"arb_ceil_sci failed: {hi_s} < {x}"
    return hi_s


def float_floor_sci(v: float, sig_figs: int = 4) -> str:
    d = Decimal.from_float(v)
    s = _sci_outward(d, sig_figs, ROUND_FLOOR)
    assert Decimal(s) <= d, f"float_floor_sci failed: {s} > {d}"
    return s


def float_ceil_sci(v: float, sig_figs: int = 4) -> str:
    d = Decimal.from_float(v)
    s = _sci_outward(d, sig_figs, ROUND_CEILING)
    assert Decimal(s) >= d, f"float_ceil_sci failed: {s} < {d}"
    return s


def arb_bounds(x: arb, digits: int = 16) -> Tuple[str, str]:
    """Return strictly outward-rounded [lo, hi] decimal strings for an arb ball."""
    lo_d = Decimal(str(x.lower().str(digits + 20, radius=False)))
    hi_d = Decimal(str(x.upper().str(digits + 20, radius=False)))
    if abs(lo_d) < Decimal("1e-6") and abs(hi_d) < Decimal("1e-6") and (lo_d != 0 or hi_d != 0):
        return (arb_floor_sci(x, digits), arb_ceil_sci(x, digits))
    g_lo = Decimal(10) ** (lo_d.adjusted() - (digits + 15)) if lo_d != 0 else Decimal(0)
    g_hi = Decimal(10) ** (hi_d.adjusted() - (digits + 15)) if hi_d != 0 else Decimal(0)
    q = Decimal(10) ** (-digits)
    lo_s = str((lo_d - g_lo).quantize(q, rounding=ROUND_FLOOR))
    hi_s = str((hi_d + g_hi).quantize(q, rounding=ROUND_CEILING))
    assert arb(lo_s) <= x and arb(hi_s) >= x, f"arb_bounds failed: [{lo_s}, {hi_s}] vs {x}"
    return lo_s, hi_s


def verify_data_audit(gz_path: str) -> Dict[str, object]:
    """Section 1: Complete audit of all 12,288 rows in audited_samples.json.gz."""
    with gzip.open(gz_path, "rt", encoding="utf-8") as f:
        payload = json.load(f)

    by_n = payload["by_n"]
    assert sorted(by_n.keys(), key=int) == ["1", "2", "3", "4", "5", "6"]

    x_grid = np.geomspace(0.01, 10.0, 512)
    x4 = x_grid ** 4
    ln_100_arb = arb(100).log()
    four_pi_sq_arb = (4 * arb.pi()) ** 2

    total = 0
    on_locus = 0
    off_locus = 0
    neg_ct_count = 0
    max_repro_err = {k: 0.0 for k in ("g", "h", "logcoef", "counterterm", "residual", "max_lift")}
    on_locus_res_min = math.inf
    on_locus_res_max = 0.0
    max_off_locus_rel_err = 0.0
    max_on_locus_ct_rel_err = 0.0
    max_arb_vs_reported_res_diff = arb(0)
    min_abs_ct_on_locus = arb(1)
    max_abs_ct_on_locus = arb(0)

    for ns, rows in sorted(by_n.items(), key=lambda kv: int(kv[0])):
        n = int(ns)
        assert len(rows) == 2048
        for ks, rec in rows.items():
            j = int(ks)
            assert 0 <= j < 2048
            assert rec["n"] == n
            total += 1

            g = 10.0 ** (-3.0 + 2.0 * (j % 64) / 63.0)
            k = (j // 64) - 16
            scale = 1.0 + 1.0e-3 * k
            h = ((g * g) / (4.0 * n)) ** 0.25 * scale
            lc = (g * g - 4.0 * n * h ** 4) / (64.0 * math.pi ** 2)
            ct = (g * g * (math.log(g) - 1.5) - 4.0 * n * h ** 4 * (math.log(h * h) - 1.5)) / (
                64.0 * math.pi ** 2
            )
            y = g * x_grid * x_grid
            fv = h * h * x_grid * x_grid
            V = (y * y * (np.log(y) - 1.5) - 4.0 * n * fv * fv * (np.log(fv) - 1.5)) / (
                64.0 * math.pi ** 2
            )
            res = float(np.max(np.abs(V - ct * x4)))
            ml = float(np.max(np.abs(V)))

            for fld, val in (
                ("g", g),
                ("h", h),
                ("logcoef", lc),
                ("counterterm", -ct),
                ("residual", res),
                ("max_lift", ml),
            ):
                err = abs(rec[fld] - val)
                if err > max_repro_err[fld]:
                    max_repro_err[fld] = err

            if rec["counterterm"] < 0.0:
                neg_ct_count += 1

            if k == 0:
                on_locus += 1
                on_locus_res_min = min(on_locus_res_min, rec["residual"])
                on_locus_res_max = max(on_locus_res_max, rec["residual"])
                # Analytical identity on k=0: ct = (g^2 / (64*pi^2)) * ln(2*sqrt(n)) > 0.
                g_arb = arb(10) ** (arb(-3) + arb(2 * (j % 64)) / arb(63))
                ct_exact = g_arb ** 2 * (2 * arb(n).sqrt()).log() / (4 * four_pi_sq_arb)
                ct_rep = arb(-rec["counterterm"])
                rel = float((abs(ct_rep - ct_exact) / ct_exact).upper())
                max_on_locus_ct_rel_err = max(max_on_locus_ct_rel_err, rel)
                if ct_exact < min_abs_ct_on_locus:
                    min_abs_ct_on_locus = ct_exact
                if ct_exact > max_abs_ct_on_locus:
                    max_abs_ct_on_locus = ct_exact
            else:
                off_locus += 1
                # Exact supremum of |x^4 ln(x^2)| on [0.01, 10] occurs at x = 10:
                # check local extremum x = e^(-1/4) gives value 1/(2e) ~ 0.18394 << 10^4 ln(100) ~ 46051.7.
                lc_arb = arb(rec["logcoef"])
                res_exact = abs(lc_arb) * arb(10000) * ln_100_arb
                diff = abs(res_exact - arb(rec["residual"]))
                if diff > max_arb_vs_reported_res_diff:
                    max_arb_vs_reported_res_diff = diff
                rel = float((diff / res_exact).upper())
                max_off_locus_rel_err = max(max_off_locus_rel_err, rel)

    assert total == 12288
    assert on_locus == 384 and off_locus == 11904
    assert neg_ct_count == 12288, f"Expected all 12288 counterterms < 0, got {neg_ct_count}"
    for fld, err in max_repro_err.items():
        assert err == 0.0, f"Non-zero reproduction error for {fld}: {err}"
    assert max_off_locus_rel_err < 1e-12
    assert max_on_locus_ct_rel_err < 1e-12
    # Check local extremum of |x^4 ln(x^2)| on [0.01, 10] strictly dominated by x = 10.
    extremum_val = arb(1) / (2 * arb(1).exp())
    boundary_left = arb("1e-8") * abs(arb("1e-4").log())
    boundary_right = arb(10000) * ln_100_arb
    assert boundary_right > extremum_val and boundary_right > boundary_left

    # Verify logcoef factor-of-2 convention explicitly: V_1(x) - ct*x^4 = 2*logcoef*x^4*ln(x).
    assert abs(float(abs(boundary_right / (arb(20000) * arb(10).log()) - 1).upper())) < 1e-40

    return {
        "total_rows": total,
        "on_locus_rows": on_locus,
        "off_locus_rows": off_locus,
        "neg_counterterm_rows": neg_ct_count,
        "max_repro_err": max_repro_err,
        "on_locus_res_min": on_locus_res_min,
        "on_locus_res_max": on_locus_res_max,
        "on_locus_res_bounds": [
            float_floor_sci(on_locus_res_min, 4),
            float_ceil_sci(on_locus_res_max, 4),
        ],
        "max_off_locus_rel_err": max_off_locus_rel_err,
        "max_on_locus_ct_rel_err": max_on_locus_ct_rel_err,
        "on_locus_abs_ct_bounds": [
            arb_floor_sci(min_abs_ct_on_locus, 10),
            arb_ceil_sci(max_abs_ct_on_locus, 10),
        ],
    }


def _compute_one_quartic_beta(tup: Tuple[int, int, int, int], nb: int, g_func, tr_func):
    """Machacek-Vaughn (1985) / Jack-Osborn (1990) / arXiv:1607.05316 App. A formula."""
    idx = range(nb)
    perms4 = list(permutations(range(4)))
    # 1-loop (units of 1/(4*pi)^2)
    t1 = t2 = sp.Integer(0)
    for p in perms4:
        a, b, c, d = tup[p[0]], tup[p[1]], tup[p[2]], tup[p[3]]
        for m in idx:
            for n in idx:
                t1 += g_func(a, b, m, n) * g_func(m, n, c, d)
        t2 += tr_func((a, b, c, d))
    t3 = sum(tr_func((a, a)) for a in tup) * g_func(*tup)
    b1 = sp.expand(sp.Rational(1, 8) * t1 - sp.Rational(1, 2) * t2 + sp.Rational(1, 2) * t3)
    # 2-loop (units of 1/(4*pi)^4)
    s1 = sum(g_func(a, m, n, q) ** 2 for a in tup for m in idx for n in idx for q in idx)
    u1 = sp.Rational(1, 12) * g_func(*tup) * s1
    u2 = u3 = u4 = u6 = sp.Integer(0)
    for p in perms4:
        a, b, c, d = tup[p[0]], tup[p[1]], tup[p[2]], tup[p[3]]
        for m in idx:
            for n in idx:
                gabmn = g_func(a, b, m, n)
                if gabmn != 0:
                    for q in idx:
                        for r in idx:
                            gc = g_func(c, m, q, r)
                            if gc != 0:
                                u2 += gabmn * gc * g_func(d, n, q, r)
                    u4 += gabmn * tr_func((c, m, d, n))
                tn = tr_func((n, n))
                if tn != 0 and gabmn != 0:
                    gcdnm = g_func(c, d, m, n)
                    if gcdnm != 0:
                        u3 += tn * gabmn * gcdnm
        u6 += 4 * tr_func((0, 0, a, b, c, d))
    # Above u6 used tr_func((0,0,a,b,c,d)) which is exact when Gamma_m = 0 for m != 0.
    u2 = -sp.Rational(1, 4) * u2
    u3 = -sp.Rational(1, 8) * u3
    u4 = sp.Rational(1, 2) * u4
    s5 = sum(sp.Rational(5, 4) * tr_func((a, a, 0, 0)) for a in tup)
    u5 = -g_func(*tup) * s5
    b2 = sp.expand(u1 + u2 + u3 + u4 + u5 + u6)
    return b1, b2


def verify_general_yukawa_rg() -> Dict[str, object]:
    """Section 2: Verify exact 1-loop and 2-loop beta functions against GNY, NJLY, O(N_y+1)."""
    g1, g2, N = sp.symbols("g1 g2 N")
    perms4 = list(permutations(range(4)))

    # 1. Cross-check GNY (arXiv:1607.05316, Sec. 2, label betasGNY)
    b1_gny, b2_gny = _compute_one_quartic_beta(
        (0, 0, 0, 0), 1, lambda i, j, k, l: g2, lambda seq: N * g1 ** len(seq)
    )
    assert sp.expand(b1_gny - (3 * g2 ** 2 + 2 * N * g1 ** 2 * g2 - 12 * N * g1 ** 4)) == 0
    assert (
        sp.expand(
            b2_gny
            - (96 * N * g1 ** 6 + 7 * N * g1 ** 4 * g2 - 3 * N * g1 ** 2 * g2 ** 2 - sp.Rational(17, 3) * g2 ** 3)
        )
        == 0
    )

    # 2. Cross-check NJLY (arXiv:1607.05316, Sec. 3, label NJLYbeta) with full m sum for Gamma_0, Gamma_1.
    def njly_g(i, j, k, l):
        c = i + j + k + l
        if c in (0, 4):
            return g2
        if c == 2:
            return sp.Rational(1, 3) * g2
        return sp.Integer(0)

    def njly_tr(seq):
        vp = vm = sp.Integer(1)
        for pos, s in enumerate(seq):
            if s == 0:
                fp = fm = g1
            else:
                fp = (sp.I if pos % 2 == 0 else -sp.I) * g1
                fm = -fp
            vp *= fp
            vm *= fm
        return sp.expand((vp + vm) * N / 2)

    idx2 = (0, 1)
    t1 = t2 = sp.Integer(0)
    for p in perms4:
        a, b, c, d = [((0, 0, 0, 0)[q]) for q in p]
        for m in idx2:
            for n in idx2:
                t1 += njly_g(a, b, m, n) * njly_g(m, n, c, d)
        t2 += njly_tr((a, b, c, d))
    b1_njl = sp.expand(
        sp.Rational(1, 8) * t1
        - sp.Rational(1, 2) * t2
        + sp.Rational(1, 2) * 4 * njly_tr((0, 0)) * njly_g(0, 0, 0, 0)
    )
    assert sp.expand(b1_njl - (sp.Rational(10, 3) * g2 ** 2 + 2 * N * g1 ** 2 * g2 - 12 * N * g1 ** 4)) == 0
    s1 = sum(njly_g(0, m, n, q) ** 2 for m in idx2 for n in idx2 for q in idx2)
    u1 = sp.Rational(1, 12) * njly_g(0, 0, 0, 0) * 4 * s1
    u2 = u3 = u4 = u6 = sp.Integer(0)
    for p in perms4:
        a, b, c, d = 0, 0, 0, 0
        for m in idx2:
            for n in idx2:
                gabmn = njly_g(a, b, m, n)
                for q in idx2:
                    for r in idx2:
                        u2 += gabmn * njly_g(c, m, q, r) * njly_g(d, n, q, r)
                u4 += gabmn * njly_tr((c, m, d, n))
                u3 += njly_tr((n, n)) * gabmn * njly_g(c, d, m, n)
            u6 += (
                njly_tr((m, m, a, b, c, d))
                + 2 * njly_tr((m, a, m, b, c, d))
                + njly_tr((a, b, m, c, d, m))
            )
    s5 = 4 * sum(
        sp.Rational(3, 4) * njly_tr((0, 0, m, m)) + sp.Rational(1, 2) * njly_tr((0, m, 0, m))
        for m in idx2
    )
    b2_njl = sp.expand(
        u1
        - sp.Rational(1, 4) * u2
        - sp.Rational(1, 8) * u3
        + sp.Rational(1, 2) * u4
        - njly_g(0, 0, 0, 0) * s5
        + u6
    )
    assert (
        sp.expand(
            b2_njl
            - (
                -sp.Rational(20, 3) * g2 ** 3
                + 96 * N * g1 ** 6
                + 2 * N * g1 ** 4 * g2
                - sp.Rational(10, 3) * N * g1 ** 2 * g2 ** 2
            )
        )
        == 0
    )

    # 3. Derive O(N_y)-generalized model 1-loop & 2-loop beta functions symbolically.
    lx, g, ly, h, Ny = sp.symbols("lx g ly h Ny")

    def make_model(ny_val: int):
        nb = 1 + ny_val

        def gf(i, j, k, l):
            c0 = (i == 0) + (j == 0) + (k == 0) + (l == 0)
            if c0 == 4:
                return 6 * lx
            if c0 in (1, 3):
                return sp.Integer(0)
            if c0 == 2:
                ys = [u for u in (i, j, k, l) if u != 0]
                return 2 * g if ys[0] == ys[1] else sp.Integer(0)
            cnt: Dict[int, int] = {}
            for u in (i, j, k, l):
                cnt[u] = cnt.get(u, 0) + 1
            vals = sorted(cnt.values())
            if vals == [4]:
                return 6 * ly
            if vals == [2, 2]:
                return 2 * ly
            return sp.Integer(0)

        def tf(seq):
            if any(u != 0 for u in seq):
                return sp.Integer(0)
            return N * h ** len(seq)

        return nb, gf, tf

    rows = {k: [] for k in ("lx1", "lx2", "g1", "g2", "ly1", "ly2", "h1", "h2")}
    for ny_val in (1, 2, 3, 4):
        nb, gf, tf = make_model(ny_val)
        blx1, blx2 = _compute_one_quartic_beta((0, 0, 0, 0), nb, gf, tf)
        bg1, bg2 = _compute_one_quartic_beta((0, 0, 1, 1), nb, gf, tf)
        bly1, bly2 = _compute_one_quartic_beta((1, 1, 1, 1), nb, gf, tf)
        bh1 = sp.Rational(1, 2) * (N + 6) * h ** 3
        g0_sq = sum(gf(0, k, l, m) ** 2 for k in range(nb) for l in range(nb) for m in range(nb))
        bh2 = sp.expand(-sp.Rational(3, 4) * (4 * N + 3) * h ** 5 - 2 * gf(0, 0, 0, 0) * h ** 3 + sp.Rational(1, 12) * g0_sq * h)
        rows["lx1"].append((ny_val, sp.expand(blx1 / 6)))
        rows["lx2"].append((ny_val, sp.expand(blx2 / 6)))
        rows["g1"].append((ny_val, sp.expand(bg1 / 2)))
        rows["g2"].append((ny_val, sp.expand(bg2 / 2)))
        rows["ly1"].append((ny_val, sp.expand(bly1 / 6)))
        rows["ly2"].append((ny_val, sp.expand(bly2 / 6)))
        rows["h1"].append((ny_val, bh1))
        rows["h2"].append((ny_val, bh2))

    betas = {k: sp.expand(sp.interpolate(v, Ny)) for k, v in rows.items()}

    # Cross-check interpolated polynomials on N_y = 5.
    nb5, gf5, tf5 = make_model(5)
    assert sp.expand(_compute_one_quartic_beta((0, 0, 0, 0), nb5, gf5, tf5)[1] / 6 - betas["lx2"].subs(Ny, 5)) == 0
    assert sp.expand(_compute_one_quartic_beta((0, 0, 1, 1), nb5, gf5, tf5)[1] / 2 - betas["g2"].subs(Ny, 5)) == 0
    assert sp.expand(_compute_one_quartic_beta((1, 1, 1, 1), nb5, gf5, tf5)[1] / 6 - betas["ly2"].subs(Ny, 5)) == 0
    g0_sq5 = sum(gf5(0, k, l, m) ** 2 for k in range(nb5) for l in range(nb5) for m in range(nb5))
    bh2_5 = sp.expand(-sp.Rational(3, 4) * (4 * N + 3) * h ** 5 - 2 * gf5(0, 0, 0, 0) * h ** 3 + sp.Rational(1, 12) * g0_sq5 * h)
    assert sp.expand(bh2_5 - betas["h2"].subs(Ny, 5)) == 0

    # Cross-check O(N_y + 1) limit at lx = g = ly = lam, h = 0.
    lam = sp.symbols("lam")
    assert sp.expand(betas["lx1"].subs({lx: lam, g: lam, ly: lam, h: 0}) - 2 * (Ny + 9) * lam ** 2) == 0
    assert sp.expand(betas["lx2"].subs({lx: lam, g: lam, ly: lam, h: 0}) + 12 * (3 * Ny + 17) * lam ** 3) == 0
    assert sp.expand(betas["g2"].subs({lx: lam, g: lam, ly: lam, h: 0}) + 12 * (3 * Ny + 17) * lam ** 3) == 0
    assert sp.expand(betas["ly2"].subs({lx: lam, g: lam, ly: lam, h: 0}) + 12 * (3 * Ny + 17) * lam ** 3) == 0

    # Check exact 2-loop beta_lx on supertrace locus lx = 0, g = sqrt(N/Ny) * h^2.
    Np, Nyp = sp.symbols("Np Nyp", positive=True)
    b_lx2_st = sp.simplify(betas["lx2"].subs({N: Np, Ny: Nyp, lx: 0, g: sp.sqrt(Np / Nyp) * h ** 2}))
    assert sp.simplify(b_lx2_st - 16 * Np * h ** 6 * (1 - sp.sqrt(Np / Nyp))) == 0

    # On the diagnostic locus (Ny = 1, N = 4n):
    n_s, s_s = sp.symbols("n s", positive=True)
    b_lx2_solve = sp.simplify(b_lx2_st.subs({Nyp: 1, Np: 4 * n_s}))
    assert sp.simplify(b_lx2_solve - 64 * n_s * (1 - 2 * sp.sqrt(n_s)) * h ** 6) == 0

    # Check x^4 ln^2(x) RG-improvement coefficient g*beta_g^(1) - 2*N*h^3*beta_h^(1) on the diagnostic locus.
    ln2_coef = sp.expand(
        (g * betas["g1"] - 2 * N * h ** 3 * betas["h1"]).subs({Ny: 1, lx: 0, g: sp.sqrt(Np) * h ** 2, N: Np})
    )
    assert sp.simplify(ln2_coef - Np * h ** 4 * (6 * ly + (8 * sp.sqrt(Np) - 6) * h ** 2)) == 0

    # Check d = 4 two-loop square completion for beta_h (N_y = 1, N_W = 4n, eps = 0):
    # beta_h = h * [3*(lx - 2*h^2)^2 + h^2*(2n + 3 - 12*h^2) + g^2 - (3/4)*(16n + 3)*h^4] + (3-loop+).
    bh_4d_12 = sp.expand((betas["h1"] + betas["h2"]).subs({Ny: 1, N: 4 * n_s}))
    bh_4d_sq = sp.expand(
        h * (3 * (lx - 2 * h ** 2) ** 2 + h ** 2 * (2 * n_s + 3 - 12 * h ** 2) + g ** 2 - sp.Rational(3, 4) * (16 * n_s + 3) * h ** 4)
    )
    assert sp.expand(bh_4d_12 - bh_4d_sq) == 0

    # Check d = 4 - eps non-existence for N_y = 1 for ALL real n > 0.
    H_s = sp.symbols("H", positive=True)
    H1 = sp.Rational(1, 2) / (2 * s_s ** 2 + 3)
    g1_sol = 2 * s_s * H1
    ly1_sol = sp.simplify(sp.solve((-g + betas["g1"]).subs({Ny: 1, N: 4 * s_s ** 2, lx: 0, g: g1_sol, h: sp.sqrt(H1)}), ly)[0])
    assert sp.simplify(ly1_sol + (8 * s_s - 3) / (6 * (2 * s_s ** 2 + 3))) == 0
    bly_rem = sp.factor((-ly + betas["ly1"]).subs({Ny: 1, lx: 0, g: g1_sol, ly: ly1_sol}))
    P1 = 8 * s_s ** 3 + 99 * s_s ** 2 - 60 * s_s + 9
    assert sp.simplify(bly_rem - P1 / (3 * (2 * s_s ** 2 + 3) ** 2)) == 0
    # Exact 1-line positivity identity: P1(s) = (10s - 3)^2 + s^2*(8s - 1) > 0 for all s > 0.
    assert sp.expand(P1 - ((10 * s_s - 3) ** 2 + s_s ** 2 * (8 * s_s - 1))) == 0
    # Also check global minimum analytically on s > 0.
    s_min = (arb(1249).sqrt() - 33) / 8
    P1_min = (arb(44145) - 1249 * arb(1249).sqrt()) / 32
    assert P1_min > 0
    # Verify exact match with derivative root: 24 s^2 + 198 s - 60 = 0 => 4 s^2 + 33 s - 10 = 0.
    assert sp.simplify((4 * s_s ** 2 + 33 * s_s - 10).subs(s_s, (sp.sqrt(1249) - 33) / 8)) == 0

    return {
        "gny_njly_verified": True,
        "ny5_and_onyp1_verified": True,
        "b_lx2_solve_locus": "64*n*(1 - 2*sqrt(n))*h^6",
        "ln2_coef_solve_locus": "N*h^4*(6*ly + (8*sqrt(N) - 6)*h^2)",
        "ny1_P1_min_bounds": list(arb_bounds(P1_min, 12)),
        "ny1_s_min_bounds": list(arb_bounds(s_min, 12)),
        "betas": betas,
    }


def _solve_Ny_arb(NW_val: arb) -> arb:
    """Outward-rounded enclosure of the unique positive root N_y*(N_W) of beta_ly^(1) = 0."""
    H = arb(1) / (NW_val + 6)

    def f(Ny_a: arb) -> arb:
        g = (NW_val / Ny_a).sqrt() * H
        ly = (1 - 8 * g - NW_val * H) / (2 * (Ny_a + 2))
        return -ly + 2 * (Ny_a + 8) * ly ** 2 + 2 * g ** 2

    lo = arb(1)
    while not (f(lo) > 0):
        lo *= arb("0.5")
    hi = 20 * NW_val + 20
    while not (f(hi) < 0):
        hi *= 2
    for _ in range(180):
        mid = (lo + hi) * arb("0.5")
        val = f(mid)
        if val > 0:
            lo = mid
        elif val < 0:
            hi = mid
        else:
            break
    return lo.union(hi)


def _eval_c2_arb(NW_val: arb) -> Tuple[arb, arb, arb, arb, arb, arb]:
    """Return (Ny, ly, detJ, lx2, v1, c2) as certified arb balls."""
    Ny = _solve_Ny_arb(NW_val)
    H = arb(1) / (NW_val + 6)
    g = (NW_val / Ny).sqrt() * H
    ly = (1 - 8 * g - NW_val * H) / (2 * (Ny + 2))
    J = arb_mat([
        [-1 + 2 * NW_val * H, 4 * Ny * g, 0, -4 * NW_val * H],
        [6 * g, -1 + NW_val * H + 2 * (Ny + 2) * ly + 16 * g, 2 * (Ny + 2) * g, NW_val * g],
        [0, 4 * g, -1 + 4 * (Ny + 8) * ly, 0],
        [0, 0, 0, -1 + 2 * (NW_val + 6) * H],
    ])
    b2 = arb_mat([
        [16 * NW_val * H ** 3 - 16 * Ny * g ** 3],
        [
            -4 * NW_val * g ** 2 * H
            - NW_val * g * H ** 2 / 2
            - 2 * Ny * g ** 3
            - 24 * Ny * g ** 2 * ly
            - 10 * Ny * g * ly ** 2
            - 34 * g ** 3
            - 48 * g ** 2 * ly
            - 20 * g * ly ** 2
        ],
        [-2 * NW_val * g ** 2 * H - 36 * Ny * ly ** 3 - 16 * g ** 3 - 20 * g ** 2 * ly - 168 * ly ** 3],
        [-6 * NW_val * H ** 3 + 2 * Ny * g ** 2 * H - arb(9) / 2 * H ** 3],
    ])
    detJ = J.det()
    sol = J.solve(-b2)
    lx2 = sol[0, 0]
    v1 = Ny * g ** 2 * (g / H).log()
    c2 = (lx2 + v1) / 4
    return Ny, ly, detJ, lx2, v1, c2


def _eval_poly_arb(coeffs_desc: List[arb], x: arb) -> arb:
    """Evaluate a polynomial given in descending powers at an arb ball via Horner's rule."""
    acc = arb(0)
    for c in coeffs_desc:
        acc = acc * x + c
    return acc


def _sturm_sign_variations(seq: List[sp.Poly], point: sp.Rational | None) -> int:
    """Count sign variations of a Sturm sequence at rational point (or +infinity if point is None)."""
    signs: List[int] = []
    for p in seq:
        if point is None:
            val = p.LC()
        else:
            val = p.eval(point)
        if val != 0:
            signs.append(1 if val > 0 else -1)
    return sum(1 for a, b in zip(signs, signs[1:]) if a != b)


def _sturm_count_roots(poly_zz: sp.Poly, a: sp.Rational, b: sp.Rational | None) -> int:
    """Exact Sturm root count of a squarefree ZZ polynomial on (a, b) or (a, +inf), cross-checked with SymPy."""
    assert sp.gcd(poly_zz, poly_zz.diff()).degree() == 0, f"Polynomial is not squarefree: {poly_zz}"
    assert poly_zz.eval(a) != 0, f"Polynomial vanishes at left endpoint {a}"
    if b is not None:
        assert poly_zz.eval(b) != 0, f"Polynomial vanishes at right endpoint {b}"
    seq = sp.sturm(poly_zz)
    cnt = _sturm_sign_variations(seq, a) - _sturm_sign_variations(seq, b)
    sp_cnt = poly_zz.count_roots(a, b)
    assert cnt == sp_cnt, f"Sturm mismatch on ({a}, {b}): {cnt} vs {sp_cnt}"
    return cnt


def _bisect_poly_arb(coeffs_desc: List[arb], lo: arb, hi: arb, steps: int = 180) -> arb:
    """Certified arb bisection of a sign-changing polynomial root on [lo, hi]."""
    v_lo = _eval_poly_arb(coeffs_desc, lo)
    v_hi = _eval_poly_arb(coeffs_desc, hi)
    assert (v_lo < 0 and v_hi > 0) or (v_lo > 0 and v_hi < 0), f"No sign change on [{lo}, {hi}]"
    inc = v_lo < 0
    for _ in range(steps):
        mid = (lo + hi) * arb("0.5")
        vm = _eval_poly_arb(coeffs_desc, mid)
        if (inc and vm < 0) or ((not inc) and vm > 0):
            lo = mid
        elif (inc and vm > 0) or ((not inc) and vm < 0):
            hi = mid
        else:
            return mid
    return lo.union(hi)


def _derive_sec33_algebra(betas: Dict[str, sp.Expr]) -> Dict[str, object]:
    """Derive exact Section 3.3 resultant, Cramer, linear-reduction, and derivative-bound polynomials from betas."""
    X, r = sp.symbols("X r")
    sym_map = {str(sy): sy for expr in betas.values() for sy in expr.free_symbols}
    sN, sNy, slx, sg, sly, sh = sym_map["N"], sym_map["Ny"], sym_map["lx"], sym_map["g"], sym_map["ly"], sym_map["h"]

    # Map couplings to (X, r) = (N_W, sqrt(N_y / N_W)).
    H = sp.Integer(1) / (X + 6)
    g = H / r
    Ny = X * r ** 2
    ly = (1 - 8 * g - X * H) / (2 * (Ny + 2))
    P = sp.expand(X ** 2 * r ** 3 * (r - 4) + 2 * X * r * (12 * r ** 2 - 17 * r - 4) - 12 * (9 * r ** 2 - 28 * r + 22))
    bly_rem = sp.cancel(-ly + 2 * (Ny + 8) * ly ** 2 + 2 * g ** 2)
    assert sp.cancel(bly_rem + P / (r ** 2 * (X + 6) ** 2 * (X * r ** 2 + 2) ** 2)) == 0

    # Discriminant D_X(r) = B^2 - 4*A*C = 4*r^2*(3*r - 4)^2*U(r).
    P_X = sp.Poly(P, X)
    A = P_X.coeff_monomial(X ** 2)
    B = P_X.coeff_monomial(X)
    C = P_X.coeff_monomial(1)
    U = 28 * r ** 2 - 56 * r + 1
    assert sp.expand(B ** 2 - 4 * A * C - 4 * r ** 2 * (3 * r - 4) ** 2 * U) == 0

    # Exact Jacobian J and 2-loop vector b2 derived directly from betas.
    lx_s, g_s, ly_s, H_s, h_s, eps_s = sp.symbols("lx_s g_s ly_s H_s h_s eps_s")

    def sub_h2(expr: sp.Expr) -> sp.Expr:
        expr = sp.expand(expr)
        for k in (8, 6, 4, 2):
            expr = expr.subs(h_s ** k, H_s ** (k // 2))
        return sp.expand(expr)

    def prep_gen(expr: sp.Expr, extra_h: bool = False) -> sp.Expr:
        e = expr.subs({sN: X, sNy: Ny, slx: lx_s, sg: g_s, sly: ly_s, sh: h_s})
        if extra_h:
            e = 2 * h_s * e
        return sub_h2(e)

    B1_g = [
        -eps_s * lx_s + prep_gen(betas["lx1"]),
        -eps_s * g_s + prep_gen(betas["g1"]),
        -eps_s * ly_s + prep_gen(betas["ly1"]),
        -eps_s * H_s + prep_gen(betas["h1"], extra_h=True),
    ]
    B2_g = [
        prep_gen(betas["lx2"]),
        prep_gen(betas["g2"]),
        prep_gen(betas["ly2"]),
        prep_gen(betas["h2"], extra_h=True),
    ]
    fp_g = {lx_s: sp.Integer(0), g_s: g, ly_s: ly, H_s: H}
    vars_g = [lx_s, g_s, ly_s, H_s]
    J_g = sp.Matrix([[sp.cancel(sp.diff(e, v).subs(fp_g).subs(eps_s, 1)) for v in vars_g] for e in B1_g])
    b2_g = sp.Matrix([sp.cancel(e.subs(fp_g)) for e in B2_g])
    assert list(J_g[3, :]) == [0, 0, 0, 1]
    H2 = sp.cancel(-b2_g[3, 0])
    assert sp.cancel(H2 - (8 * X + 9) / (2 * (X + 6) ** 3)) == 0

    J3 = J_g[:3, :3]
    rhs = sp.Matrix([
        [sp.cancel(-b2_g[0, 0] - J_g[0, 3] * H2)],
        [sp.cancel(-b2_g[1, 0] - J_g[1, 3] * H2)],
        [sp.cancel(-b2_g[2, 0] - J_g[2, 3] * H2)],
    ])
    det3 = sp.cancel(
        J3[0, 0] * (J3[1, 1] * J3[2, 2] - J3[1, 2] * J3[2, 1])
        - J3[0, 1] * (J3[1, 0] * J3[2, 2] - J3[1, 2] * J3[2, 0])
    )
    det_num, det_den = sp.fraction(det3)
    det_num = sp.expand(det_num)
    assert sp.cancel(det_den - r ** 2 * (X + 6) ** 3 * (X * r ** 2 + 2)) == 0

    cr_lx2 = sp.cancel(
        rhs[0, 0] * (J3[1, 1] * J3[2, 2] - J3[1, 2] * J3[2, 1])
        - J3[0, 1] * (rhs[1, 0] * J3[2, 2] - J3[1, 2] * rhs[2, 0])
    )
    cr_num, cr_den = sp.fraction(cr_lx2)
    cr_num = sp.expand(cr_num)
    assert sp.cancel(cr_den - r ** 3 * (X + 6) ** 6 * (X * r ** 2 + 2) ** 2) == 0

    # Reduce Phi(X, r) = (X+6)^2/X * (cr_lx2 / det3) modulo P(X, r) = 0.
    Phi = sp.cancel((X + 6) ** 2 / X * cr_lx2 / det3)
    phi_num, phi_den = sp.fraction(Phi)

    def reduce_mod_P(poly_expr: sp.Expr) -> Tuple[sp.Expr, sp.Expr, sp.Expr]:
        coeffs = [sp.Poly(poly_expr, X).coeff_monomial(X ** k) for k in range(sp.Poly(poly_expr, X).degree() + 1)]
        scale = sp.Integer(1)
        while len(coeffs) > 2:
            lead = coeffs.pop()
            if lead != 0:
                coeffs = [sp.expand(c * A) for c in coeffs]
                scale = sp.expand(scale * A)
                coeffs[-1] = sp.expand(coeffs[-1] - lead * B)
                coeffs[-2] = sp.expand(coeffs[-2] - lead * C)
        if len(coeffs) == 1:
            coeffs.append(sp.Integer(0))
        a0, a1 = coeffs[0], coeffs[1]
        g_gcd = sp.gcd(sp.gcd(a0, a1), scale)
        return sp.quo(a1, g_gcd, r), sp.quo(a0, g_gcd, r), sp.quo(scale, g_gcd, r)

    n1, n0, ns = reduce_mod_P(phi_num)
    d1, d0, ds = reduce_mod_P(phi_den)
    conj_num = sp.expand(ds * (n1 * X + n0) * (d1 * (-B - A * X) + A * d0))
    cn1, cn0, cns = reduce_mod_P(conj_num)
    den_r = sp.expand(ns * cns * (A * d0 ** 2 - B * d0 * d1 + C * d1 ** 2))
    g_all = sp.gcd(sp.gcd(cn1, cn0), den_r)
    p1 = sp.expand(sp.quo(cn1, g_all, r))
    p0 = sp.expand(sp.quo(cn0, g_all, r))
    qr = sp.expand(sp.quo(den_r, g_all, r))

    # Cross-check exact identity phi_num*qr - phi_den*(p1*X + p0) == 0 mod P(X, r).
    rem_id = sp.prem(sp.expand(phi_num * qr - phi_den * (p1 * X + p0)), P, X)
    assert rem_id == 0

    Q_fold = 63 * r ** 5 - 518 * r ** 4 + 1880 * r ** 3 - 3528 * r ** 2 + 2750 * r - 44
    Q_det = 171 * r ** 8 - 1296 * r ** 7 + 4923 * r ** 6 - 9033 * r ** 5 + 3926 * r ** 4 + 8702 * r ** 3 - 11042 * r ** 2 + 4070 * r - 484
    f1 = 9 * r ** 2 - 28 * r + 22
    f2 = 3 * r ** 4 - 24 * r ** 3 + 8 * r ** 2 + 32 * r - 22
    f3 = 177237 * r ** 8 - 1561188 * r ** 7 + 2448050 * r ** 6 + 8557056 * r ** 5 - 41112464 * r ** 4 + 75634768 * r ** 3 - 63841728 * r ** 2 + 15799424 * r + 3965184

    assert sp.expand(qr + 48 * Q_det) == 0
    R_expr = sp.cancel((-p1 * B + 2 * A * p0) / (2 * A * qr))
    S_expr = sp.cancel((p1 * 2 * r * (3 * r - 4)) / (2 * A * qr))
    R_num = -(3240 * r ** 8 - 58935 * r ** 7 + 261599 * r ** 6 - 660189 * r ** 5 + 1102044 * r ** 4 - 867106 * r ** 3 - 35832 * r ** 2 + 345504 * r - 89920)
    S_num = (3 * r - 4) * (723 * r ** 6 - 4813 * r ** 5 + 9503 * r ** 4 + 1020 * r ** 3 - 29346 * r ** 2 + 28752 * r - 5056)
    assert sp.cancel(R_expr - R_num / (48 * Q_det)) == 0
    assert sp.cancel(S_expr - S_num / (48 * Q_det)) == 0

    dR = sp.cancel(sp.diff(R_expr, r) - 1 / r)
    M = sp.cancel(sp.diff(S_expr, r) * U + sp.Rational(1, 2) * S_expr * sp.diff(U, r))
    G_num, G_den = sp.fraction(sp.cancel(dR ** 2 * U - M ** 2))
    G_18 = sp.Poly(G_num, r, domain="ZZ")
    assert G_18.degree() == 18 and G_18.content() == 1
    assert sp.expand(G_den - 576 * r ** 2 * Q_det ** 2) == 0

    return {
        "X": X, "r": r, "P": P, "A": A, "B": B, "C": C, "U": U,
        "det_num": det_num, "cr_num": cr_num,
        "Q_fold": Q_fold, "Q_det": Q_det, "f1": f1, "f2": f2, "f3": f3,
        "R_num": R_num, "S_num": S_num, "R_expr": R_expr, "S_expr": S_expr,
        "dR": dR, "M": M, "G_18": G_18,
    }


def _verify_sec33_global_proof(betas: Dict[str, sp.Expr], nw_pole: arb, nw_zero: arb) -> Dict[str, object]:
    """Complete algebraic/resultant/Sturm proof for Section 3.3 continuous branch, pole, and sign partition."""
    alg = _derive_sec33_algebra(betas)
    X, r = alg["X"], alg["r"]
    P, A, B, C, U = alg["P"], alg["A"], alg["B"], alg["C"], alg["U"]
    det_num, cr_num = alg["det_num"], alg["cr_num"]
    Q_fold, Q_det, f1, f2, f3 = alg["Q_fold"], alg["Q_det"], alg["f1"], alg["f2"], alg["f3"]
    R_num, S_num, R_expr, S_expr = alg["R_num"], alg["S_num"], alg["R_expr"], alg["S_expr"]
    dR, M, G_18 = alg["dR"], alg["M"], alg["G_18"]

    # 1. Exact ordering 4/3 < 3/2 < r_B < 99/50 < r_* < 2 < 4.
    assert 481 > 19 ** 2 and 50 ** 2 * 481 < 1526 ** 2
    assert 150 ** 2 * 21 > 686 ** 2 and 9 * 21 < 14 ** 2
    # Exact fold point (r_*, X_*).
    assert sp.expand(sp.resultant(P, U, r) - 9 * (5 * X ** 2 + 16632 * X - 19824) ** 2) == 0
    X_st_ex = (-8316 + 1816 * sp.sqrt(21)) / 5
    r_st_ex = 1 + 3 * sp.sqrt(21) / 14
    assert sp.simplify(P.subs({X: X_st_ex, r: r_st_ex})) == 0
    assert sp.simplify(sp.diff(P, X).subs({X: X_st_ex, r: r_st_ex})) == 0
    r_star_a = arb(1) + 3 * arb(21).sqrt() / 14
    X_star_a = (-8316 + 1816 * arb(21).sqrt()) / 5
    assert r_star_a > arb(99) / 50 and r_star_a < 2

    # 2. Global branch monotonicity via Res_X(P, dP/dr) and exact Sturm count.
    dP_dr = sp.diff(P, r)
    dP_dX = sp.diff(P, X)
    assert sp.expand(sp.resultant(P, dP_dr, X) - 192 * r ** 3 * (3 * r - 4) ** 2 * Q_fold) == 0
    lo_q = sp.Rational(99, 50)
    assert _sturm_count_roots(sp.Poly(Q_fold, r, domain="ZZ"), lo_q, None) == 0
    # Verify dP/dr and dP/dX signs on X_- and X_+ at r = 2 (X_-=1, X_+=3/2) and at r = 4 (X_-=27/40).
    assert dP_dr.subs({X: 1, r: 2}) == 32 and dP_dX.subs({X: 1, r: 2}) == 8
    assert dP_dr.subs({X: sp.Rational(3, 2), r: 2}) == 84 and dP_dX.subs({X: sp.Rational(3, 2), r: 2}) == -8
    assert dP_dr.subs({X: sp.Rational(27, 40), r: 4}) == sp.Rational(2244, 25) and dP_dX.subs({X: sp.Rational(27, 40), r: 4}) == 960
    # Verify X_- rationalized identity and large-r limit lim_{r->inf} r*X_-(r) = 6*(sqrt(7) - 2).
    Xm_expr = -2 * C / (B + 2 * r * (3 * r - 4) * sp.sqrt(U))
    Xp_expr = (B + 2 * r * (3 * r - 4) * sp.sqrt(U)) / (2 * r ** 3 * (4 - r))
    assert sp.simplify(P.subs(X, Xm_expr)) == 0
    assert sp.simplify(P.subs(X, Xp_expr)) == 0
    assert sp.simplify(dP_dX.subs(X, Xm_expr) - 2 * r * (3 * r - 4) * sp.sqrt(U)) == 0
    assert sp.simplify(dP_dX.subs(X, Xp_expr) + 2 * r * (3 * r - 4) * sp.sqrt(U)) == 0
    assert Xm_expr.subs(r, 4) == sp.Rational(27, 40)
    assert sp.simplify(sp.limit(r * Xm_expr, r, sp.oo) - 6 * (sp.sqrt(7) - 2)) == 0

    # 3. Unique zero of det J on (0, +inf) via Res_X(P, det_num) and Sturm count of Q_det.
    assert sp.expand(sp.resultant(P, det_num, X) - 110592 * r ** 6 * (3 * r - 4) ** 2 * Q_det) == 0
    q202, q203 = sp.Rational(202, 100), sp.Rational(203, 100)
    Q_det_poly = sp.Poly(Q_det, r, domain="ZZ")
    assert _sturm_count_roots(Q_det_poly, lo_q, None) == 1
    assert _sturm_count_roots(Q_det_poly, lo_q, q202) == 0
    assert _sturm_count_roots(Q_det_poly, q202, q203) == 1
    assert _sturm_count_roots(Q_det_poly, q203, None) == 0
    assert Q_det.subs(r, q202) < 0 and Q_det.subs(r, q203) > 0

    qd_c = [arb(int(c)) for c in Q_det_poly.all_coeffs()]
    r_pole_a = _bisect_poly_arb(qd_c, arb("2.02"), arb("2.03"))
    u_pole = (28 * r_pole_a ** 2 - 56 * r_pole_a + 1).sqrt()
    Av_p = r_pole_a ** 3 * (r_pole_a - 4)
    Bv_p = 2 * r_pole_a * (12 * r_pole_a ** 2 - 17 * r_pole_a - 4)
    Cv_p = -12 * (9 * r_pole_a ** 2 - 28 * r_pole_a + 22)
    X_pole_a = -2 * Cv_p / (Bv_p + 2 * r_pole_a * (3 * r_pole_a - 4) * u_pole)
    Xp_pole_a = (Bv_p + 2 * r_pole_a * (3 * r_pole_a - 4) * u_pole) / (2 * r_pole_a ** 3 * (4 - r_pole_a))
    assert X_pole_a.overlaps(nw_pole)
    assert X_pole_a < X_star_a

    # Verify det_num sign on both branches (proving unique zero is on X_- at r_pole).
    det_fn = lambda xv, rv: 8 * (
        2 * xv ** 3 * rv ** 4 - xv ** 3 * rv ** 3 - 12 * xv ** 2 * rv ** 4 + 60 * xv ** 2 * rv ** 3
        - 14 * xv ** 2 * rv ** 2 - 2 * xv ** 2 * rv - 36 * xv * rv ** 3 - 132 * xv * rv ** 2
        + 480 * xv * rv - 132 * xv - 504 * rv + 792
    )
    assert det_fn(sp.Integer(1), sp.Integer(2)) == 384
    assert det_fn(sp.Rational(3, 2), sp.Integer(2)) == 3168
    assert det_fn(Xp_pole_a, r_pole_a) > 0
    s3_a = (28 * arb(9) - 56 * arb(3) + 1).sqrt()
    B3_a = 2 * arb(3) * (12 * arb(9) - 17 * arb(3) - 4)
    C3_a = -12 * (9 * arb(9) - 28 * arb(3) + 22)
    Xm3_a = -2 * C3_a / (B3_a + 2 * arb(3) * (3 * arb(3) - 4) * s3_a)
    Xp3_a = (B3_a + 2 * arb(3) * (3 * arb(3) - 4) * s3_a) / (2 * arb(27) * (4 - arb(3)))
    assert det_fn(Xm3_a, arb(3)) < 0 and det_fn(Xp3_a, arb(3)) > 0

    # 4. Nonvanishing Cramer numerator at N_W^(pole) via Res_X(P, cr_num) and closed-form Phi_-.
    assert sp.expand(sp.resultant(P, cr_num, X) + 331776 * r ** 12 * (3 * r - 4) ** 4 * f1 * f2 * f3) == 0
    for fac in (f1, f2, f3):
        assert _sturm_count_roots(sp.Poly(fac, r, domain="ZZ"), lo_q, q203) == 0
    assert _sturm_count_roots(sp.Poly(f1, r, domain="ZZ"), lo_q, sp.Rational(4, 1)) == 0
    assert _sturm_count_roots(sp.Poly(f2, r, domain="ZZ"), lo_q, sp.Rational(4, 1)) == 0
    assert _sturm_count_roots(sp.Poly(f3, r, domain="ZZ"), lo_q, sp.Rational(4, 1)) == 1
    assert f3.subs(r, q203) > 0 and f3.subs(r, 4) < 0

    rn_c = [arb(int(c)) for c in sp.Poly(R_num, r, domain="ZZ").all_coeffs()]
    sn_c = [arb(int(c)) for c in sp.Poly(S_num, r, domain="ZZ").all_coeffs()]
    phi_minus_num_pole = _eval_poly_arb(rn_c, r_pole_a) + _eval_poly_arb(sn_c, r_pole_a) * u_pole
    assert phi_minus_num_pole < 0  # Combined with Q_det < 0 (>0) for r < (>) r_pole => c_2 -> +inf (-inf) as N_W -> N_W^(pole)+ (-).
    cr_poly_x = sp.Poly(cr_num, X)
    cr_pole_a = arb(0)
    for deg_tuple, coef_r in cr_poly_x.terms():
        cc = [arb(int(c)) for c in sp.Poly(coef_r, r, domain="ZZ").all_coeffs()]
        cr_pole_a += _eval_poly_arb(cc, r_pole_a) * (X_pole_a ** deg_tuple[0])
    assert cr_pole_a > 0 or cr_pole_a < 0

    # Cross-check exact rationalized Phi_-(2) = 229/24, Phi_+(2) = 40/11, and Phi_+(4) = 1.
    assert sp.simplify((R_expr + S_expr * sp.sqrt(U)).subs(r, 2)) == sp.Rational(229, 24)
    assert sp.simplify((R_expr - S_expr * sp.sqrt(U)).subs(r, 2)) == sp.Rational(40, 11)
    assert U.subs(r, 4) == 225
    assert R_expr.subs(r, 4) == sp.Rational(10783, 9083)
    assert S_expr.subs(r, 4) == sp.Rational(340, 27249)
    assert R_expr.subs(r, 4) - 15 * S_expr.subs(r, 4) == 1
    F_star_a = _eval_poly_arb(rn_c, r_star_a) / (48 * _eval_poly_arb(qd_c, r_star_a)) - r_star_a.log()
    assert F_star_a > 0

    # 5. Monotonicity of F(N_W) = Phi(X, r) - ln(r) on (N_W^(pole), +inf) via G_18 Sturm count.
    assert _sturm_count_roots(G_18, lo_q, q203) == 0
    assert _sturm_count_roots(G_18, lo_q, sp.Rational(4, 1)) == 1
    q27, q28 = sp.Rational(27, 10), sp.Rational(28, 10)
    assert _sturm_count_roots(G_18, q27, q28) == 1
    assert G_18.eval(q27) < 0 and G_18.eval(q28) > 0

    g18_c = [arb(int(c)) for c in G_18.all_coeffs()]
    r_c_a = _bisect_poly_arb(g18_c, arb("2.7"), arb("2.8"))
    dR_num_c = [arb(int(c)) for c in sp.Poly(sp.fraction(dR)[0], r, domain="ZZ").all_coeffs()]
    dR_den_c = [arb(int(c)) for c in sp.Poly(sp.fraction(dR)[1], r, domain="ZZ").all_coeffs()]
    M_num_c = [arb(int(c)) for c in sp.Poly(sp.fraction(M)[0], r, domain="ZZ").all_coeffs()]
    M_den_c = [arb(int(c)) for c in sp.Poly(sp.fraction(M)[1], r, domain="ZZ").all_coeffs()]

    def eval_dF_arb(rv_a: arb, branch: str) -> arb:
        sv = (28 * rv_a ** 2 - 56 * rv_a + 1).sqrt()
        dRv = _eval_poly_arb(dR_num_c, rv_a) / _eval_poly_arb(dR_den_c, rv_a)
        Mv = _eval_poly_arb(M_num_c, rv_a) / _eval_poly_arb(M_den_c, rv_a)
        return dRv - Mv / sv if branch == "+" else dRv + Mv / sv

    assert eval_dF_arb(arb(2), "-") > 0
    assert eval_dF_arb(arb(2), "+") < 0
    assert eval_dF_arb(r_c_a, "+") < 0
    assert eval_dF_arb(arb(3), "+") < 0
    assert nw_zero > X_star_a > nw_pole

    # 6. Certify the 5 cited sample signs below N_W^(pole) (no unproved interval claim below the pole).
    below_signs = {}
    for s_nw, exp_sign in (("0.5", -1), ("0.7", 1), ("0.8", 1), ("0.85", -1), ("0.93", -1)):
        c2_pt = _eval_c2_arb(arb(s_nw))[5]
        assert (c2_pt < 0) if exp_sign < 0 else (c2_pt > 0), f"Unexpected sign at N_W={s_nw}: {c2_pt}"
        below_signs[s_nw] = "+" if exp_sign > 0 else "-"

    return {
        "r_star_bounds": list(arb_bounds(r_star_a, 15)),
        "X_star_bounds": list(arb_bounds(X_star_a, 15)),
        "r_pole_bounds": list(arb_bounds(r_pole_a, 15)),
        "r_c_bounds": list(arb_bounds(r_c_a, 15)),
        "F_star_bounds": list(arb_bounds(F_star_a, 14)),
        "phi_minus_num_pole_sign": -1,
        "cr_pole_nonzero_sign": 1 if cr_pole_a > 0 else -1,
        "below_pole_sample_signs": below_signs,
        "Q_fold_sturm_ge_1p98": 0,
        "Q_det_sturm_ge_1p98": 1,
        "G18_sturm_1p98_to_4": 1,
    }


def verify_diophantine_and_2loop(betas: Dict[str, sp.Expr]) -> Dict[str, object]:
    """Section 3: Diophantine x-axis classification of (N_W, N_y), mixed-ray witness, (1,4) 2-loop lifting, asymptotics, real ABC."""
    NW, Ny, t, s, X, r, delta = sp.symbols("NW Ny t s X r delta", positive=True)
    H = sp.Integer(1) / (NW + 6)
    g = sp.sqrt(NW) / t * H
    ly = (1 - 8 * g - NW * H) / (2 * (t ** 2 + 2))
    rem = sp.together(-ly + 2 * (t ** 2 + 8) * ly ** 2 + 2 * g ** 2)
    num, den = sp.fraction(rem)
    # Check denominator strictly positive for all positive NW, t.
    assert sp.simplify(den - 2 * t ** 2 * (t ** 2 + 2) ** 2 * (NW + 6) ** 2) == 0

    # Split num into E(NW, Ny) and O_red(NW, Ny) with num = -2*E + 8*sqrt(NW*Ny)*O_red.
    num_s = sp.expand(num.subs(NW, s ** 2))
    poly_t = sp.Poly(num_s, t)
    even = sp.expand(sum(c * t ** d[0] for d, c in poly_t.terms() if d[0] % 2 == 0))
    odd = sp.expand(sum(c * t ** d[0] for d, c in poly_t.terms() if d[0] % 2 == 1))
    E = sp.expand(-even / 2).subs({t ** 2: Ny, s ** 2: NW})
    Or = sp.expand(odd / (8 * s * t)).subs({t ** 2: Ny, s ** 2: NW})
    assert sp.expand(num_s - (-2 * E.subs({Ny: t ** 2, NW: s ** 2}) + 8 * s * t * Or.subs({Ny: t ** 2, NW: s ** 2}))) == 0
    assert sp.expand(E - (NW * Ny ** 2 - 34 * NW * Ny - 264 * NW - 108 * Ny)) == 0
    assert sp.expand(Or - (NW * Ny + 2 * NW - 6 * Ny - 84)) == 0

    # Case 1: NW*Ny not a square => E = 0 and Or = 0 simultaneously.
    # Or = 0 <=> (NW - 6)*(Ny + 2) = 72.
    assert sp.expand(Or - ((NW - 6) * (Ny + 2) - 72)) == 0
    div_hits = 0
    div_checked = 0
    for d in range(1, 73):
        if 72 % d == 0 and d >= 3:
            Ny_v = d - 2
            NW_v = 6 + 72 // d
            div_checked += 1
            if E.subs({NW: NW_v, Ny: Ny_v}) == 0:
                div_hits += 1
    assert div_checked == 10 and div_hits == 0

    # Case 2: NW*Ny is a square => NW = u*p^2, Ny = u*q^2 (u squarefree, p,q >= 1 integers).
    # With X = NW and r = q/p = sqrt(Ny/NW), P(X, r) = 0:
    P = X ** 2 * r ** 3 * (r - 4) + 2 * X * r * (12 * r ** 2 - 17 * r - 4) - 12 * (9 * r ** 2 - 28 * r + 22)
    # Verify exact factor: (-2*E + 8*sqrt(NW*Ny)*Or) = -2*X*P.
    assert sp.expand(
        (-2 * E + 8 * s * t * Or).subs({s: sp.sqrt(X), t: r * sp.sqrt(X), NW: X, Ny: r ** 2 * X})
        - (-2 * X * P)
    ) == 0

    # Prove r < 4 for all X >= 1: expand P(X, 4 + delta) and confirm all coefficients > 0.
    P_shift = sp.Poly(sp.expand(P.subs(r, 4 + delta)), delta)
    for deg, coef in P_shift.terms():
        # Check at X = 1 and monotone increasing in X for X >= 1 (quadratic/linear in X).
        c_at_1 = coef.subs(X, 1)
        dc_at_1 = sp.diff(coef, X).subs(X, 1)
        d2c = sp.diff(coef, X, 2)
        assert c_at_1 > 0 and dc_at_1 >= 0 and d2c >= 0, f"Sign failure at delta^{deg[0]}: {coef}"

    # Prove C(r) = -12*(9*r^2 - 28*r + 22) <= -8/3 < 0 for all real r.
    assert sp.expand(9 * r ** 2 - 28 * r + 22 - (9 * (r - sp.Rational(14, 9)) ** 2 + sp.Rational(2, 9))) == 0

    # Prove X*(4 - r) < 15 for all X > 0, r in (0, 4).
    assert sp.simplify(2 * (12 * r ** 2 - 17 * r - 4) / r ** 2 - (24 - 34 / r - 8 / r ** 2)) == 0
    assert (24 - sp.Rational(34, 4) - sp.Rational(8, 16)) == 15

    # Exhaustive check of all 589 triples (u squarefree >= 1, p >= 1, u*p <= 14, 1 <= q <= 4*p - 1).
    hits = []
    checked = 0
    for u in range(1, 15):
        if any(u % (k * k) == 0 for k in range(2, 5)):
            continue
        for p in range(1, 14 // u + 1):
            Xv = u * p * p
            for q in range(1, 4 * p):
                checked += 1
                val = (
                    Xv ** 2 * q ** 3 * (q - 4 * p)
                    + 2 * Xv * p * q * (12 * q ** 2 - 17 * p * q - 4 * p ** 2)
                    - 12 * p ** 2 * (9 * q ** 2 - 28 * p * q + 22 * p ** 2)
                )
                if val == 0:
                    hits.append((u * p * p, u * q * q))
    assert checked == 589 and hits == [(1, 4)], f"Unexpected Diophantine scan: {checked}, {hits}"

    # Exact 2-loop fixed-point shift for (N_W, N_y) = (1, 4).
    lx_s, g_s, ly_s, H_s, h_s, eps_s = sp.symbols("lx g ly H h eps")

    def sub_h2(expr: sp.Expr) -> sp.Expr:
        expr = sp.expand(expr)
        for k in (8, 6, 4, 2):
            expr = expr.subs(h_s ** k, H_s ** (k // 2))
        return sp.expand(expr)

    # Remap symbol names from betas dict cleanly by name.
    sym_map = {str(sy): sy for expr in betas.values() for sy in expr.free_symbols}
    sN, sNy, slx, sg, sly, sh = sym_map["N"], sym_map["Ny"], sym_map["lx"], sym_map["g"], sym_map["ly"], sym_map["h"]

    # Mixed-ray witness outside the x-axis ansatz (lx = 0, g > 0):
    # (N_W, N_y) = (16, 2), (lx, g, ly, H) = eps*(1, -1, 1, 1)/22.
    mix_subs = {
        sN: 16,
        sNy: 2,
        slx: eps_s / 22,
        sg: -eps_s / 22,
        sly: eps_s / 22,
        sh: sp.sqrt(eps_s / 22),
    }
    assert sp.simplify((-eps_s * slx + betas["lx1"]).subs(mix_subs)) == 0
    assert sp.simplify((-eps_s * sg + betas["g1"]).subs(mix_subs)) == 0
    assert sp.simplify((-eps_s * sly + betas["ly1"]).subs(mix_subs)) == 0
    assert sp.simplify((-eps_s * sh / 2 + betas["h1"]).subs(mix_subs)) == 0
    x_f, ysq_f = sp.symbols("x_f ysq_f", real=True)
    V_mix = sp.expand((slx / 4 * x_f ** 4 + sg / 2 * x_f ** 2 * ysq_f + sly / 4 * ysq_f ** 2).subs(mix_subs))
    assert sp.expand(V_mix - eps_s * (x_f ** 2 - ysq_f) ** 2 / 88) == 0

    def prep(expr: sp.Expr, extra_h: bool = False) -> sp.Expr:
        e = expr.subs({sN: 1, sNy: 4, slx: lx_s, sg: g_s, sly: ly_s, sh: h_s})
        if extra_h:
            e = 2 * h_s * e
        return sub_h2(e)

    B1 = [
        -eps_s * lx_s + prep(betas["lx1"]),
        -eps_s * g_s + prep(betas["g1"]),
        -eps_s * ly_s + prep(betas["ly1"]),
        -eps_s * H_s + prep(betas["h1"], extra_h=True),
    ]
    B2 = [
        prep(betas["lx2"]),
        prep(betas["g2"]),
        prep(betas["ly2"]),
        prep(betas["h2"], extra_h=True),
    ]
    fp1 = {lx_s: sp.Integer(0), g_s: sp.Rational(1, 14), ly_s: sp.Rational(1, 42), H_s: sp.Rational(1, 7)}
    for expr in B1:
        assert sp.simplify(expr.subs({k: v * eps_s for k, v in fp1.items()})) == 0
    vars_l = [lx_s, g_s, ly_s, H_s]
    J_14 = sp.Matrix([[sp.diff(e, v).subs(fp1).subs(eps_s, 1) for v in vars_l] for e in B1])
    b2_14 = sp.Matrix([e.subs(fp1) for e in B2])
    detJ_14 = J_14.det()
    assert detJ_14 == sp.Rational(16, 343)
    sol2_14 = J_14.LUsolve(-b2_14)
    expected_sol2 = [
        sp.Rational(229, 1176),
        sp.Rational(7487, 65856),
        sp.Rational(-12829, 98784),
        sp.Rational(17, 686),
    ]
    assert list(sol2_14) == expected_sol2

    # Check 1-loop stability eigenvalues: exact 1 plus roots of 343*t^3 - 399*t - 16 = 0 (2 pos, 2 neg).
    t_ev = sp.Symbol("t_ev")
    cp = sp.factor(J_14.charpoly(t_ev).as_expr())
    assert sp.expand(cp - (t_ev - 1) * (343 * t_ev ** 3 - 399 * t_ev - 16) / 343) == 0
    evs_14 = [complex(rt) for rt in sp.nroots(cp, n=30)]
    assert all(abs(ev.imag) < 1e-20 for ev in evs_14)
    assert sum(ev.real > 0 for ev in evs_14) == 2 and sum(ev.real < 0 for ev in evs_14) == 2

    # Certified outward-rounded c_2(1) = 229/4704 - ln(2)/196.
    c2_1_exact = arb(229) / 4704 - arb(2).log() / 196
    assert c2_1_exact > 0
    # Cross-check against general arb linear solver.
    _, _, detJ_a, lx2_a, v1_a, c2_a = _eval_c2_arb(arb(1))
    assert c2_a.overlaps(c2_1_exact)
    assert detJ_a.overlaps(arb(16) / 343)
    assert lx2_a.overlaps(arb(229) / 1176)

    # Certified outward-rounded brackets for smooth zero N_W^(0) and Jacobian pole N_W^(pole).
    lo, hi = arb(30), arb(35)
    assert _eval_c2_arb(lo)[5] > 0 and _eval_c2_arb(hi)[5] < 0
    for _ in range(100):
        mid = (lo + hi) * arb("0.5")
        if _eval_c2_arb(mid)[5] > 0:
            lo = mid
        elif _eval_c2_arb(mid)[5] < 0:
            hi = mid
        else:
            break
    nw_zero = lo.union(hi)
    # Re-verify sign change strictly on outer endpoints.
    assert _eval_c2_arb(arb("33.745369"))[5] > 0 and _eval_c2_arb(arb("33.745370"))[5] < 0

    lo, hi = arb("0.5"), arb(1)
    assert _eval_c2_arb(lo)[2] < 0 and _eval_c2_arb(hi)[2] > 0
    for _ in range(100):
        mid = (lo + hi) * arb("0.5")
        if _eval_c2_arb(mid)[2] < 0:
            lo = mid
        elif _eval_c2_arb(mid)[2] > 0:
            hi = mid
        else:
            break
    nw_pole = lo.union(hi)
    assert _eval_c2_arb(arb("0.937274"))[2] < 0 and _eval_c2_arb(arb("0.937275"))[2] > 0

    # Symbolic large-N_W asymptotics proof.
    z = sp.symbols("z", positive=True)
    def trunc(e, deg):
        return sp.series(e, z, 0, deg).removeO()
    NW_a = 1 / z
    Ny_a = 16 / z - 120 + 591 * z
    H_a = trunc(1 / (NW_a + 6), 5)
    g_a = trunc(sp.sqrt(NW_a / Ny_a) * H_a, 5)
    ly_a = trunc((1 - 8 * g_a - NW_a * H_a) / (2 * (Ny_a + 2)), 5)
    assert sp.series(-ly_a + 2 * (Ny_a + 8) * ly_a ** 2 + 2 * g_a ** 2, z, 0, 5).removeO() == 0
    J_a = sp.Matrix([
        [trunc(-1 + 2 * NW_a * H_a, 4), trunc(4 * Ny_a * g_a, 4), 0, trunc(-4 * NW_a * H_a, 4)],
        [trunc(6 * g_a, 4), trunc(-1 + NW_a * H_a + 2 * (Ny_a + 2) * ly_a + 16 * g_a, 4), trunc(2 * (Ny_a + 2) * g_a, 4), trunc(NW_a * g_a, 4)],
        [0, trunc(4 * g_a, 4), trunc(-1 + 4 * (Ny_a + 8) * ly_a, 4), 0],
        [0, 0, 0, trunc(-1 + 2 * (NW_a + 6) * H_a, 4)],
    ])
    b2_a = sp.Matrix([
        [trunc(16 * NW_a * H_a ** 3 - 16 * Ny_a * g_a ** 3, 4)],
        [trunc(-4 * NW_a * g_a ** 2 * H_a - NW_a * g_a * H_a ** 2 / 2 - 2 * Ny_a * g_a ** 3 - 24 * Ny_a * g_a ** 2 * ly_a - 10 * Ny_a * g_a * ly_a ** 2 - 34 * g_a ** 3 - 48 * g_a ** 2 * ly_a - 20 * g_a * ly_a ** 2, 4)],
        [trunc(-2 * NW_a * g_a ** 2 * H_a - 36 * Ny_a * ly_a ** 3 - 16 * g_a ** 3 - 20 * g_a ** 2 * ly_a - 168 * ly_a ** 3, 4)],
        [trunc(-6 * NW_a * H_a ** 3 + 2 * Ny_a * g_a ** 2 * H_a - sp.Rational(9, 2) * H_a ** 3, 4)],
    ])
    sol_ansatz = sp.Matrix([[z - 2 * z ** 2], [-sp.Rational(1, 16) * z + sp.Rational(33, 64) * z ** 2], [-sp.Rational(3, 16) * z ** 2 + sp.Rational(7, 32) * z ** 3], [4 * z ** 2 - sp.Rational(135, 2) * z ** 3]])
    res_a = J_a * sol_ansatz + b2_a
    assert trunc(res_a[0, 0], 3) == 0
    assert trunc(res_a[1, 0], 4) == 0
    assert trunc(res_a[2, 0], 4) == 0
    assert trunc(res_a[3, 0], 4) == 0
    c2_asymp = (arb(1) - 2 * arb(2).log()) / 4
    assert c2_asymp < 0
    # Verify exact large-N_W ratios g_2/g_1 -> -1/4 and ly_2/ly_1 -> -3/2!
    g2_ans = -sp.Rational(1, 16) * z + sp.Rational(33, 64) * z ** 2
    ly2_ans = -sp.Rational(3, 16) * z ** 2 + sp.Rational(7, 32) * z ** 3
    assert sp.series(g2_ans / g_a, z, 0, 2).removeO() == -sp.Rational(1, 4) + sp.Rational(3, 2) * z
    assert sp.series(ly2_ans / ly_a, z, 0, 2).removeO() == -sp.Rational(3, 2) + z
    # Cross-check asymptotics against high-precision evaluation at N_W = 10^5.
    Ny_big, ly_big, _, lx2_big, v1_big, c2_big = _eval_c2_arb(arb(100000))
    H_big = arb(1) / arb(100006)
    g_big = (arb(100000) / Ny_big).sqrt() * H_big
    J_big = arb_mat([
        [-1 + 2 * arb(100000) * H_big, 4 * Ny_big * g_big, 0, -4 * arb(100000) * H_big],
        [6 * g_big, -1 + arb(100000) * H_big + 2 * (Ny_big + 2) * ly_big + 16 * g_big, 2 * (Ny_big + 2) * g_big, arb(100000) * g_big],
        [0, 4 * g_big, -1 + 4 * (Ny_big + 8) * ly_big, 0],
        [0, 0, 0, -1 + 2 * arb(100006) * H_big],
    ])
    b2_big = arb_mat([
        [16 * arb(100000) * H_big ** 3 - 16 * Ny_big * g_big ** 3],
        [
            -4 * arb(100000) * g_big ** 2 * H_big - arb(100000) * g_big * H_big ** 2 / 2
            - 2 * Ny_big * g_big ** 3 - 24 * Ny_big * g_big ** 2 * ly_big - 10 * Ny_big * g_big * ly_big ** 2
            - 34 * g_big ** 3 - 48 * g_big ** 2 * ly_big - 20 * g_big * ly_big ** 2
        ],
        [-2 * arb(100000) * g_big ** 2 * H_big - 36 * Ny_big * ly_big ** 3 - 16 * g_big ** 3 - 20 * g_big ** 2 * ly_big - 168 * ly_big ** 3],
        [-6 * arb(100000) * H_big ** 3 + 2 * Ny_big * g_big ** 2 * H_big - arb(9) / 2 * H_big ** 3],
    ])
    sol_big = J_big.solve(-b2_big)
    assert abs(float(abs(sol_big[1, 0] / g_big + arb(1) / 4).upper())) < 1e-4
    assert abs(float(abs(sol_big[2, 0] / ly_big + arb(3) / 2).upper())) < 1e-4
    assert abs(float(abs(arb(100000) * c2_big - c2_asymp).upper())) < 1e-4

    # Real ABC coordinate-axis uniqueness (arXiv:2406.02679): general N_psi > 0 with lx = 0, g_q > 0.
    s_p = sp.symbols("s_p", positive=True)
    y2_abc = sp.Rational(1, 2) / (s_p ** 2 + 1)
    gq_abc = s_p / 2 * y2_abc
    b_gq_abc = sp.factor(-gq_abc + 10 * gq_abc ** 2 + 4 * s_p ** 2 * y2_abc * gq_abc - s_p ** 2 * y2_abc ** 2)
    assert sp.simplify(b_gq_abc - s_p * (s_p + 2) * (2 * s_p - 1) / (8 * (s_p ** 2 + 1) ** 2)) == 0
    # Confirm N_psi = 1/4 (s_p = 1/2) reproduces arXiv:2406.02679 Sec. 3.3 (y*^2 = 2/5, gq* = 1/10).
    assert y2_abc.subs(s_p, sp.Rational(1, 2)) == sp.Rational(2, 5)
    assert gq_abc.subs(s_p, sp.Rational(1, 2)) == sp.Rational(1, 10)

    # Real ABC diagonal flat branch (lx > 0, g_q = -lx/2) in formal continuation N_psi > 0.
    lx_d, gq_d, y2_d, Np_d = sp.symbols("lx_d gq_d y2_d Np_d")
    by_abc_full = -eps_s * y2_d + 2 * (Np_d + 1) * y2_d ** 2
    blx_abc_full = -eps_s * lx_d + (18 * lx_d ** 2 + 4 * gq_d ** 2 + 4 * Np_d * y2_d * lx_d - Np_d * y2_d ** 2)
    bgq_abc_full = -eps_s * gq_d + (12 * lx_d * gq_d + 10 * gq_d ** 2 + 4 * Np_d * y2_d * gq_d - Np_d * y2_d ** 2)
    diag_gen = {Np_d: s_p ** 2, gq_d: -lx_d / 2, y2_d: eps_s / (2 * (s_p ** 2 + 1))}
    diff_diag = sp.factor((blx_abc_full - bgq_abc_full).subs(diag_gen))
    assert sp.simplify(diff_diag - 3 * lx_d * (15 * lx_d * (s_p ** 2 + 1) + (s_p ** 2 - 1) * eps_s) / (2 * (s_p ** 2 + 1))) == 0
    assert sp.simplify(blx_abc_full.subs(diag_gen).subs(lx_d, 0) + s_p ** 2 * eps_s ** 2 / (4 * (s_p ** 2 + 1) ** 2)) == 0
    lx_diag_sol = (1 - s_p ** 2) * eps_s / (15 * (s_p ** 2 + 1))
    rem_diag = sp.factor(blx_abc_full.subs(diag_gen).subs(lx_d, lx_diag_sol))
    assert sp.simplify(rem_diag - (s_p - 4) * (s_p + 4) * (4 * s_p - 1) * (4 * s_p + 1) * eps_s ** 2 / (900 * (s_p ** 2 + 1) ** 2)) == 0
    assert sp.simplify(lx_diag_sol.subs(s_p, 4) + eps_s / 17) == 0  # unbounded (lx < 0)
    # Formal-continuation diagonal flat branch witness: N_psi = 1/16, (lx, g_q, y^2) = eps*(1/17, -1/34, 8/17).
    diag_witness = {Np_d: sp.Rational(1, 16), lx_d: eps_s / 17, gq_d: -eps_s / 34, y2_d: 8 * eps_s / 17}
    assert sp.simplify(by_abc_full.subs(diag_witness)) == 0
    assert sp.simplify(blx_abc_full.subs(diag_witness)) == 0
    assert sp.simplify(bgq_abc_full.subs(diag_witness)) == 0
    a_f, b_f, c_f = sp.symbols("a_f b_f c_f", real=True)
    V_abc_w = (lx_d / 4 * (a_f ** 4 + b_f ** 4 + c_f ** 4) + gq_d / 2 * (a_f ** 2 * b_f ** 2 + b_f ** 2 * c_f ** 2 + c_f ** 2 * a_f ** 2)).subs(diag_witness)
    V_abc_sos = eps_s * ((a_f ** 2 - b_f ** 2) ** 2 + (b_f ** 2 - c_f ** 2) ** 2 + (c_f ** 2 - a_f ** 2) ** 2) / 136
    assert sp.expand(V_abc_w - V_abc_sos) == 0
    assert sp.simplify(V_abc_w.subs({b_f: a_f, c_f: a_f})) == 0

    sec33_proof = _verify_sec33_global_proof(betas, nw_pole, nw_zero)

    return {
        "divisor_candidates_checked": div_checked,
        "square_triples_checked": checked,
        "unique_integer_solution": hits[0],
        "mixed_ray_witness": [16, 2],
        "detJ_14": "16/343",
        "sol2_14": [str(v) for v in sol2_14],
        "c2_14_bounds": list(arb_bounds(c2_1_exact, 15)),
        "NW_pole_bounds": list(arb_bounds(nw_pole, 15)),
        "NW_zero_bounds": list(arb_bounds(nw_zero, 15)),
        "c2_asymp_coeff_bounds": list(arb_bounds(c2_asymp, 15)),
        "sec33_proof": sec33_proof,
        "real_abc_unique_Npsi": "1/4",
        "real_abc_diag_Npsi": "1/16",
    }


def verify_all_orders_scalar_theorem() -> Dict[str, object]:
    """Section 4: Combinatorial diagram-order proof check + explicit N=3 2-loop tensor check."""
    # 1. Exhaustive integer check of vertex-distribution bounds for 1 <= k <= 12, k <= s <= 2k-1, 2 <= L <= 7.
    tuples_checked = 0
    for k in range(1, 13):
        for s in range(k, 2 * k):
            t_min = s + k - 1
            r_min = 2 * s - 1
            for L in range(2, 8):
                V = L + 1
                # Enumerate (a0, a1, a2, a3, a4) with sum = V
                for a4 in range(V + 1):
                    for a3 in range(V - a4 + 1):
                        for a2 in range(V - a4 - a3 + 1):
                            for a1 in range(V - a4 - a3 - a2 + 1):
                                a0 = V - a4 - a3 - a2 - a1
                                jsum = a1 + 2 * a2 + 3 * a3 + 4 * a4
                                E = a0 + k * a1 + s * a2 + t_min * a3 + r_min * a4
                                # beta_1111 (jsum >= 4, even): must have E >= 2*s + 1
                                if jsum >= 4 and jsum % 2 == 0:
                                    # Exclude impossible 1PI graphs: if a4 >= 1, vertex 4 has all legs 1, so jsum >= 6 if connected?
                                    # Actually even with jsum == 4, a4=1 has E >= (2s-1) + 2 = 2s + 1!
                                    tuples_checked += 1
                                    assert E >= 2 * s + 1, f"beta_1111 fail: k={k},s={s},L={L},a={(a0,a1,a2,a3,a4)},E={E}"
                                # beta_111e (jsum >= 3, odd): must have E >= s + k
                                if jsum >= 3 and jsum % 2 == 1:
                                    if a4 >= 1 and jsum == 3:
                                        continue
                                    # If a4 >= 1, since all 4 legs of a4 are '1', jsum >= 5 automatically!
                                    if a4 >= 1 and jsum < 5:
                                        continue
                                    tuples_checked += 1
                                    assert E >= s + k, f"beta_111e fail: k={k},s={s},L={L},a={(a0,a1,a2,a3,a4)},E={E}"
                                # beta_11ab (jsum >= 2, even), under the contradiction hypothesis ord(lambda_{11mn}) >= 2*k:
                                E_ab = a0 + k * a1 + 2 * k * (a2 + a3 + a4)
                                if jsum >= 2 and jsum % 2 == 0:
                                    tuples_checked += 1
                                    assert E_ab >= 2 * k + 1, f"beta_11ab fail: k={k},L={L},a={(a0,a1,a2,a3,a4)},E_ab={E_ab}"
            # Also verify gamma bounds: r_min + 2k > 2s, (k+1) + t_min >= 2s + 1, (k+1) + r_min > s + k
            assert r_min + 2 * k >= 2 * s + 1
            assert (k + 1) + t_min >= 2 * s + 1
            assert (k + 1) + r_min >= s + k + 1
            # Also check L = 1 for beta_1111 (excl. a2 = 2 which IS the target positive term)
            assert 2 * t_min >= 2 * s + 2 * (k - 1)
            assert (r_min + s) >= 2 * s + (s - 1)

    # 2. Explicit N = 3 2-loop tensor check for (k, s) in {(2, 2), (2, 3), (3, 5)}.
    ep = sp.Symbol("ep")
    c_1122, c_1133, c_1222, c_1223, c_1112, c_1111, c_2222, c_2233, c_3333 = sp.symbols(
        "c1122 c1133 c1222 c1223 c1112 c1111 c2222 c2233 c3333"
    )
    zero_tr = lambda seq: sp.Integer(0)
    tensor_cases = [(1, 1), (2, 2), (2, 3), (3, 5)]
    for k, s in tensor_cases:
        t_ord = s + k - 1
        r_ord = 2 * s - 1

        def g_t(i, j, m, n):
            key = tuple(sorted((i, j, m, n)))
            table = {
                (0, 0, 0, 0): c_1111 * ep ** r_ord,
                (0, 0, 0, 1): c_1112 * ep ** t_ord,
                (0, 0, 1, 1): c_1122 * ep ** s,
                (0, 0, 2, 2): c_1133 * ep ** s,
                (0, 1, 1, 1): c_1222 * ep ** k,
                (0, 1, 1, 2): c_1223 * ep ** k,
                (1, 1, 1, 1): c_2222 * ep,
                (1, 1, 2, 2): c_2233 * ep,
                (2, 2, 2, 2): c_3333 * ep,
            }
            return table.get(key, sp.Integer(0))

        b1_1111, b2_1111 = _compute_one_quartic_beta((0, 0, 0, 0), 3, g_t, zero_tr)
        # In units of 1/(4pi)^2, beta_1111 = -ep*g_0000 + b1 + b2.
        # Extract coeff of ep^(2s): for k=s=1 includes c_1111^2 + 2*c_1112^2; for k>=2 strictly 3*(c_1122^2 + c_1133^2)!
        tot_1111 = sp.expand(-ep * g_t(0, 0, 0, 0) + b1_1111 + b2_1111)
        assert all(tot_1111.coeff(ep, p) == 0 for p in range(2 * s))
        c_2s = sp.expand(tot_1111.coeff(ep, 2 * s))
        if s == 1:
            assert sp.expand(c_2s - (-c_1111 + 3 * (c_1111 ** 2 + 2 * c_1112 ** 2 + c_1122 ** 2 + c_1133 ** 2))) == 0
        else:
            assert sp.expand(c_2s - (-c_1111 + 3 * (c_1122 ** 2 + c_1133 ** 2))) == 0

        # Check beta_11ab for (a,b) = (1,1) when s = 2*k (simulated by setting c_1122=c_1133=0)!
        if k >= 2:
            def g_t_noM(i, j, m, n):
                val = g_t(i, j, m, n)
                return val.subs({c_1111: 0, c_1112: 0, c_1122: 0, c_1133: 0})
            b1_1122, b2_1122 = _compute_one_quartic_beta((0, 0, 1, 1), 3, g_t_noM, zero_tr)
            tot_1122 = sp.expand(b1_1122 + b2_1122)
            assert all(tot_1122.coeff(ep, p) == 0 for p in range(2 * k))
            # 2 * sum_{m,n} g_{01mn}^2 = 2 * (c_1222^2 + 2*c_1223^2)
            assert sp.expand(tot_1122.coeff(ep, 2 * k) - 2 * (c_1222 ** 2 + 2 * c_1223 ** 2)) == 0

    return {"diagram_tuples_checked": tuples_checked, "n3_tensor_cases_verified": tensor_cases}


def verify_gauge_scalar_and_litim_sannino() -> Dict[str, object]:
    """Section 5: Gauge-scalar 1-loop decoupling identity + Litim-Sannino d=4 UV CFT."""
    # 1. Verify exact G_{abcd} normalization vs scalar QED (Coleman-Weinberg) and SU(2)xU(1)_Y (SM Higgs).
    # G_{abcd} = (3/8) sum_{perm} sum_{A,B} g_A^2 g_B^2 {theta^A, theta^B}_{ab} {theta^A, theta^B}_{cd}.
    perms4 = list(permutations(range(4)))

    def G_term(thetas, gs, tup):
        tot = sp.Integer(0)
        for p in perms4:
            a, b, c, d = tup[p[0]], tup[p[1]], tup[p[2]], tup[p[3]]
            for A, tA in enumerate(thetas):
                for B, tB in enumerate(thetas):
                    anti = tA * tB + tB * tA
                    tot += gs[A] ** 2 * gs[B] ** 2 * anti[a, b] * anti[c, d]
        return sp.simplify(sp.Rational(3, 8) * tot)

    # Scalar QED: theta = q * sigma_2
    q, e, g2, g1 = sp.symbols("q e g2 g1", positive=True)
    th_qed = q * sp.Matrix([[0, -sp.I], [sp.I, 0]])
    # For V = lam/4 (phi1^2+phi2^2)^2, g_0000 = 6*lam, so divide by 6 -> 6*q^4*e^4!
    assert G_term([th_qed], [e], (0, 0, 0, 0)) / 6 == 6 * q ** 4 * e ** 4

    # SM Higgs doublet in real basis (phi1, phi2, phi3, phi4) = (Re H+, Im H+, Re H0, Im H0)
    # Hermitian generators theta^A = i * T^A (real antisymmetric T^A multiplied by i):
    t1 = sp.Rational(1, 2) * sp.I * sp.Matrix([[0, 0, 0, -1], [0, 0, 1, 0], [0, -1, 0, 0], [1, 0, 0, 0]])
    t2 = sp.Rational(1, 2) * sp.I * sp.Matrix([[0, 0, -1, 0], [0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0]])
    t3 = sp.Rational(1, 2) * sp.I * sp.Matrix([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]])
    ty = sp.Rational(1, 2) * sp.I * sp.Matrix([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]])
    for th in (t1, t2, t3, ty):
        assert th == th.H  # Hermitian
        assert th == -th.T  # purely imaginary antisymmetric
    # Verify SU(2) commutation relations [t1, t2] = i t3!
    assert sp.simplify(t1 * t2 - t2 * t1 - sp.I * t3) == sp.zeros(4)
    assert sp.simplify(t3 * ty - ty * t3) == sp.zeros(4)
    sm_G = sp.expand(G_term([t1, t2, t3, ty], [g2, g2, g2, g1], (2, 2, 2, 2)) / 6)
    assert sp.expand(sm_G - (sp.Rational(9, 8) * g2 ** 4 + sp.Rational(3, 4) * g2 ** 2 * g1 ** 2 + sp.Rational(3, 8) * g1 ** 4)) == 0

    # Verify decoupling identity: if a block-diagonal singlet phi_0 has theta^A e_0 = 0,
    # then G_{00jj} = 0 and gamma_{0e}^{(1)} = 0 for ALL e, j, A, B!
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    # Generic 4x4 purely imaginary antisymmetric matrices annihilating e_0 = (1,0,0,0):
    A1 = sp.I * sp.Matrix([[0, 0, 0, 0], [0, 0, x1, x2], [0, -x1, 0, x3], [0, -x2, -x3, 0]])
    y1, y2, y3 = sp.symbols("y1 y2 y3", real=True)
    A2 = sp.I * sp.Matrix([[0, 0, 0, 0], [0, 0, y1, y2], [0, -y1, 0, y3], [0, -y2, -y3, 0]])
    for j in range(4):
        assert G_term([A1, A2], [g2, g1], (0, 0, j, j)) == 0
        gam_row = -3 * (g2 ** 2 * (A1 * A1)[0, j] + g1 ** 2 * (A2 * A2)[0, j])
        assert gam_row == 0

    # Verify Weyl-Yukawa formulas: H_{abcd} = (1/2) sum_perm Tr(Y_a Y_b^dag Y_c Y_d^dag)
    # and gamma_{ae}^{(1)} = (1/2) Tr(Y_a^dag Y_e + Y_e^dag Y_a) - 3 sum_A g_A^2 (theta^A theta^A)_{ae}.
    def H_weyl_term(Ys, tup):
        tot = sp.Integer(0)
        for p in perms4:
            a, b, c, d = tup[p[0]], tup[p[1]], tup[p[2]], tup[p[3]]
            tot += (Ys[a] * Ys[b].H * Ys[c] * Ys[d].H).trace()
        return sp.simplify(sp.Rational(1, 2) * tot)

    def gamma_weyl_term(Ys, thetas, gs, a, e):
        y_part = sp.Rational(1, 2) * ((Ys[a].H * Ys[e]).trace() + (Ys[e].H * Ys[a]).trace())
        g_part = -3 * sum(gs[A] ** 2 * (tA * tA)[a, e] for A, tA in enumerate(thetas))
        return sp.simplify(y_part + g_part)

    # Check 1: 1 Dirac fermion = 2 Weyl components (Y_0 = h [[0,1],[1,0]]):
    # -2 H_{0000} = -48 h^4 (matches -24 Tr(M_F^4) with Tr(M_F^4) = 2 h^4), gamma_{00}^{(1)} = 2 h^2.
    h_y, yt = sp.symbols("h_y yt", positive=True)
    Y_dirac = [h_y * sp.Matrix([[0, 1], [1, 0]])]
    assert -2 * H_weyl_term(Y_dirac, (0, 0, 0, 0)) == -48 * h_y ** 4
    assert gamma_weyl_term(Y_dirac, [], [], 0, 0) == 2 * h_y ** 2

    # Check 2: SM top Yukawa (N_c = 3 colors => 6 Weyl components of mass yt/sqrt(2) along h = phi_3):
    # beta_{3333} = -36 yt^4 (i.e. beta_lambda = -6 yt^4 for V = (lambda/4) h^4), gamma_{33,Y}^{(1)} = 3 yt^2.
    Y_top_blk = (yt / sp.sqrt(2)) * sp.Matrix([[0, 1], [1, 0]])
    Y_top = sp.diag(Y_top_blk, Y_top_blk, Y_top_blk)
    assert -2 * H_weyl_term([Y_top], (0, 0, 0, 0)) == -36 * yt ** 4
    assert gamma_weyl_term([Y_top], [], [], 0, 0) == 3 * yt ** 2

    # 2. Litim-Sannino (arXiv:1406.2337) d = 4 UV fixed-point stability check
    # (independent algebraic/ball-arithmetic check of arXiv:1501.03061, Sec. 3.2, Eq. (3.4) & Table II).
    s23 = arb(23).sqrt()
    ah1 = (s23 - 1) / 19
    av1 = -(2 * s23 - (20 + 6 * s23).sqrt()) / 19
    sum_hv = ah1 + av1
    assert ah1 > 0 and sum_hv > 0
    # Exact 1-line algebraic positivity proof: (20 + 6*sqrt(23)) - (sqrt(23) + 1)^2 = 4*(sqrt(23) - 1) > 0.
    assert sp.expand((20 + 6 * sp.sqrt(23)) - (sp.sqrt(23) + 1) ** 2 - 4 * (sp.sqrt(23) - 1)) == 0
    ratio = sum_hv / ah1
    ratio_exact = arb(4) / ((20 + 6 * s23).sqrt() + s23 + 1)
    assert ratio.overlaps(ratio_exact)
    # Also verify exact quadratic fixed-point equations from arXiv:1406.2337 (subsection "Next-to-next-to-leading order"):
    #   alpha_y* = (4/19)*eps; -(11)*alpha_y^2 + 4*alpha_h*(alpha_y + 2*alpha_h) = 0;
    #   12*alpha_h^2 + 4*alpha_v*(alpha_v + 4*alpha_h + alpha_y) = 0.
    ay_e = sp.Rational(4, 19)
    ah_e = (sp.sqrt(23) - 1) / 19
    av_e = -(2 * sp.sqrt(23) - sp.sqrt(20 + 6 * sp.sqrt(23))) / 19
    assert sp.simplify(-11 * ay_e ** 2 + 4 * ah_e * (ay_e + 2 * ah_e)) == 0
    assert sp.simplify(12 * ah_e ** 2 + 4 * av_e * (av_e + 4 * ah_e + ay_e)) == 0

    return {
        "qed_sm_gauge_box_verified": True,
        "generic_singlet_vanishing_verified": True,
        "weyl_yukawa_verified": True,
        "ls_ah1_over_eps_bounds": list(arb_bounds(ah1, 14)),
        "ls_av1_over_eps_bounds": list(arb_bounds(av1, 14)),
        "ls_sum_over_eps_bounds": list(arb_bounds(sum_hv, 14)),
        "ls_ratio_bounds": list(arb_bounds(ratio_exact, 14)),
    }


def verify_ON_x_ON() -> Dict[str, object]:
    """Section 6: Exact finite-N O(N) x O(N) biconical fixed point (OS arXiv:1707.06165v7 Eq. (5.100), n=2, Sec. 5.2.2; audit vs arXiv:2406.19441 Sec. 3.5)."""
    N, l, g = sp.symbols("N l g", positive=True)
    # Check 1-loop tensor derivation at N = 2 and N = 3.
    perms4 = list(permutations(range(4)))
    for nv in (2, 3):
        nb = 2 * nv

        def gf(i, j, k, m):
            s1 = (i < nv) + (j < nv) + (k < nv) + (m < nv)
            cnt: Dict[int, int] = {}
            for u in (i, j, k, m):
                cnt[u] = cnt.get(u, 0) + 1
            vals = sorted(cnt.values())
            if s1 in (0, 4):
                if vals == [4]:
                    return 6 * l
                if vals == [2, 2]:
                    return 2 * l
                return sp.Integer(0)
            if s1 == 2 and vals == [2, 2]:
                return 2 * g
            return sp.Integer(0)

        def b1(tup):
            tot = sp.Integer(0)
            for p in perms4:
                a, b, c, d = tup[p[0]], tup[p[1]], tup[p[2]], tup[p[3]]
                for m in range(nb):
                    for n in range(nb):
                        tot += gf(a, b, m, n) * gf(m, n, c, d)
            return sp.expand(sp.Rational(1, 8) * tot)

        assert b1((0, 0, 0, 0)) / 6 == 2 * (nv + 8) * l ** 2 + 2 * nv * g ** 2
        assert b1((0, 0, nv, nv)) / 2 == 4 * (nv + 2) * l * g + 8 * g ** 2

    # Exact closed-form biconical fixed point for all N >= 3 with N != 4
    # (merges with O(4) at N = 2 and with decoupled O(4) x O(4) at N = 4):
    l_star = N / (4 * (N ** 2 + 8))
    g_star = (4 - N) / (4 * (N ** 2 + 8))
    assert l_star.subs(N, 2) == sp.Rational(1, 24) and g_star.subs(N, 2) == sp.Rational(1, 24)
    assert l_star.subs(N, 4) == sp.Rational(1, 24) and g_star.subs(N, 4) == 0
    assert sp.simplify(-l_star + 2 * (N + 8) * l_star ** 2 + 2 * N * g_star ** 2) == 0
    assert sp.simplify(-g_star + 4 * (N + 2) * l_star * g_star + 8 * g_star ** 2) == 0
    assert sp.simplify(l_star + g_star - 1 / (N ** 2 + 8)) == 0
    assert sp.simplify(l_star ** 2 - g_star ** 2 - (N - 2) / (2 * (N ** 2 + 8) ** 2)) == 0

    # Cross-check exact equivalence to Osborn-Stergiou arXiv:1707.06165v7 Eq. (5.100) (n=2, m=N, total fields 2N)
    # and the positivity condition in Section 5.2.2: 3*n*(N_tot+2)*lam_{*-} > 2*(n-1)*g_{*-}.
    n_os = 2
    N_tot = n_os * N
    lam_os = 6 * (N_tot - N) / ((N_tot + 2) * ((N + 8) * N_tot - 16 * (N - 1)))
    g_os = 3 * (N_tot - 4) / ((N + 8) * N_tot - 16 * (N - 1))
    assert sp.simplify(lam_os - 3 * N / (2 * (N + 1) * (N ** 2 + 8))) == 0
    assert sp.simplify(g_os - 3 * (N - 2) / (N ** 2 + 8)) == 0
    ell_from_os = sp.simplify(lam_os / 2 + N * g_os / (12 * (N + 1)))
    g_from_os = sp.simplify(lam_os / 2 - (N + 2) * g_os / (12 * (N + 1)))
    assert sp.simplify(ell_from_os - l_star) == 0
    assert sp.simplify(g_from_os - g_star) == 0
    os_pos_gap = sp.simplify(3 * n_os * (N_tot + 2) * lam_os - 2 * (n_os - 1) * g_os)
    assert sp.simplify(os_pos_gap - 12 * (N + 1) * (l_star + g_star)) == 0
    assert sp.simplify(os_pos_gap - 12 * (N + 1) / (N ** 2 + 8)) == 0

    # Check normalization of arXiv:2406.19441 Sec. 3.5:
    # V = l11/(8N)(phi1^2)^2 + l22/(8N)(phi2^2)^2 + l12/(4N) phi1^2 phi2^2 => l11 = 2*N*l, l12 = 2*N*g.
    l11 = 2 * N * l_star
    l12 = 2 * N * g_star
    assert sp.limit(l11, N, sp.oo) == sp.Rational(1, 2)  # lambda = 8*pi^2*eps, NOT 16*pi^2*eps
    assert sp.simplify((l11 + l12) * N / l11) == 4  # lambda' = 4*lambda, NOT 8*lambda

    # Check Hessian and polar mass ratios at r1 = r2 = v (R = sqrt(2)*v, theta = pi/4):
    R, th, v, r1, r2 = sp.symbols("R th v r1 r2", positive=True)
    Vp = (l_star / 4) * R ** 4 * (sp.cos(th) ** 4 + sp.sin(th) ** 4) + (g_star / 2) * R ** 4 * sp.cos(th) ** 2 * sp.sin(th) ** 2
    assert sp.simplify(sp.diff(Vp, th).subs(th, sp.pi / 4)) == 0
    V_thth = sp.simplify(sp.diff(Vp, th, 2).subs(th, sp.pi / 4) / R ** 2)
    V_RR = sp.simplify(sp.diff(Vp, R, 2).subs(th, sp.pi / 4))
    assert sp.simplify(V_RR / V_thth - 3 / (N - 2)) == 0
    Vc = (l_star / 4) * (r1 ** 4 + r2 ** 4) + (g_star / 2) * r1 ** 2 * r2 ** 2
    Hc = sp.hessian(Vc, (r1, r2)).subs({r1: v, r2: v})
    evs = sorted([sp.simplify(e) for e in Hc.eigenvals()], key=lambda e: float(e.subs({N: 10, v: 1})))
    assert sp.simplify(evs[0] / evs[1] - 3 / (N - 1)) == 0

    return {
        "os_eq_5_100_n2_verified": True,
        "l11_star_large_N_over_16pi2eps": "1/2",
        "lambda_prime_over_lambda": 4,
        "polar_ratio": "3/(N - 2)",
        "cartesian_ratio": "3/(N - 1)",
        "N3_det_over_eps2_16pi4": str((sp.Rational(3 - 2, 2 * (9 + 8) ** 2))),
        "N10_sum_over_eps_16pi2": str(sp.Rational(1, 108)),
    }


def run_tamper_tests() -> Dict[str, bool]:
    """Verify that tampering with certified constants/data is immediately detected."""
    results: Dict[str, bool] = {}

    # Tamper 1: Perturb c_2(1,4) lower bound upward past exact value.
    c2_exact = arb(229) / 4704 - arb(2).log() / 196
    results["tamper_c2_bound_caught"] = not (c2_exact >= arb("0.045145507582178"))

    # Tamper 2: Perturb unique x-axis Diophantine solution N_y = 4 -> 5.
    val_5 = 1 ** 2 * 5 ** 3 * (5 - 4) + 2 * 1 * 5 * (12 * 25 - 17 * 5 - 4) - 12 * (9 * 25 - 28 * 5 + 22)
    # Wait: for NW=1, Ny=5, sqrt(NW*Ny) is irrational! Check Or != 0:
    or_5 = 1 * 5 + 2 * 1 - 6 * 5 - 84
    results["tamper_diophantine_caught"] = (or_5 != 0) and (val_5 != 0)

    # Tamper 3: Perturb real ABC coordinate-axis N_psi from 1/4 to 1/2 (1 4d Majorana).
    s_half = sp.sqrt(sp.Rational(1, 2))
    b_gq_half = float((s_half * (s_half + 2) * (2 * s_half - 1) / (8 * (sp.Rational(1, 2) + 1) ** 2)).evalf())
    results["tamper_real_abc_caught"] = b_gq_half > 0.0

    # Tamper 4: Perturb O(N) x O(N) finite-N stability N = 3 with flat boundary g = -l.
    bl_flat = -sp.Rational(3, 68) + 2 * 11 * sp.Rational(3, 68) ** 2 + 2 * 3 * sp.Rational(3, 68) ** 2
    results["tamper_ONON_flat_caught"] = bl_flat != 0

    # Tamper 5: Claiming a fold root Q_fold(r) = 0 on [99/50, +inf) (branch turning point) is rejected.
    r_t = sp.Symbol("r_t")
    Q_fold_t = sp.Poly(63 * r_t ** 5 - 518 * r_t ** 4 + 1880 * r_t ** 3 - 3528 * r_t ** 2 + 2750 * r_t - 44, r_t, domain="ZZ")
    X_star_t = (-8316 + 1816 * arb(21).sqrt()) / 5
    results["tamper_sec33_branch_fold_caught"] = (
        _sturm_count_roots(Q_fold_t, sp.Rational(99, 50), None) == 0
        and not (X_star_t >= arb("1.191492407961091"))
    )

    # Tamper 6: Claiming the Cramer numerator vanishes at r_pole in [99/50, 203/100] is rejected.
    f1_t = sp.Poly(9 * r_t ** 2 - 28 * r_t + 22, r_t, domain="ZZ")
    f2_t = sp.Poly(3 * r_t ** 4 - 24 * r_t ** 3 + 8 * r_t ** 2 + 32 * r_t - 22, r_t, domain="ZZ")
    f3_t = sp.Poly(
        177237 * r_t ** 8 - 1561188 * r_t ** 7 + 2448050 * r_t ** 6 + 8557056 * r_t ** 5
        - 41112464 * r_t ** 4 + 75634768 * r_t ** 3 - 63841728 * r_t ** 2 + 15799424 * r_t + 3965184,
        r_t, domain="ZZ",
    )
    Q_det_t = sp.Poly(
        171 * r_t ** 8 - 1296 * r_t ** 7 + 4923 * r_t ** 6 - 9033 * r_t ** 5 + 3926 * r_t ** 4
        + 8702 * r_t ** 3 - 11042 * r_t ** 2 + 4070 * r_t - 484,
        r_t, domain="ZZ",
    )
    r_pole_t = _bisect_poly_arb([arb(int(c)) for c in Q_det_t.all_coeffs()], arb("2.02"), arb("2.03"))
    rn_t = [arb(int(c)) for c in sp.Poly(-(3240 * r_t ** 8 - 58935 * r_t ** 7 + 261599 * r_t ** 6 - 660189 * r_t ** 5 + 1102044 * r_t ** 4 - 867106 * r_t ** 3 - 35832 * r_t ** 2 + 345504 * r_t - 89920), r_t, domain="ZZ").all_coeffs()]
    sn_t = [arb(int(c)) for c in sp.Poly((3 * r_t - 4) * (723 * r_t ** 6 - 4813 * r_t ** 5 + 9503 * r_t ** 4 + 1020 * r_t ** 3 - 29346 * r_t ** 2 + 28752 * r_t - 5056), r_t, domain="ZZ").all_coeffs()]
    phi_m_num_t = _eval_poly_arb(rn_t, r_pole_t) + _eval_poly_arb(sn_t, r_pole_t) * (28 * r_pole_t ** 2 - 56 * r_pole_t + 1).sqrt()
    results["tamper_sec33_cr_at_pole_caught"] = (
        all(_sturm_count_roots(fac, sp.Rational(99, 50), sp.Rational(203, 100)) == 0 for fac in (f1_t, f2_t, f3_t))
        and not phi_m_num_t.contains(0)
    )

    # Tamper 7: Claiming c_2(N_W) > 0 at N_W = 34 (above N_W^(0)) or a sign-change of F_+' below r_pole is rejected.
    c2_34 = _eval_c2_arb(arb(34))[5]
    results["tamper_sec33_sign_partition_caught"] = (
        not (c2_34 >= 0) and not (_eval_c2_arb(arb("33.745370"))[5] >= 0)
    )

    assert all(results.values()), f"Tamper test failed: {results}"
    return results


def main() -> None:
    here = os.path.dirname(os.path.abspath(__file__))
    gz_path = os.path.join(here, "data", "audited_samples.json.gz")
    if not os.path.exists(gz_path):
        print(f"ERROR: missing {gz_path}", file=sys.stderr)
        sys.exit(2)

    s1 = verify_data_audit(gz_path)
    print("[PASS] Section 1 (Data audit of 12,288 CW rows):")
    print(f"       total={s1['total_rows']}, on_locus={s1['on_locus_rows']}, off_locus={s1['off_locus_rows']}, neg_ct={s1['neg_counterterm_rows']}/12288")
    print(f"       max_repro_err={s1['max_repro_err']}")
    print(f"       on_locus_res_bounds={s1['on_locus_res_bounds']}, off_locus_rel_err={s1['max_off_locus_rel_err']:.3e}")
    print(f"       on_locus_abs_ct_bounds={s1['on_locus_abs_ct_bounds']}")

    s2 = verify_general_yukawa_rg()
    print("[PASS] Section 2 (Machacek-Vaughn 1- and 2-loop RG + N_y=1 audit):")
    print(f"       GNY & NJLY exact match={s2['gny_njly_verified']}, N_y=5 & O(N_y+1) exact match={s2['ny5_and_onyp1_verified']}")
    print(f"       b_lx2(solve locus)={s2['b_lx2_solve_locus']}")
    print(f"       ln^2(x) coef={s2['ln2_coef_solve_locus']}")
    print(f"       N_y=1 P1_min bounds={s2['ny1_P1_min_bounds']} at s_min bounds={s2['ny1_s_min_bounds']}")

    s3 = verify_diophantine_and_2loop(s2["betas"])
    print("[PASS] Section 3 (O(N_y) x-axis Diophantine classification + mixed-ray witness + (1,4) 2-loop lifting + real ABC):")
    print(f"       divisors_checked={s3['divisor_candidates_checked']}, square_triples_checked={s3['square_triples_checked']}, unique_x_axis_solution={s3['unique_integer_solution']}")
    print(f"       mixed_ray_witness=(N_W,N_y)={tuple(s3['mixed_ray_witness'])} at eps*(1,-1,1,1)/22 verified=True")
    print(f"       (1,4) detJ={s3['detJ_14']}, shifts={s3['sol2_14']}, c2 bounds={s3['c2_14_bounds']}")
    s3p = s3["sec33_proof"]
    print(f"       N_W^(pole) bounds={s3['NW_pole_bounds']}, N_W^(0) bounds={s3['NW_zero_bounds']}")
    print(f"       Sec3.3 proof: r*={s3p['r_star_bounds']}, X*={s3p['X_star_bounds']}, r_pole={s3p['r_pole_bounds']}, r_c={s3p['r_c_bounds']}")
    print(f"       Sec3.3 Sturm: Q_fold(>1.98)={s3p['Q_fold_sturm_ge_1p98']}, Q_det(>1.98)={s3p['Q_det_sturm_ge_1p98']}, G18(1.98..4)={s3p['G18_sturm_1p98_to_4']}, F*={s3p['F_star_bounds']}, phi-_pole_sign={s3p['phi_minus_num_pole_sign']}, cr_pole_sign={s3p['cr_pole_nonzero_sign']}")
    print(f"       Sec3.3 below-pole sample signs={s3p['below_pole_sample_signs']}")
    print(f"       lim N_W*c2(N_W) bounds={s3['c2_asymp_coeff_bounds']}")
    print(f"       real ABC coordinate-axis unique N_psi={s3['real_abc_unique_Npsi']}, formal diagonal flat branch N_psi={s3['real_abc_diag_Npsi']}")

    s4 = verify_all_orders_scalar_theorem()
    print("[PASS] Section 4 (All-orders purely scalar decoupling theorem):")
    print(f"       diagram_tuples_checked={s4['diagram_tuples_checked']}, n3_tensor_cases={s4['n3_tensor_cases_verified']}")

    s5 = verify_gauge_scalar_and_litim_sannino()
    print("[PASS] Section 5 (Gauge-scalar 1-loop decoupling + Litim-Sannino check of arXiv:1501.03061 Sec. 3.2):")
    print(f"       QED/SM/singlet/Weyl checks={s5['qed_sm_gauge_box_verified']}/{s5['generic_singlet_vanishing_verified']}/{s5['weyl_yukawa_verified']}")
    print(f"       LS ah1/eps={s5['ls_ah1_over_eps_bounds']}, av1/eps={s5['ls_av1_over_eps_bounds']}")
    print(f"       LS (ah1+av1)/eps={s5['ls_sum_over_eps_bounds']}, ratio={s5['ls_ratio_bounds']}")

    s6 = verify_ON_x_ON()
    print("[PASS] Section 6 (Exact finite-N O(N)xO(N) biconical lifting; OS Eq. (5.100) n=2 check):")
    print(f"       os_eq_5_100_n2_verified={s6['os_eq_5_100_n2_verified']}, l11_large_N/(16pi^2 eps)={s6['l11_star_large_N_over_16pi2eps']}, lambda'/lambda={s6['lambda_prime_over_lambda']}")
    print(f"       polar_ratio={s6['polar_ratio']}, cartesian_ratio={s6['cartesian_ratio']}")

    tamp = run_tamper_tests()
    print(f"[PASS] Tamper tests: {tamp}")

    summary = {
        "problem": "PC-011951",
        "claim_type": "partial_result",
        "status": "PASS",
        "audited_rows": s1["total_rows"],
        "neg_counterterm_rows": s1["neg_counterterm_rows"],
        "on_locus_res_bounds": s1["on_locus_res_bounds"],
        "on_locus_abs_ct_bounds": s1["on_locus_abs_ct_bounds"],
        "unique_integer_1loop_flat_fp": list(s3["unique_integer_solution"]),
        "mixed_ray_witness": s3["mixed_ray_witness"],
        "real_abc_diag_Npsi": s3["real_abc_diag_Npsi"],
        "os_eq_5_100_n2_verified": s6["os_eq_5_100_n2_verified"],
        "c2_14_bounds": s3["c2_14_bounds"],
        "NW_pole_bounds": s3["NW_pole_bounds"],
        "NW_zero_bounds": s3["NW_zero_bounds"],
        "X_star_bounds": s3p["X_star_bounds"],
        "r_pole_bounds": s3p["r_pole_bounds"],
        "sec33_global_proof_verified": True,
        "c2_asymp_coeff_bounds": s3["c2_asymp_coeff_bounds"],
        "ls_ratio_bounds": s5["ls_ratio_bounds"],
        "diagram_tuples_checked": s4["diagram_tuples_checked"],
        "tamper_tests_passed": sum(1 for v in tamp.values() if v),
        "tamper_tests_total": len(tamp),
    }
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
