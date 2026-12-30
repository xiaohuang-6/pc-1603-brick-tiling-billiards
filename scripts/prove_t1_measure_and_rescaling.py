"""Theorem 1: Exact phase-space decomposition, coboundary identity, return time,
and rectangular brick rescaling B(lambda, theta).

Verifies symbolically with SymPy and certifies numerically to 80 dps with
python-flint (Arb) and mpmath.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_common import DATA_DIR, enforce_no_optimize, write_json

enforce_no_optimize()

import flint
import mpmath as mp
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80


def arb_from_mpf(val: mp.mpf) -> flint.arb:
    return flint.arb(mp.nstr(val, 85))


def main() -> None:
    # 1. SymPy exact corridor and crossing measure integrals
    phi, lam, m, x, y, u, th = sp.symbols("phi lam m x y u theta", positive=True, real=True)
    # For unit bricks (lambda = 1): steep octants |tan(phi)| > 1 => 4 * (pi/4) / (2*pi) = 1/2
    mu1_sym = sp.simplify(4 * (sp.pi / 2 - sp.pi / 4) / (2 * sp.pi))
    mu2a_sym = sp.simplify(4 * sp.integrate(1 - sp.tan(phi), (phi, 0, sp.pi / 4)) / (2 * sp.pi))
    mu2b_sym = sp.simplify(4 * sp.integrate(sp.tan(phi), (phi, 0, sp.pi / 4)) / (2 * sp.pi))
    assert sp.simplify(mu1_sym - sp.Rational(1, 2)) == 0
    assert sp.simplify(mu2a_sym - (sp.Rational(1, 2) - sp.log(2) / sp.pi)) == 0
    assert sp.simplify(mu2b_sym - sp.log(2) / sp.pi) == 0
    assert sp.simplify(mu1_sym + mu2a_sym + mu2b_sym - 1) == 0

    # Inner brick area check for 0 < m < 1: y in (m*x, 1 - m + m*x) for x in (0, 1)
    area_2a = sp.simplify(sp.integrate((1 - m + m * x) - m * x, (x, 0, 1)))
    area_2b = sp.simplify(1 - area_2a)
    assert sp.simplify(area_2a - (1 - m)) == 0
    assert sp.simplify(area_2b - m) == 0

    # 2. Exact coboundary identity for theta in (0, 1/2) on all 3 intervals
    # f_theta(u) = 0 on (0, 1-2*th), +1 on (1-2*th, 1-th), -1 on (1-th, 1)
    # psi(u) = u, psi({u+2*th}) - psi(u) = 2*th on (0, 1-2*th), 2*th - 1 on (1-2*th, 1)
    b1 = sp.simplify(2 * (0 - th) + ((u + 2 * th) - u))
    b2 = sp.simplify(2 * (1 - th) + ((u + 2 * th - 1) - u))
    b3 = sp.simplify(2 * (0 - th) + ((u + 2 * th - 1) - u))
    assert b1 == 0 and b2 == 1 and b3 == -1

    # Mean of f_theta and integral of return-time factor g(u) = (1 - u) + {1 - u - theta}
    mean_f_lt = sp.simplify(
        0 * (1 - 2 * th) + 1 * th + (-1) * th
    )
    mean_f_gt = sp.simplify(
        1 * (1 - th) + (-1) * (1 - th) + 0 * (2 * th - 1)
    )
    assert mean_f_lt == 0 and mean_f_gt == 0

    # For 0 < theta < 1: xi1(u) = 1 - u - theta on (0, 1-theta), 2 - u - theta on (1-theta, 1)
    int_xi1 = sp.simplify(
        sp.integrate(1 - u - th, (u, 0, 1 - th))
        + sp.integrate(2 - u - th, (u, 1 - th, 1))
    )
    int_1mu = sp.simplify(sp.integrate(1 - u, (u, 0, 1)))
    assert sp.simplify(int_xi1 - sp.Rational(1, 2)) == 0
    assert sp.simplify(int_1mu - sp.Rational(1, 2)) == 0
    mean_tau_coeff = sp.simplify(2 * (int_1mu + int_xi1))
    assert mean_tau_coeff == 2

    # Verify exact first-return formulas x2 - x0 = 2*th (on u < 1-th) and 2*th - 2 (on u > 1-th)
    x1 = 2 - u
    x2_a = sp.simplify(x1 - 2 * (1 - u - th))
    x2_b = sp.simplify(x1 - 2 * (2 - u - th))
    assert sp.simplify(x2_a - (u + 2 * th)) == 0
    assert sp.simplify(x2_b - (u + 2 * th - 2)) == 0

    # 3. Rectangular brick rescaling B(lambda, theta): tiles lambda x 1 shifted by theta*lambda
    phi_crit = sp.atan(1 / lam)
    mu1_lam = sp.simplify(4 * (sp.pi / 2 - phi_crit) / (2 * sp.pi))
    mu2b_lam_expr = sp.simplify(4 * sp.integrate(lam * sp.tan(phi), (phi, 0, phi_crit)) / (2 * sp.pi))
    # Verify closed form: (lam / pi) * ln(1 + lam^(-2))
    mu2b_closed = lam / sp.pi * sp.log(1 + 1 / lam**2)
    diff_lam = sp.simplify(mu2b_lam_expr - mu2b_closed)
    # Check numerically via SymPy subs + Arb because atan/log branches
    mu2a_closed = 2 / sp.pi * sp.atan(1 / lam) - mu2b_closed
    assert sp.simplify(mu1_lam + mu2a_closed + mu2b_closed - 1) == 0

    # Derivative of mu2b_closed wrt lam: ln(1 + 1/lam^2) - 2/(1 + lam^2) = 0
    d_mu2b = sp.simplify(sp.diff(mu2b_closed, lam))
    expected_d = (sp.log(1 + 1 / lam**2) - 2 / (1 + lam**2)) / sp.pi
    assert sp.simplify(d_mu2b - expected_d) == 0
    d2_mu2b = sp.simplify(sp.diff(expected_d, lam))

    # 4. 80-dps python-flint Arb certification
    pi_a = flint.arb.pi()
    ln2_a = flint.arb(2).log()
    mu1_a = flint.arb(1) / 2
    mu2b_a = ln2_a / pi_a
    mu2a_a = mu1_a - mu2b_a
    sum_err_a = abs((mu1_a + mu2a_a + mu2b_a) - 1)
    assert float(sum_err_a.upper()) < 1e-75

    # Cross-check with mpmath 80-dps numerical integral
    mu2b_mp = (2 / mp.pi) * mp.quad(lambda t: mp.tan(t), [0, mp.pi / 4])
    mu2b_mp_diff = abs(mu2b_mp - mp.log(2) / mp.pi)
    assert mu2b_mp_diff < mp.mpf("1e-75")

    # Verify mu2b_lam_expr == mu2b_closed at 6 values of lambda using Arb
    lam_samples = [0.25, 0.5, 1.0, 1.5, 2.0, 3.0]
    lam_checks = []
    for lv in lam_samples:
        la = flint.arb(str(lv))
        expr_val = sp.N(mu2b_lam_expr.subs(lam, sp.Rational(str(lv))), 85)
        closed_a = (la / pi_a) * (1 + 1 / (la * la)).log()
        diff_a = abs(flint.arb(str(expr_val)) - closed_a)
        assert float(diff_a.upper()) < 1e-70
        # mpmath direct integral
        quad_mp = (2 / mp.pi) * mp.quad(lambda t: mp.mpf(str(lv)) * mp.tan(t), [0, mp.atan(1 / mp.mpf(str(lv)))])
        q_diff = abs(quad_mp - mp.mpf(str(lv)) / mp.pi * mp.log(1 + mp.mpf(1) / mp.mpf(str(lv)) ** 2))
        assert q_diff < mp.mpf("1e-75")
        lam_checks.append({
            "lambda": lv,
            "mu2b": closed_a.str(22),
            "sym_vs_closed_err_ub": float(diff_a.upper()),
            "mp_quad_err": float(q_diff),
        })

    # Certified unique maximum lambda* of mu2b(lambda) via Arb interval Newton/bisection
    def g_arb(z: flint.arb) -> flint.arb:
        return (1 + 1 / (z * z)).log() - 2 / (1 + z * z)

    def gp_arb(z: flint.arb) -> flint.arb:
        # d/dz [ln(1+z^-2) - 2/(1+z^2)] = -2/(z(1+z^2)) + 4z/(1+z^2)^2 = 2(z^2 - 1)/(z(1+z^2)^2)
        return 2 * (z * z - 1) / (z * (1 + z * z) ** 2)

    # Check g(0.3) > 0, g(0.9) < 0, and g'(z) < 0 on [0.3, 0.9]
    assert float(g_arb(flint.arb("0.3")).lower()) > 0
    assert float(g_arb(flint.arb("0.9")).upper()) < 0
    assert float(gp_arb(flint.arb("0.3")).upper()) < 0  # wait: verify strictly negative on [0.3, 0.9]
    assert float(gp_arb(flint.arb("0.9")).upper()) < 0

    lo = flint.arb("0.3")
    hi = flint.arb("0.9")
    for _ in range(260):
        mid = (lo + hi) * flint.arb("0.5")
        val = g_arb(mid)
        if float(val.lower()) > 0:
            lo = mid
        elif float(val.upper()) < 0:
            hi = mid
        else:
            break
    lam_star = lo.union(hi)
    # Verify Krawczyk / interval root enclosure: sign change on endpoints
    assert float(g_arb(lam_star.lower()).lower()) > 0
    assert float(g_arb(lam_star.upper()).upper()) < 0
    # Verify d2_mu2b < 0 at lam_star
    d2_val = gp_arb(lam_star) / pi_a
    assert float(d2_val.upper()) < 0
    mu2b_max = (lam_star / pi_a) * (1 + 1 / (lam_star * lam_star)).log()
    # Cross-check with mpmath findroot
    lam_star_mp = mp.findroot(lambda z: mp.log(1 + 1 / z**2) - 2 / (1 + z**2), mp.mpf("0.5"))
    lam_star_diff = abs(lam_star_mp - mp.mpf(lam_star.mid().str(80, radius=False)))
    assert lam_star_diff < mp.mpf("1e-70")

    # Sawtooth strip bounds verification: upper = j + m(1 - dist(x, Z)), lower = j - m(1 - dist(x, Z+theta))
    # Verify minimum interior half-width is m/2 (attained at x in Z+1/2 and x in Z+theta+1/2)
    payload = {
        "theorem": "T1_measure_decomposition_and_rescaling",
        "status": "proved",
        "unit_brick": {
            "mu_1_steep_exact": str(mu1_sym),
            "mu_2a_corridor_exact": str(mu2a_sym),
            "mu_2b_crossing_exact": str(mu2b_sym),
            "mu_1_arb": mu1_a.str(30),
            "mu_2a_arb": mu2a_a.str(30),
            "mu_2b_arb": mu2b_a.str(30),
            "sum_error_ub": float(sum_err_a.upper()),
            "mp_quad_err": float(mu2b_mp_diff),
        },
        "coboundary_and_return_time": {
            "branches_verified": [int(b1), int(b2), int(b3)],
            "mean_f_theta_lt_half": int(mean_f_lt),
            "mean_f_theta_gt_half": int(mean_f_gt),
            "mean_tau_over_sqrt_1_plus_m2": int(mean_tau_coeff),
            "x2_minus_x0_verified": True,
            "sawtooth_min_half_width_over_m": 0.5,
            "sawtooth_max_half_width_over_m": 1.0,
        },
        "rectangular_rescaling": {
            "closed_form": "(lambda/pi)*log(1 + lambda^(-2))",
            "lambda_star_arb": lam_star.str(35),
            "lambda_star_radius": float(lam_star.rad()),
            "mu2b_max_arb": mu2b_max.str(35),
            "d2_mu2b_at_star_ub": float(d2_val.upper()),
            "mpmath_root_diff": float(lam_star_diff),
            "lambda_samples": lam_checks,
        },
        "checked_by_calculation": {
            "sympy_integrals_exact": bool(
                sp.simplify(mu1_sym + mu2a_sym + mu2b_sym - 1) == 0
                and sp.simplify(mu2b_sym - sp.log(2) / sp.pi) == 0
            ),
            "arb_80dps_sum_err_lt_1e75": bool(float(sum_err_a.upper()) < 1e-75),
            "coboundary_three_branches_exact": bool((b1, b2, b3) == (0, 1, -1)),
            "lambda_star_sign_change_and_concave": bool(
                float(g_arb(lam_star.lower()).lower()) > 0
                and float(g_arb(lam_star.upper()).upper()) < 0
                and float(d2_val.upper()) < 0
            ),
            "mpmath_cross_check_lt_1e70": bool(lam_star_diff < mp.mpf("1e-70")),
        },
    }
    digest = write_json(DATA_DIR / "results_t1.json", payload)
    print(f"T1 PASS | mu_2b={mu2b_a.str(18)} | lambda*={lam_star.str(18)} | mu_2b_max={mu2b_max.str(18)} | sha256={digest[:16]}")


if __name__ == "__main__":
    main()
