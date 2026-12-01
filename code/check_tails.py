# /// script
# requires-python = ">=3.10"
# dependencies = ["mpmath==1.3.0"]
# ///
"""High-precision checks of the tail results (Sections 1, 4, 5, 6, 7, 8).

Coverage:
  * Weatherson's posterior surface is not monotone (Section 1).
  * Student tail curvature rho < 1 + 1/nu and rho -> 1 + 1/nu (Lemma 4.5).
  * Kaniadakis odds-scale link: H'' sign threshold and t H'' <= (kappa-1) H'
    (Lemma 4.6), tail S(u) (2 kappa u)^(1/kappa) -> 1 (Section 5).
  * The one-tail cutoff inequality (T-M)_+ < sum_i a_i^(1/kappa) (T_i-M)_+ on
    {T > M} at the sharp equality case, for Student and Kaniadakis links
    (Theorem 4.3, case (b)).
  * Kaniadakis two-edge mass ratios against the limit (9)-(10).
  * Critical prior weights (4) and the critical index log 2 / log 3.
  * The constant of Theorem 7.2 on a grid for three smooth links.
  * The diagonal fixed point of Proposition 8.1.
The proofs are analytic; these computations are checks only. Failures exit
nonzero (also under python -O). Printed values are rounded to fixed digits.
"""
import argparse
import json
import random

import mpmath as mp

mp.mp.dps = 60
CHECKS = []
OUT = {}


def require(predicate, name):
    if not predicate:
        raise SystemExit(f"FAILED: {name}")
    CHECKS.append(name)


# ----------------------------------------------------------------- Student
def student_upper(u, nu):
    """S(u) = P(T_nu > u) for u >= 0."""
    z = nu / (nu + u * u)
    return mp.betainc(nu / 2, mp.mpf("0.5"), 0, z, regularized=True) / 2


def student_density(u, nu):
    c = mp.gamma((nu + 1) / 2) / (mp.sqrt(nu * mp.pi) * mp.gamma(nu / 2))
    return c * (1 + u * u / nu) ** (-(nu + 1) / 2)


def student_cdf(u, nu):
    return 1 - student_upper(u, nu) if u >= 0 else student_upper(-u, nu)


def student_rho(u, nu):
    return student_upper(u, nu) / student_density(u, nu) * (nu + 1) * u / (nu + u * u)


def check_student_rho():
    res = {}
    grid = [mp.mpf(10) ** (k / mp.mpf(4)) for k in range(-12, 25)]  # 1e-3 .. 1e6
    for nu_text in ["0.25", "0.5", "0.8", "1", "1.5", "3"]:
        nu = mp.mpf(nu_text)
        bound = 1 + 1 / nu
        rhos = [student_rho(u, nu) for u in grid]
        require(all(r < bound for r in rhos), f"Student rho < 1+1/nu at nu={nu_text}")
        far = student_rho(mp.mpf(10) ** 8, nu)
        require(abs(far / bound - 1) < mp.mpf("1e-6"), f"Student rho -> 1+1/nu at nu={nu_text}")
        if nu < 1:
            first = next(u for u, r in zip(grid, rhos) if r >= 2)
            later = [r for u, r in zip(grid, rhos) if u >= first]
            require(all(r >= 2 for r in later), f"rho stays >= 2 beyond u0 at nu={nu_text}")
            res[nu_text] = {"u0_on_grid": mp.nstr(first, 4), "rho_far": mp.nstr(far, 8)}
        else:
            require(max(rhos) < 2, f"rho < 2 everywhere on grid at nu={nu_text}")
            res[nu_text] = {"max_rho_on_grid": mp.nstr(max(rhos), 6), "rho_far": mp.nstr(far, 8)}
    OUT["student_rho"] = res
    print("Student tail curvature: rho < 1+1/nu on the grid and rho(1e8) within 1e-6 of 1+1/nu"
          " for nu in {0.25, 0.5, 0.8, 1, 1.5, 3}.")


# ------------------------------------------------------------- Kaniadakis
def lnk(t, k):
    return (t ** k - t ** (-k)) / (2 * k)


def lnk_inv(u, k):
    return (k * u + mp.sqrt(1 + (k * u) ** 2)) ** (1 / k)


def kan_upper(u, k):
    """S(u) = 1 - G(u) for G the inverse of the Kaniadakis link."""
    return 1 / (1 + lnk_inv(u, k))


def check_kaniadakis():
    res = {}
    for k_text in ["0.5", "1", "1.5", "2", "3"]:
        k = mp.mpf(k_text)
        d1 = lambda t: (t ** (k - 1) + t ** (-k - 1)) / 2
        d2 = lambda t: ((k - 1) * t ** (k - 2) - (k + 1) * t ** (-k - 2)) / 2
        grid = [mp.mpf(10) ** (j / mp.mpf(4)) for j in range(-16, 25)]
        if k <= 1:
            require(all(d2(t) < 0 for t in grid), f"H'' < 0 for kappa={k_text}")
        else:
            tk = ((k + 1) / (k - 1)) ** (1 / (2 * k))
            require(all((d2(t) >= 0) == (t >= tk) for t in grid), f"H'' sign threshold kappa={k_text}")
            require(all(t * d2(t) <= (k - 1) * d1(t) for t in grid), f"t H'' <= (k-1) H' kappa={k_text}")
            res[k_text] = {"t_kappa": mp.nstr(tk, 8)}
        # symbolic derivative check by numerical differentiation at two points
        for t in [mp.mpf("0.7"), mp.mpf("5")]:
            require(abs(mp.diff(lambda s: lnk(s, k), t, 2) - d2(t)) < mp.mpf("1e-30"), "H'' formula")
        u = mp.mpf(10) ** 40
        ratio = kan_upper(u, k) * (2 * k * u) ** (1 / k)
        require(abs(ratio - 1) < mp.mpf("1e-6"), f"Kaniadakis tail index 1/kappa at kappa={k_text}")
    OUT["kaniadakis"] = res
    print("Kaniadakis odds link: H'' < 0 for kappa <= 1; sign threshold t_kappa and t H'' <= (kappa-1) H'"
          " for kappa in {1.5, 2, 3}; tail S(u)(2 kappa u)^(1/kappa) -> 1.")


def two_step(upper, R, a, b, nu, y):
    """Observed two-edge mass ratio on an upward path with vertices y, R y, R^2 y."""
    def vertex_ratio(t, d, e):
        here = upper(t)
        incoming = upper((d + e / R) * t)
        outgoing = upper((d + e * R) * t)
        return (incoming - here) / (here - outgoing)
    return vertex_ratio(y, a, b) * vertex_ratio(R * y, b, a)


def limit_two_step(R, a, b, nu):
    Q = lambda d, e: ((d + e / R) ** (-nu) - 1) / (1 - (d + e * R) ** (-nu))
    return Q(a, b) * Q(b, a)


def check_kaniadakis_mass_ratios():
    res = []
    R = mp.mpf(200)
    for a_t, b_t, k_t in [("0.3", "0.7", "0.7"), ("0.3", "0.7", "2"), ("0.25", "0.25", "2"), ("0.3", "0.3", "1.2")]:
        a, b, k = mp.mpf(a_t), mp.mpf(b_t), mp.mpf(k_t)
        nu = 1 / k
        observed = two_step(lambda u: kan_upper(u, k), R, a, b, nu, R ** 8)
        limit = limit_two_step(R, a, b, nu)
        require(abs(observed / limit - 1) < mp.mpf("1e-6"), "Kaniadakis two-step ratio matches limit")
        asymptote = (a ** (-nu) - 1) * (b ** (-nu) - 1)
        require((asymptote < 1) == (a ** nu + b ** nu > 1), "R -> infinity limit criterion")
        require((limit < 1) == (a ** nu + b ** nu > 1), "two-step ratio below one iff criterion")
        res.append({"a": a_t, "b": b_t, "kappa": k_t, "two_step": mp.nstr(observed, 8),
                    "criterion": mp.nstr(a ** nu + b ** nu, 8)})
    OUT["kaniadakis_mass_ratios"] = res
    print("Kaniadakis two-edge mass ratios at R=200 agree with the limit (9) to 1e-6, and lie below one"
          " exactly when a^nu + b^nu > 1.")


# -------------------------------------------------------- one-tail cutoff
def check_cutoff(seed=20261124):
    """Theorem 4.3(b): on {T > M}, T - M < sum a_i^(1/kappa) (T_i - M)_+ at the sharp equality case."""
    rng = random.Random(seed)
    cases = []
    # Kaniadakis kappa = 2: weights 0.09, 0.49 have sqrt sum exactly 1; prior weight 0.42.
    k = mp.mpf(2)
    a = [mp.mpf("0.09"), mp.mpf("0.49")]
    beta = 1 - sum(a)
    cases.append(("kaniadakis", lambda t: lnk(t, k), lambda u: lnk_inv(u, k), k, a, beta))
    # Student nu = 1/2 (kappa = 2) with the same weights; odds-scale link via G = F_nu.
    nu = mp.mpf("0.5")
    def H_student(t):
        p = t / (1 + t)
        return mp.findroot(lambda u: student_cdf(u, nu) - p, mp.mpf(1))
    def Hinv_student(u):
        G = student_cdf(u, nu)
        return G / (1 - G)
    cases.append(("student", H_student, Hinv_student, 1 / nu, a, beta))
    summary = {}
    for name, H, Hinv, kap, w, b in cases:
        u_weights = [x ** (1 / kap) for x in w]
        require(abs(sum(u_weights) - 1) < mp.mpf("1e-40"), "sharp equality case")
        prior_odds = mp.mpf("1.5")
        if name == "kaniadakis":
            t0 = ((kap + 1) / (kap - 1)) ** (1 / (2 * kap))
        else:
            u0 = mp.mpf(OUT["student_rho"]["0.5"]["u0_on_grid"])  # rho >= 2 beyond u0 for nu = 1/2
            t0 = Hinv(u0)
        M = max(t0, prior_odds) * 2
        n_strict = 0
        for _ in range(400):
            scores = [mp.mpf(rng.uniform(-3, 9)) * mp.mpf(10) ** rng.randint(0, 3) for _ in w]
            T_i = [Hinv(s) for s in scores]
            V = sum(x * s for x, s in zip(w, scores)) + b * H(prior_odds)
            T = Hinv(V)
            rhs = sum(ui * max(Ti - M, 0) for ui, Ti in zip(u_weights, T_i))
            if T > M:
                require(T - M < rhs, f"cutoff inequality strict ({name})")
                n_strict += 1
            else:
                require(rhs >= 0, "trivial side")
        summary[name] = {"M": mp.nstr(M, 6), "samples": 400, "samples_with_T_above_M": n_strict}
        require(n_strict >= 50, f"enough samples above the cutoff ({name})")
    OUT["cutoff"] = summary
    print("One-tail cutoff inequality: strict on every sample with T > M at the sharp equality case"
          f" (Kaniadakis kappa=2: {summary['kaniadakis']['samples_with_T_above_M']} samples;"
          f" Student nu=1/2: {summary['student']['samples_with_T_above_M']} samples).")


# ---------------------------------------------------------------- numbers
def check_numbers():
    half = mp.mpf("0.5")
    bc = {m: 1 - mp.mpf(m) ** (1 - 1 / half) for m in (2, 4, 8)}
    require(abs(bc[2] - half) < mp.mpf("1e-50") and abs(bc[4] - mp.mpf("0.75")) < mp.mpf("1e-50"),
            "beta_crit = 1/2 and 3/4 at nu = 1/2")
    nu_c = mp.log(2) / mp.log(3)
    require(abs(2 * (mp.mpf(1) / 3) ** nu_c - 1) < mp.mpf("1e-50"), "critical index log2/log3")
    # equal allocation is most permissive: check a few unequal splits at nu = 1/2, m = 2
    for s in ["0.1", "0.3", "0.45"]:
        x = mp.mpf(s)
        require((x) ** half + (1 - x) ** half < 2 * half ** half, "equal split maximises sum a^nu")
    # Weatherson surface: d/dx M at x = Phi(-1), y small
    Phi = lambda z: mp.ncdf(z)
    phi = lambda z: mp.npdf(z)
    lim = 1 - 3 * Phi(-1) / phi(1)
    require(lim < 0, "Weatherson limit negative")
    h = lambda x: mp.e ** (mp.mpf(3) / 2 * mp.erfinv(2 * x - 1) ** 2 * 2)  # Phi^-1(x) = sqrt2 erfinv(2x-1)
    Mfun = lambda x, y: (h(x) * x + h(y) * y) / (h(x) + h(y))
    x0 = Phi(-1)
    slopes = [mp.diff(lambda x: Mfun(x, mp.mpf(10) ** (-e)), x0) for e in (3, 6, 10)]
    require(all(sl < 0 for sl in slopes), "Weatherson surface decreasing in x")
    # fixed point of the diagonal in Proposition 8.1
    f = lambda t: (t - half) ** 2 - mp.mpf(1) / 192
    fp = mp.findroot(lambda t: t - half + f(t) ** 2, half)
    require(abs(fp - mp.mpf("0.49997287")) < mp.mpf("1e-8"), "diagonal fixed point of Prop 8.1")
    # Theorem 8.2 numbers
    r = Phi(mp.sqrt(2) / (mp.sqrt(7) - 1))
    k = lambda u: Phi((mp.sqrt(2) * mp.erfinv(2 * u - 1) + mp.sqrt(2)) / mp.sqrt(7))
    require(abs(k(r) - r) < mp.mpf("1e-40"), "r is a fixed point of k")
    OUT["numbers"] = {
        "beta_crit_nu_half": {str(m): mp.nstr(v, 10) for m, v in bc.items()},
        "critical_index_log2_over_log3": mp.nstr(nu_c, 10),
        "critical_kappa_log3_over_log2": mp.nstr(1 / nu_c, 10),
        "weatherson_limit": mp.nstr(lim, 6),
        "Phi_minus_1": mp.nstr(Phi(-1), 6), "phi_1_over_3": mp.nstr(phi(1) / 3, 6),
        "prop81_diagonal_fixed_point": mp.nstr(fp, 8),
        "thm82_fixed_point_r": mp.nstr(r, 9), "thm82_gaussian_prior": mp.nstr(Phi(1), 9),
    }
    print(f"Numbers: beta_crit(nu=1/2) = 1/2, 3/4, 7/8 for m = 2, 4, 8; critical index log2/log3 = "
          f"{mp.nstr(nu_c, 6)}; Weatherson limit {mp.nstr(lim, 4)}; Prop 8.1 fixed point {mp.nstr(fp, 8)};"
          f" r = {mp.nstr(r, 9)}.")


# ---------------------------------------------------- Theorem 7.2 constant
def check_approx_constant():
    """Pointwise inequality chi(x)(s-x) - chi(s)/g'(s) (g(s)-g(x)) >= c d^2 with c = (1-1/e) e^(-1-V)."""
    mp.mp.dps = 30
    links = {
        "sin": (lambda x: x + mp.mpf("0.04") * mp.sin(25 * x), (mp.mpf("0.2"), mp.mpf("0.8"))),
        "logit": (lambda x: mp.log(x / (1 - x)), (mp.mpf("0.1"), mp.mpf("0.9"))),
        "cubic": (lambda x: x + 2 * (x - mp.mpf("0.5")) ** 3, (mp.mpf("0.0"), mp.mpf("1.0"))),
    }
    res = {}
    for name, (g, (lo, hi)) in links.items():
        n = 241
        xs = [lo + (hi - lo) * i / (n - 1) for i in range(n)]
        gp = [mp.diff(g, x) for x in xs]
        lg = [mp.log(v) for v in gp]
        var = [mp.mpf(0)]
        for i in range(1, n):
            var.append(var[-1] + abs(lg[i] - lg[i - 1]))
        V = var[-1]
        c = (1 - mp.e ** -1) * mp.e ** (-1 - V)
        chi = [mp.e ** (-(x - lo) - v) for x, v in zip(xs, var)]
        worst = mp.inf
        for i in range(0, n, 4):
            for j in range(0, n, 4):
                if i == j:
                    continue
                x, s = xs[i], xs[j]
                lhs = chi[i] * (s - x) - chi[j] / gp[j] * (g(s) - g(x))
                worst = min(worst, lhs / (c * (x - s) ** 2))
        # grid variation slightly underestimates V; allow a small margin
        require(worst > mp.mpf("0.999"), f"Theorem 7.2 pointwise constant ({name})")
        res[name] = {"variation": mp.nstr(V, 6), "min_ratio_to_bound": mp.nstr(worst, 6)}
    OUT["approx_constant"] = res
    mp.mp.dps = 60
    print("Theorem 7.2: pointwise inequality holds with c = (1-1/e)e^(-1-V) on 61x61 grids for three links"
          " (minimum ratio to the bound at least 0.999).")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output")
    args = parser.parse_args()
    check_student_rho()
    check_kaniadakis()
    check_kaniadakis_mass_ratios()
    check_cutoff()
    check_numbers()
    check_approx_constant()
    OUT["checks_passed"] = len(CHECKS)
    print(f"ALL {len(CHECKS)} TAIL CHECKS PASSED")
    if args.output:
        with open(args.output, "w") as fh:
            json.dump(OUT, fh, indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
