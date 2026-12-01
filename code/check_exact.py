# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Exact rational checks of the examples in Sections 3 and 8 of the manuscript.

Standard library only. Every check raises SystemExit with a nonzero code on
failure (no reliance on assert, so the script also fails under python -O).
Writes results/exact.json next to the code directory when --output is given.
"""
import argparse
import json
from fractions import Fraction as Q

CHECKS = []


def require(predicate, name):
    if not predicate:
        raise SystemExit(f"FAILED: {name}")
    CHECKS.append(name)


# ---------------------------------------------------------------------------
# Example 3.1: G(t) = 1 - (1/2)(1+t)^(-1/2), vertices u_k = 49^k - 1.
def report(k):
    return 1 - Q(1, 2 * 7**k)


def posterior(k):
    return 1 - Q(1, 10 * 7**k)


def example_heavy(levels=120):
    for k in range(levels):
        u, nxt = 49**k - 1, 49**(k + 1) - 1
        # G(u_k) = 1 - 1/(2*7^k) since (1+u_k)^(1/2) = 7^k
        require(1 + Q(u + nxt, 2) == 25 * 49**k, "transformed midpoint is 25*49^k")
        require(report(k) < posterior(k) < report(k + 1), "strict interlacing")
        if k:
            require((2 * posterior(k - 1) + posterior(k)) / 3 == report(k), "vertex calibration")
    require(2 * Q(1, 4) / (1 - Q(1, 2)) == 1, "total probability one")
    require(((1 - posterior(0)) + posterior(0)) / 2 == report(0), "central calibration")
    mean_gap = (report(1) - report(0)) * Q(1, 2) / (1 - Q(1, 14))
    brier = (posterior(0) - (report(1) + report(0)) / 2) ** 2 * Q(1, 2) / (1 - Q(1, 98))
    # check the geometric-series closed forms against explicit partial sums
    partial_gap = sum((report(k + 1) - report(k)) * Q(1, 2**(k + 1)) for k in range(60))
    require(abs(partial_gap - mean_gap) < Q(1, 10**30), "E|X1-X2| partial sums")
    partial_brier = sum((posterior(k) - (report(k) + report(k + 1)) / 2) ** 2 * Q(1, 2**(k + 1))
                        for k in range(60))
    require(abs(partial_brier - brier) < Q(1, 10**30), "Brier partial sums")
    require(mean_gap == Q(3, 13), "E|X1-X2| = 3/13")
    require(brier == Q(169, 9700), "excess Brier loss = 169/9700")
    table = [[str(report(k)), str(report(k + 1)), str(posterior(k)), str(Q(1, 2**(k + 2)))] for k in range(3)]
    return {"table": table, "mean_abs_gap": str(mean_gap), "excess_brier": str(brier), "levels": levels}


# ---------------------------------------------------------------------------
# Example 3.2: x_n = 1 - 2^(-n-1), q_n = x_n + (4/5) Delta_n, p_n = 2^(-n-2).
def x(n):
    return 1 - Q(1, 2**(n + 1)) if n >= 0 else 1 - x(-n)


def q(n):
    if n >= 0:
        return x(n) + Q(4, 5) * (x(n + 1) - x(n))
    return 1 - q(-n - 1)


def p(n):
    return Q(1, 2**(n + 2)) if n >= 0 else p(-n - 1)


def example_bounded(levels=80):
    for n in range(-levels, levels):
        require(x(n) < q(n) < x(n + 1), "bounded example interlacing")
    for n in range(-levels + 1, levels):
        require(p(n - 1) * (x(n) - q(n - 1)) == p(n) * (q(n) - x(n)), "bounded example balance")
    total = 2 * sum(p(n) for n in range(200))
    require(abs(total - 1) < Q(1, 2**150), "bounded example total mass")
    table = [[str(x(n)), str(x(n + 1)), str(q(n)), str(p(n))] for n in range(3)]
    require(table[0] == ["1/2", "3/4", "7/10", "1/4"], "row 0")
    require(table[1] == ["3/4", "7/8", "17/20", "1/8"], "row 1")
    require(table[2] == ["7/8", "15/16", "37/40", "1/16"], "row 2")
    # equal-weight bounded link: g(x_n) = x_n, g(q_n) = midpoint; check monotone prescription
    pts = []
    for n in range(-levels, levels):
        pts += [(x(n), x(n)), (q(n), (x(n) + x(n + 1)) / 2)]
    pts.sort()
    require(all(a[1] < b[1] for a, b in zip(pts, pts[1:])), "bounded link strictly increasing")
    return {"table": table, "levels": levels}


def three_coefficient_link(a, b, levels=60):
    """Proposition 3.3: h(x_n) = R^n - 1, h(q_n) = a h(X1) + b h(X2) (expert 1 owns even vertices)."""
    R = 1 / min(a, b) + 1
    for n in range(levels):
        hx, hy = R**n - 1, R**(n + 1) - 1
        lo_w, hi_w = (a, b) if n % 2 == 0 else (b, a)  # weight of lower / upper endpoint
        hq = lo_w * hx + hi_w * hy
        require(hx < hq < hy, "three-coefficient link interlacing")
    return str(R)


# ---------------------------------------------------------------------------
# Proposition 8.1: Psi(x,y) = x + y - 1/2 + f(x) f(y), X1, X2 iid uniform on [3/8, 5/8].
def fixed_point_example():
    lo, hi = Q(3, 8), Q(5, 8)
    # E (X - 1/2)^2 for uniform on [lo, hi]
    second_moment = ((hi - Q(1, 2)) ** 3 - (lo - Q(1, 2)) ** 3) / (3 * (hi - lo))
    require(second_moment == Q(1, 192), "E (X-1/2)^2 = 1/192")
    f = lambda t: (t - Q(1, 2)) ** 2 - Q(1, 192)
    require(max(abs(f(lo)), abs(f(hi)), abs(f(Q(1, 2)))) <= Q(1, 96), "|f| <= 1/96 on support")
    value = Q(1, 2) + f(Q(1, 2)) ** 2
    require(value == Q(1, 2) + Q(1, 192**2), "Psi(1/2,1/2) = 1/2 + 192^-2")
    require(Q(1, 4) - Q(1, 96**2) > 0 and Q(3, 4) + Q(1, 96**2) < 1, "Psi in (0,1) on support")
    return {"Psi_half_half": str(value)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output")
    args = parser.parse_args()
    out = {
        "example_heavy": example_heavy(),
        "example_bounded": example_bounded(),
        "three_coefficient_R": [three_coefficient_link(Q(1, 5), Q(3, 10)),
                                three_coefficient_link(Q(1, 3), Q(1, 3)),
                                three_coefficient_link(Q(1, 100), Q(97, 100) - Q(1, 100))],
        "fixed_point_example": fixed_point_example(),
    }
    out["checks_passed"] = len(CHECKS)
    print(f"Example 3.1: E|X1-X2| = {out['example_heavy']['mean_abs_gap']}, "
          f"excess Brier loss = {out['example_heavy']['excess_brier']}; 120 levels checked.")
    print("Example 3.2: balance, interlacing, table rows and monotone bounded link checked on 160 edges.")
    print("Proposition 3.3: three-coefficient links interlace for three weight triples.")
    print(f"Proposition 8.1: E f = 0 exactly; Psi(1/2,1/2) = {out['fixed_point_example']['Psi_half_half']}.")
    print(f"ALL {len(CHECKS)} EXACT CHECKS PASSED")
    if args.output:
        with open(args.output, "w") as fh:
            json.dump(out, fh, indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
