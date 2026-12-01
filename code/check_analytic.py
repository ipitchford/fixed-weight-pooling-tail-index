# /// script
# requires-python = ">=3.10"
# dependencies = ["mpmath==1.3.0", "numpy==2.3.5", "scipy==1.17.0"]
# ///
"""High-precision diagnostic checks for Sections 4, 5 and 8 of the manuscript.

Coverage: reciprocal curvature samples of Student distribution functions
(for a symmetric link, convexity of 1/G is concavity of the odds-scale link H;
Lemmas 4.1 and 4.5), two-edge Student tail mass ratios (equations (9)-(10),
Proposition 5.1), the global positive-part inequality of the Remark in
Section 4 at the sharp equality case, the three-expert backward matrix and
vertex balance (Theorem 5.3), and the Gaussian and smoothed constructions of
Theorem 8.2. The proofs are analytic;
these computations are checks only. Failures exit nonzero (also under -O).
Printed residuals are reported against fixed tolerances so that the output is
stable across library versions and platforms.
"""

import argparse
import json

import mpmath as mp
import numpy as np
from scipy.special import ndtr, ndtri, roots_hermitenorm, roots_legendre

mp.mp.dps = 70

CHECKS = []


def require(predicate, name):
    """Fail with a nonzero exit code (works under python -O, unlike assert)."""
    if not predicate:
        raise SystemExit(f"FAILED: {name}")
    CHECKS.append(name)


def student_left_tail(t, nu):
    """P(T_nu <= -t) for t >= 0 using the regularised incomplete beta integral."""
    z = nu / (nu + t * t)
    return mp.betainc(nu / 2, mp.mpf("0.5"), 0, z, regularized=True) / 2


def student_cdf(t, nu):
    left = student_left_tail(abs(t), nu)
    return left if t < 0 else 1 - left


def check_reciprocal_curvature():
    # Differentiate the incomplete-beta CDF, independently of the density
    # inequality in the manuscript. At zero the absolute-value representation
    # is ill-conditioned for automatic numerical differentiation.
    points = ["-500", "-25", "-2", "-0.1", "0.1", "2", "25"]
    positive_count = 0
    for nu_text in ["1", "1.0001", "1.5", "3", "10"]:
        nu = mp.mpf(nu_text)
        for value in points:
            x = mp.mpf(value)
            curvature = mp.diff(lambda t: 1 / student_cdf(t, nu), x, 2)
            require(curvature > 0, 'curvature > 0')
            positive_count += 1
    for nu_text in ["0.25", "0.5", "0.99"]:
        nu = mp.mpf(nu_text)
        curvature = mp.diff(lambda t: 1 / student_cdf(t, nu), mp.mpf(-500), 2)
        require(curvature < 0, 'curvature < 0')
    print(f"Reciprocal curvature: {positive_count} positive samples at nu >= 1;"
          " negative far-left curvature for all three nu < 1 samples.")


def asymptotic_ratio(d, e, nu, spacing):
    return ((d + e / spacing) ** (-nu) - 1) / (1 - (d + e * spacing) ** (-nu))


def vertex_weight_ratio(t, d, e, nu, spacing):
    # Use survival probabilities to calculate the differences between reports
    # directly, avoiding cancellation in 1 minus CDF near the boundary.
    here = student_left_tail(t, nu)
    incoming = student_left_tail((d + e / spacing) * t, nu)
    outgoing = student_left_tail((d + e * spacing) * t, nu)
    return (incoming - here) / (here - outgoing)


def check_tail_balance():
    cases = [
        ("0.2", "0.8", "0.5", "250"),
        ("0.4", "0.4", "0.5", "250"),
        ("0.2", "0.8", "1.5", "250"),
    ]
    results = []
    for entries in cases:
        a, b, nu, spacing = map(mp.mpf, entries)
        two_step_limit = asymptotic_ratio(a, b, nu, spacing) * asymptotic_ratio(
            b, a, nu, spacing
        )
        t = spacing**6
        observed = vertex_weight_ratio(t, a, b, nu, spacing) * vertex_weight_ratio(
            spacing * t, b, a, nu, spacing
        )
        relative_error = abs(observed / two_step_limit - 1)
        require(relative_error < mp.mpf("1e-24"), 'relative_error < mp.mpf("1e-24")')
        require(bool(observed < 1) == bool(a**nu + b**nu > 1), 'bool(observed < 1) == bool(a**nu + b**nu > 1)')
        results.append(mp.nstr(observed, 10))
    print("Two-edge Student mass ratios: " + ", ".join(results)
          + " (limit-relative errors below 1e-24).")


def check_prior_contraction():
    # A nonzero transformed prior and asymmetric pairs test all sides of its
    # cutoff. The threshold equality case with nu=1/2 has sqrt(a)+sqrt(b)=1.
    nu = mp.mpf("0.5")
    a, b = mp.mpf("0.09"), mp.mpf("0.49")
    prior_weight = 1 - a - b
    prior_scale = mp.mpf("0.75")
    prior_reciprocal = 1 / student_cdf(prior_scale, nu)
    checks = 0
    for u in [-20, -1, 1, 6]:
        for v in [-3, 0, 0.5, 7]:
            scale = a * u + b * v + prior_weight * prior_scale
            excess = max(0, 1 / student_cdf(scale, nu) - prior_reciprocal)
            first = max(0, 1 / student_cdf(u, nu) - prior_reciprocal)
            second = max(0, 1 / student_cdf(v, nu) - prior_reciprocal)
            bound = a**nu * first + b**nu * second
            if first > 0 or second > 0:
                require(excess < bound, 'excess < bound')
            else:
                require(excess == 0, 'excess == 0')
            checks += 1
    print(f"Positive prior at sharp equality: {checks} excess-inequality samples.")


def check_many_expert_balance():
    # Three equal weights of 0.2 and a prior weight of 0.4. The two-expert
    # sufficient condition fails after every partition into two nonempty
    # groups, while the actual three-expert criterion holds.
    nu, weight, number = 0.65, 0.2, 3
    require((2 * weight)**nu + weight**nu < 1 < number * weight**nu, '(2 * weight)**nu + weight**nu < 1 < number * weight**nu')
    spacing = 10000.
    total = number * weight
    numerator = 1 - (weight * spacing + total - weight)**(-nu)
    denominator = (weight + (total - weight) / spacing)**(-nu) - 1
    backwards = (np.ones((number, number)) - np.eye(number)) * (numerator / denominator)
    radius = max(abs(np.linalg.eigvals(backwards)))
    require(radius > 1, 'radius > 1')
    # Check actual finite-level balance with unequal weights as well.
    coeff = list(map(mp.mpf, ["0.12", "0.22", "0.38"]))
    degree = mp.mpf("0.45")
    t = mp.mpf("1000")
    span = mp.mpf("100")
    ttl = sum(coeff)
    W = list(map(mp.mpf, ["0.21", "0.36", "0.43"]))
    x = student_cdf(t, degree)
    incoming = [student_cdf((a + (ttl - a)/span) * t, degree) for a in coeff]
    outgoing = [student_cdf((a * span + ttl - a) * t, degree) for a in coeff]
    max_residual = mp.mpf(0)
    for i in range(number):
        others = [j for j in range(number) if j != i]
        prev = sum(W[j] * (outgoing[j] - x) for j in others) / (x - incoming[i])
        posterior_mean = (prev * incoming[i] + sum(W[j] * outgoing[j] for j in others)) / (
            prev + sum(W[j] for j in others)
        )
        require(prev > 0, 'prev > 0')
        max_residual = max(max_residual, abs(posterior_mean - x))
    require(max_residual < mp.mpf("1e-60"), 'max_residual < mp.mpf("1e-60")')
    print(f"Three-expert backwards matrix: tail Perron root {radius:.9f};"
          " unequal-weight vertex residual below 1e-60.")


def regression_k(x):
    return ndtr((ndtri(x) + np.sqrt(2)) / np.sqrt(7))


def check_gaussian_construction():
    nodes, weights = roots_hermitenorm(128)
    weights /= np.sqrt(2 * np.pi)
    errors = []
    for correlation in [0.45, 0.5, 0.7, 0.9]:
        mean = np.sqrt(2) * correlation / (1 - correlation)
        variance = (7 * correlation**2 - 1) / (1 - correlation**2)
        for a in [-2., -0.75, 0., 1., 2.]:
            conditional_mean = correlation * a + (1 - correlation) * mean
            conditional_sd = np.sqrt(variance * (1 - correlation**2))
            expected = weights @ ndtr(conditional_mean + conditional_sd * nodes)
            errors.append(abs(expected - regression_k(ndtr(a))))
    require(max(errors) < 2e-12, 'max(errors) < 2e-12')
    fixed_point = ndtr(np.sqrt(2) / (np.sqrt(7) - 1))
    prior = ndtr(1.)
    require(abs(regression_k(fixed_point) - fixed_point) < 1e-14, 'abs(regression_k(fixed_point) - fixed_point) < 1e-14')
    require(abs(regression_k(prior) - prior) > 0.01, 'abs(regression_k(prior) - prior) > 0.01')
    print(f"Gaussian construction: unique interior fixed point {fixed_point:.9f},"
          f" explicit prior {prior:.9f}, quadrature residuals below 2e-12.")


def smoothed_two_state(u, v, radius):
    # Gauss-Legendre quadrature of two C-infinity compactly supported bumps.
    nodes, quadrature = roots_legendre(96)
    bump = np.exp(-1 / (1 - nodes**2)) * quadrature
    bump /= bump.sum()
    left, right = u + radius * nodes, v + radius * nodes
    surplus = bump @ (regression_k(left) - left)
    deficit = bump @ (right - regression_k(right))
    require(surplus > 0 and deficit > 0, 'surplus > 0 and deficit > 0')
    points = np.concatenate([left, right])
    marginal = np.concatenate([deficit * bump, surplus * bump]) / (deficit + surplus)
    mean = marginal @ points
    target = regression_k(points)
    covariance = marginal @ ((points - mean) * (target - mean))
    kernel = 1 + np.outer(target - mean, target - mean) / covariance
    require(kernel.min() > 0, 'kernel.min() > 0')
    joint = kernel * np.outer(marginal, marginal)
    require(bool(np.allclose(joint.sum(axis=1), marginal, atol=1e-14, rtol=1e-13)), "kernel rows integrate to marginal")
    regression = (kernel * marginal) @ points
    error = float(np.max(np.abs(regression - target)))
    require(error < 2e-12, 'error < 2e-12')
    return mean, points, marginal, regression, error


def check_mixture():
    low = smoothed_two_state(.01, .90, .00001)
    high = smoothed_two_state(.50, .99999, .000001)
    prior = .85
    low_weight = (high[0] - prior) / (high[0] - low[0])
    require(0 < low_weight < 1, '0 < low_weight < 1')
    mixed_mean = low_weight * low[0] + (1 - low_weight) * high[0]
    require(abs(mixed_mean - prior) < 1e-13, 'abs(mixed_mean - prior) < 1e-13')
    # Calibration is linear in the joint law even if component means differ.
    for degree in range(5):
        residual = 0.
        for coefficient, data in [(low_weight, low), (1 - low_weight, high)]:
            _, points, marginal, regression, _ = data
            residual += coefficient * (marginal @ (points**degree * (regression - regression_k(points))))
        require(abs(residual) < 2e-12, 'abs(residual) < 2e-12')
    print(f"Smoothed compatible components: means {low[0]:.9f} and {high[0]:.9f},"
          f" mixture prior {mixed_mean:.9f}, regression residuals below 2e-12.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output")
    args = parser.parse_args()
    check_reciprocal_curvature()
    check_tail_balance()
    check_prior_contraction()
    check_many_expert_balance()
    check_gaussian_construction()
    check_mixture()
    print(f"ALL {len(CHECKS)} ANALYTIC CHECKS PASSED")
    if args.output:
        with open(args.output, "w") as fh:
            json.dump({"checks_passed": len(CHECKS)}, fh, indent=1)
