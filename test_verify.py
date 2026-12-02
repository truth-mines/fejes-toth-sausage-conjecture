#!/usr/bin/env python3
"""Unit, independent mpmath.iv replay, CLI, and tamper-resistance tests for verify.py."""

from contextlib import redirect_stdout
from fractions import Fraction
import hashlib
import io
from math import comb, factorial, floor
from pathlib import Path
import subprocess
import sys
import unittest

from flint import arb, ctx, fmpq
from mpmath import iv

import verify as verifier

REPO_ROOT = Path(__file__).resolve().parent
VERIFY_SCRIPT = REPO_ROOT / "verify.py"
SHA256SUMS_PATH = REPO_ROOT / "SHA256SUMS"
EXPECTED_VERIFY_SHA256 = (
    "c5c2ddc7178848f4f4397c738351ebc2e9a46072a62a8a0653421a6ae43781a8"
)


def iv_frac(value):
    value = Fraction(value)
    return iv.mpf(value.numerator) / iv.mpf(value.denominator)


def iv_atan(x):
    return iv.atan2(x, iv.mpf(1))


def iv_acos(x):
    return iv.atan2(iv.sqrt(iv.mpf(1) - x * x), x)


def iv_kappa(d):
    if d % 2 == 0:
        return (iv.pi ** (d // 2)) / factorial(d // 2)
    return (
        (iv.mpf(2) ** d)
        * (iv.pi ** ((d - 1) // 2))
        * factorial((d - 1) // 2)
        / factorial(d)
    )


def iv_primitive_closed(power, d, start, stop, left_height, right_height):
    """Independent closed-form antiderivative of r^power * h(r)^d without binomial sums."""
    width = stop - start
    if width.a == 0 and width.b == 0:
        return iv.mpf(0)
    dh = right_height - left_height
    if dh.a == 0 and dh.b == 0:
        if power == 0:
            return width * (left_height ** d)
        return (stop * stop - start * start) / 2 * (left_height ** d)
    if dh.a <= 0 <= dh.b:
        raise ValueError(f"Ambiguous slope interval straddling zero: {dh}")
    slope = dh / width
    h1_d1 = right_height ** (d + 1)
    h0_d1 = left_height ** (d + 1)
    i0 = (h1_d1 - h0_d1) / ((d + 1) * slope)
    if power == 0:
        return i0
    h1_d2 = right_height ** (d + 2)
    h0_d2 = left_height ** (d + 2)
    i1 = (h1_d2 - h0_d2) / ((d + 2) * slope * slope) - left_height * i0 / slope
    return start * i0 + i1


def iv_primitive(power, d, start, stop, left_height, right_height):
    """Polynomial form of integral of r^power * h(r)^d, safe when h0 and h1 overlap."""
    width = stop - start
    terms = [
        (left_height ** (d - j)) * (right_height ** j)
        for j in range(d + 1)
    ]
    plain = sum(terms, iv.mpf(0)) / (d + 1)
    if power == 0:
        return width * plain
    weighted = sum((j + 1) * term for j, term in enumerate(terms)) / ((d + 1) * (d + 2))
    return width * (start * plain + width * weighted)


def iv_p(power, d, angle):
    s = iv.sin(angle)
    stop = iv.cos(angle) / (iv.mpf(1) + s)
    return iv_primitive_closed(power, d, iv.mpf(0), stop, iv.mpf(1) / s, iv.mpf(1))


def iv_g(power, d, angle, zeta):
    s = iv.sin(angle)
    diam = iv.sqrt(iv.mpf(4) - zeta * zeta)
    stop = iv.sqrt((iv.mpf(2) - zeta) / (iv.mpf(2) + zeta))
    raw_cross = (diam - 2 * s) / (iv.mpf(2) + zeta - 2 * s)
    cross = iv.mpf([max(iv.mpf(0).a, raw_cross.a), max(iv.mpf(0).b, raw_cross.b)])
    peak = (iv.mpf(2) + cross * zeta) / diam
    return (
        iv_primitive(power, d, iv.mpf(0), cross, iv.mpf(2) / diam, peak)
        + iv_primitive(power, d, cross, stop, peak, iv.mpf(1))
    )


def iv_check_g(power, d, angle):
    """Independent mpmath.iv proof that g_j(theta, zeta) >= 1/(j+1) for all feasible zeta."""
    cap = iv.mpf(1) / (power + 1)
    near = iv.mpf(1) / 64
    zeta_small = iv.mpf([0, near.b])
    s = iv.sin(angle)
    diam = iv.sqrt(iv.mpf(4) - zeta_small * zeta_small)
    mu = (diam - 2 * s) / (iv.mpf(2) + zeta_small - 2 * s)
    assert (d * (mu ** (power + 2))).a > power + 2

    def bisect(lo, hi, fn, depth=0):
        box = iv.mpf([lo.a, hi.b])
        val = fn(box)
        if val.a >= cap.b:
            return
        if depth >= 26:
            raise ArithmeticError(f"mpmath.iv check_g exhausted: {(lo, hi, val)}")
        mid = (lo + hi) / 2
        bisect(lo, mid, fn, depth + 1)
        bisect(mid, hi, fn, depth + 1)

    end = 2 * iv.cos(angle)
    bisect(near, end, lambda z: iv_g(power, d, angle, z))
    bisect(
        end,
        iv.sqrt(iv.mpf(2)),
        lambda z: iv_primitive(
            power,
            d,
            iv.mpf(0),
            iv.sqrt((iv.mpf(2) - z) / (iv.mpf(2) + z)),
            iv.mpf(1) / iv.sqrt(iv.mpf(1) - (z / 2) ** 2),
            iv.mpf(1),
        ),
    )


def iv_v(angle):
    chord = 2 * iv.sin(angle / 2)
    return (iv.pi - angle) / 2 - iv_acos(chord) + chord * iv.sqrt(iv.mpf(1) - chord * chord)


def iv_upsilon(alpha):
    c = iv.cos(alpha)
    return iv_acos(c * c / 4 + c * iv.sqrt(c * c / 16 + iv.mpf(1) / 2))


def iv_inner_radius(alpha, gamma):
    cosine = iv.cos(gamma / 2)
    return iv.mpf(2) / iv.sqrt(
        iv.mpf(1) / (cosine * cosine)
        + ((iv.mpf(1) + iv.cos(alpha) / cosine) / iv.sin(alpha)) ** 2
    )


def iv_angular_terms(alpha, gamma):
    off = iv.cos(alpha) * iv.cos(gamma / 2)
    perimeter = gamma + 2 * iv_acos(off)
    det_root = iv.sin(gamma) * iv.sin(alpha)
    solid_angle = 2 * iv.atan2(det_root, iv.mpf(1) + iv.cos(gamma) + 2 * off)
    return perimeter, solid_angle


def iv_moments(dimension, a2, b2, endpoint):
    if endpoint == 0:
        return [iv.mpf(0)] * (dimension - 1)
    a, b = iv.sqrt(a2), iv.sqrt(b2)
    u = b * endpoint / a
    c = iv.mpf(1) + u * u
    if dimension % 2:
        zero = iv.log(u + iv.sqrt(c))
        start = 3
    else:
        zero = iv_atan(u)
        start = 4
    for d in range(start, dimension + 1, 2):
        zero = (u * (c ** (-iv.mpf(d - 2) / 2)) + (d - 3) * zero) / (d - 2)
    power = c ** (-iv.mpf(dimension - 2) / 2)
    integrals = [zero, (iv.mpf(1) - power) / (dimension - 2)]
    for n in range(2, dimension - 1):
        integrals.append(
            ((n - 1) * integrals[n - 2] - (u ** (n - 1)) * power)
            / (dimension - n - 1)
        )
    ratio = a / b
    a_pow = a ** dimension
    return [val * (ratio ** (n + 1)) / a_pow for n, val in enumerate(integrals)]


def iv_retained(dimension, m, k, radius, filled):
    exp = dimension - k - 2
    r2 = radius * radius
    a2 = iv_frac(Fraction(1) - r2)
    b2_f = Fraction(k + 1 - m, k + 3 - m)
    whole = r2 >= b2_f
    if not filled and whole:
        return iv.mpf(0)
    b2 = iv_frac(b2_f)
    split = iv.mpf(1) if whole else iv_frac(radius) / iv.sqrt(b2)

    def integral(ep):
        vals = iv_moments(dimension, a2, b2, ep)
        return sum((-1) ** j * comb(k, j) * vals[exp + j] for j in range(k + 1))

    total = integral(iv.mpf(1))
    assert total.a > 0
    after = iv.mpf(0) if whole else total - integral(split)
    if not filled:
        return after / total
    beta = sum(
        (-1) ** j * comb(k, j) * (split ** (exp + j + 1)) / (exp + j + 1)
        for j in range(k + 1)
    )
    return (beta + after) / total


def iv_radial(d, l, m, cutoff, steps, filled):
    dimension = d - l + m
    weight = l - m
    total = iv.mpf(0)
    previous = Fraction(0)
    for i in range(1, steps + 1):
        end = min(Fraction(i, steps), cutoff)
        if filled:
            candidates = range(m + 1, min(m + 5, dimension - 1))
        else:
            num = 1 + end * end
            den = 1 - end * end
            k = (num // den) + m + 1
            candidates = [k] if k + 2 <= dimension else []
        best = iv.mpf(0)
        for k in candidates:
            val = iv_retained(dimension, m, k, end, filled)
            if val.a > best.a:
                best = iv.mpf(val.a)
        total += iv_frac((end ** weight - previous ** weight) / weight) * best
        if end == cutoff:
            break
        previous = end
    return total


def direct_retained_iv(dimension, m, k, radius, filled, panels=128):
    """Independent monotone-envelope Riemann integration of equation (1), without recurrences."""
    exp = dimension - k - 2
    r2 = radius * radius
    a2 = iv_frac(Fraction(1) - r2)
    b2_f = Fraction(k + 1 - m, k + 3 - m)
    b2 = iv_frac(b2_f)
    whole = r2 >= b2_f
    if not filled and whole:
        return iv.mpf(0)
    split = iv.mpf(1) if whole else iv_frac(radius) / iv.sqrt(b2)
    peak = iv.mpf(exp) / iv.mpf(exp + k)

    def w_eval(t):
        return (t ** exp) * ((iv.mpf(1) - t) ** k)

    def w_range(t0, t1):
        w0, w1 = w_eval(t0), w_eval(t1)
        lo = min(w0.a, w1.a)
        hi = max(w0.b, w1.b)
        if t0.a <= peak.b and peak.a <= t1.b:
            wp = w_eval(peak)
            hi = max(hi, wp.b)
        return iv.mpf([lo, hi])

    def z_range(t0, t1):
        z0 = (a2 + b2 * (t0 * t0)) ** (iv.mpf(dimension) / 2)
        z1 = (a2 + b2 * (t1 * t1)) ** (iv.mpf(dimension) / 2)
        return iv.mpf([z0.a, z1.b])

    def integrate_seg(lo, hi, n, mode):
        acc = iv.mpf(0)
        h = (hi - lo) / n
        for i in range(n):
            t0 = lo + h * i
            t1 = lo + h * (i + 1)
            wr = w_range(t0, t1)
            if mode == "W":
                acc += h * wr
            elif mode == "W_over_Z":
                acc += h * (wr / z_range(t0, t1))
            elif mode == "W_excess":
                diff = iv.mpf(1) / z_range(t0, t1) - iv.mpf(1)
                excess = iv.mpf([max(iv.mpf(0).a, diff.a), diff.b])
                acc += h * (wr * excess)
        return acc

    if filled:
        beta = integrate_seg(iv.mpf(0), split, panels, "W")
        excess = integrate_seg(iv.mpf(0), split, panels, "W_excess")
        after = (
            iv.mpf(0)
            if whole
            else integrate_seg(split, iv.mpf(1), panels, "W_over_Z")
        )
        return iv.mpf(1) / (iv.mpf(1) + excess / (beta + after))
    before = integrate_seg(iv.mpf(0), split, panels, "W_over_Z")
    after = integrate_seg(split, iv.mpf(1), panels, "W_over_Z")
    return iv.mpf(1) / (iv.mpf(1) + before / after)


def _mpf_tuple_to_arb(mpf_tuple):
    sign, man, exp, _ = mpf_tuple
    if not isinstance(exp, int):
        raise ValueError(f"Non-finite mpmath interval endpoint: {mpf_tuple}")
    if man == 0:
        return arb(0)
    signed = -man if sign else man
    if exp >= 0:
        return arb(signed << exp)
    return arb(signed) / arb(1 << (-exp))


def assert_arb_agrees_with_iv(test_case, arb_val, iv_val, tol="1e-25"):
    """Assert Arb ball and mpmath.iv interval overlap and agree within tolerance."""
    i_lo = _mpf_tuple_to_arb(iv_val._mpi_[0])
    i_hi = _mpf_tuple_to_arb(iv_val._mpi_[1])
    a_lo = arb_val.lower()
    a_hi = arb_val.upper()
    test_case.assertTrue(a_lo <= i_hi, f"Arb lower {a_lo} > iv upper {i_hi}")
    test_case.assertTrue(i_lo <= a_hi, f"iv lower {i_lo} > Arb upper {a_hi}")
    iv_mid = (i_lo + i_hi) / 2
    test_case.assertTrue(
        (arb_val.mid() - iv_mid).abs_upper() < arb(tol),
        f"Midpoint discrepancy: arb={arb_val.mid()}, iv={iv_mid}",
    )


class TestSausageVerifier(unittest.TestCase):
    def setUp(self):
        ctx.prec = 320
        ctx.threads = 1
        iv.dps = 45

    def test_verify_script_matches_sha256sums(self):
        digest = hashlib.sha256(VERIFY_SCRIPT.read_bytes()).hexdigest()
        self.assertEqual(digest, EXPECTED_VERIFY_SHA256)
        lines = [
            line.strip()
            for line in SHA256SUMS_PATH.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
        self.assertIn(f"{EXPECTED_VERIFY_SHA256}  verify.py", lines)

    def test_kappa_identities_and_mpmath_agreement(self):
        pi = arb.pi()
        self.assertTrue((verifier.kappa(1) - arb(2)).abs_upper() < arb("1e-80"))
        self.assertTrue((verifier.kappa(2) - pi).abs_upper() < arb("1e-80"))
        self.assertTrue((verifier.kappa(3) - 4 * pi / 3).abs_upper() < arb("1e-80"))
        self.assertTrue((verifier.kappa(4) - pi**2 / 2).abs_upper() < arb("1e-80"))
        for d in range(3, 43):
            ratio = verifier.kappa(d) / verifier.kappa(d - 2)
            expected = 2 * pi / d
            self.assertTrue((ratio - expected).abs_upper() < arb("1e-80"))
            assert_arb_agrees_with_iv(self, verifier.kappa(d), iv_kappa(d))

    def test_primitive_matches_independent_closed_form_antiderivative(self):
        cases = [
            (0, 33, Fraction(0), Fraction(1, 3), Fraction(12, 10), Fraction(1)),
            (1, 32, Fraction(0), Fraction(2, 5), Fraction(15, 10), Fraction(1)),
            (0, 41, Fraction(1, 7), Fraction(4, 7), Fraction(11, 10), Fraction(14, 10)),
            (1, 40, Fraction(1, 4), Fraction(3, 4), Fraction(5, 4), Fraction(5, 4)),
        ]
        for power, d, start, stop, h0, h1 in cases:
            arb_val = verifier.primitive(
                power,
                d,
                arb(fmpq(start.numerator, start.denominator)),
                arb(fmpq(stop.numerator, stop.denominator)),
                arb(fmpq(h0.numerator, h0.denominator)),
                arb(fmpq(h1.numerator, h1.denominator)),
            )
            iv_val = iv_primitive_closed(
                power, d, iv_frac(start), iv_frac(stop), iv_frac(h0), iv_frac(h1)
            )
            assert_arb_agrees_with_iv(self, arb_val, iv_val, tol="1e-25")

    def test_moments_zero_and_recurrence_identity(self):
        zeros = verifier.moments(34, arb("0.75"), arb("0.5"), arb(0))
        self.assertEqual(len(zeros), 33)
        self.assertTrue(all(val == 0 for val in zeros))

        a2 = arb(fmpq(3, 4))
        b2 = arb(fmpq(2, 3))
        ep = arb(fmpq(4, 5))
        for dim in (33, 34):
            m_d = verifier.moments(dim, a2, b2, ep)
            m_dm2 = verifier.moments(dim - 2, a2, b2, ep)
            for n in range(dim - 3):
                lhs = a2 * m_d[n] + b2 * m_d[n + 2]
                self.assertTrue((lhs - m_dm2[n]).abs_upper() < arb("1e-70"))

    def test_retained_matches_direct_mpmath_quadrature_and_monotonicity(self):
        cases = [
            (33, 1, 3, Fraction(1, 2), True),
            (32, 2, 4, Fraction(3, 4), True),
            (31, 0, 2, Fraction(7, 8), True),
            (31, 0, 1, Fraction(4, 5), True),
            (40, 1, 5, Fraction(3, 5), False),
            (39, 0, 4, Fraction(2, 3), False),
        ]
        for dim, m, k, rad, filled in cases:
            arb_val = verifier.retained(
                dim, m, k, fmpq(rad.numerator, rad.denominator), filled
            )
            direct_val = direct_retained_iv(dim, m, k, rad, filled, panels=128)
            rec_val = iv_retained(dim, m, k, rad, filled)
            self.assertLessEqual(float(direct_val.a), float(arb_val.lower()))
            self.assertLessEqual(float(arb_val.upper()), float(direct_val.b))
            assert_arb_agrees_with_iv(self, arb_val, rec_val, tol="1e-25")

        # Monotonicity in r and strict dominance of filled over unit-sphere bound.
        r_small = verifier.retained(33, 1, 3, fmpq(1, 2), True)
        r_large = verifier.retained(33, 1, 3, fmpq(3, 4), True)
        r_sphere = verifier.retained(33, 1, 3, fmpq(1, 2), False)
        self.assertTrue(r_small > r_large)
        self.assertTrue(r_small > r_sphere)
        self.assertEqual(verifier.retained(31, 0, 1, fmpq(4, 5), False), 0)

    def test_geometric_helpers_match_mpmath_iv(self):
        angle = Fraction(11, 10)
        gamma = Fraction(13, 10)
        zeta = Fraction(1, 2)
        assert_arb_agrees_with_iv(
            self,
            verifier.p(0, 33, arb(fmpq(angle.numerator, angle.denominator))),
            iv_p(0, 33, iv_frac(angle)),
            tol="1e-25",
        )
        assert_arb_agrees_with_iv(
            self,
            verifier.g(
                1,
                32,
                arb(fmpq(angle.numerator, angle.denominator)),
                arb(fmpq(zeta.numerator, zeta.denominator)),
            ),
            iv_g(1, 32, iv_frac(angle), iv_frac(zeta)),
            tol="1e-25",
        )
        assert_arb_agrees_with_iv(
            self,
            verifier.v(arb(fmpq(1, 2))),
            iv_v(iv_frac(Fraction(1, 2))),
            tol="1e-25",
        )
        assert_arb_agrees_with_iv(
            self,
            verifier.upsilon(arb(fmpq(angle.numerator, angle.denominator))),
            iv_upsilon(iv_frac(angle)),
            tol="1e-25",
        )
        assert_arb_agrees_with_iv(
            self,
            verifier.inner_radius(
                arb(fmpq(angle.numerator, angle.denominator)),
                arb(fmpq(gamma.numerator, gamma.denominator)),
            ),
            iv_inner_radius(iv_frac(angle), iv_frac(gamma)),
            tol="1e-25",
        )
        per_a, sol_a = verifier.angular_terms(
            arb(fmpq(angle.numerator, angle.denominator)),
            arb(fmpq(gamma.numerator, gamma.denominator)),
        )
        per_i, sol_i = iv_angular_terms(iv_frac(angle), iv_frac(gamma))
        assert_arb_agrees_with_iv(self, per_a, per_i, tol="1e-25")
        assert_arb_agrees_with_iv(self, sol_a, sol_i, tol="1e-25")

        q = verifier.rational_below(arb.pi(), 10000)
        self.assertEqual(q, fmpq(31415, 10000))
        self.assertTrue(arb(q) < arb.pi())

    def test_independent_mpmath_iv_profile_and_near_line_all_dimensions(self):
        """Independently certify check_g and all near-line/endpoint checks in mpmath.iv for d=34..42."""
        for d in range(34, 43):
            baseline = d == 42
            ratio0 = iv_kappa(d) / iv_kappa(d - 1)
            ratio2 = iv_kappa(d - 2) / iv_kappa(d - 1)
            alpha = iv_frac(
                Fraction(111, 100)
                if baseline
                else Fraction(10722, 10000)
                if d == 34
                else Fraction(1077, 1000)
            )
            phi = iv_frac(Fraction(116, 100) if baseline else Fraction(124, 100))
            iv_check_g(0, d - 1, phi)
            iv_check_g(1, d - 2, alpha)
            self.assertGreater(iv_p(0, d - 1, iv.pi / 3).a, 1)
            planar_pi3 = iv_p(1, d - 2, iv.pi / 3)
            planar_cap = iv.mpf([min(planar_pi3.a, iv.mpf("0.5").a), min(planar_pi3.b, iv.mpf("0.5").b)])
            self.assertGreater((planar_cap * ratio2 - ratio0 / (2 * iv.pi)).a, 0)
            self.assertGreater((iv.pi / 3 - iv_v(iv.pi / 6)).a, 0)
            self.assertGreater(iv_p(1, d - 2, iv.pi / 4).a, iv.mpf("0.5").b)
            slope = iv_v(iv.pi / 8) * ratio2 / (iv.pi / 4)
            self.assertGreater((slope - (iv.mpf(1) + iv.pi / 8)).a, 0)
            for i in range(64):
                left = iv.pi / 4 + iv.pi * i / (12 * 64)
                right = iv.pi / 4 + iv.pi * (i + 1) / (12 * 64)
                p_right = iv_p(1, d - 2, right)
                p_min = iv.mpf([min(p_right.a, iv.mpf("0.5").a), min(p_right.b, iv.mpf("0.5").b)])
                margin = 2 * p_min * iv_v(left / 2) * ratio2 - 1
                self.assertGreater(margin.a, 0)

    def test_independent_mpmath_iv_full_baseline_42_replay(self):
        """Independently certify Betke-Henk d=42 baseline end to end using only mpmath.iv."""
        d = 42
        steps = 256
        stop = Fraction(31, 32)
        ratio0 = iv_kappa(d) / iv_kappa(d - 1)
        ratio2 = iv_kappa(d - 2) / iv_kappa(d - 1)
        ratio3 = iv_kappa(d - 3) / iv_kappa(d - 1)
        alpha = iv_frac(Fraction(111, 100))
        phi = iv_frac(Fraction(116, 100))

        r21 = iv_radial(d, 2, 1, stop, steps, filled=False)
        r31 = iv_radial(d, 3, 2, stop, steps, filled=False)
        r32 = iv_radial(d, 3, 1, stop, steps, filled=False)
        p_alpha = 2 * iv_p(1, d - 2, alpha)
        paired = iv.mpf([min(p_alpha.a, iv.mpf("0.5").a), min(p_alpha.b, iv.mpf("0.5").b)])
        self.assertGreater(iv_p(0, d - 1, phi).a, 1)
        self.assertGreater((1 + (iv.pi / 3) * paired * ratio2).a, 2)
        self.assertGreater((r21 + phi * paired * ratio2).a, 2)

        low = iv_upsilon(alpha)
        high = iv.pi - low
        rad = iv_inner_radius(alpha, high)
        cutoff = min(stop, Fraction(floor(float(rad.a) * 100000), 100000))
        self.assertLess(iv_frac(cutoff).b, rad.a)
        r33 = iv_radial(d, 3, 0, cutoff, steps, filled=False)
        per, sol = iv_angular_terms(alpha, low)
        c_per = r32 * ratio2 / 2
        c_sol = r33 * ratio3 - r31 / (2 * iv.pi)
        self.assertGreater(c_per.a, 0)
        self.assertGreater(c_sol.a, 0)
        bound = r31 + per * c_per + sol * c_sol
        self.assertGreater(bound.a, 2)

    def test_independent_mpmath_iv_full_new_theorem_d36_replay(self):
        """Independently certify the full new theorem in d=36 using only mpmath.iv."""
        d = 36
        steps = 256
        stop = Fraction(31, 32)
        ratio0 = iv_kappa(d) / iv_kappa(d - 1)
        ratio2 = iv_kappa(d - 2) / iv_kappa(d - 1)
        ratio3 = iv_kappa(d - 3) / iv_kappa(d - 1)
        alpha = iv_frac(Fraction(1077, 1000))
        phi = iv_frac(Fraction(124, 100))

        r21 = iv_radial(d, 2, 1, stop, steps, filled=True)
        r31 = iv_radial(d, 3, 2, stop, steps, filled=True)
        r32 = iv_radial(d, 3, 1, stop, steps, filled=True)
        p_alpha = 2 * iv_p(1, d - 2, alpha)
        paired = iv.mpf([min(p_alpha.a, iv.mpf("0.5").a), min(p_alpha.b, iv.mpf("0.5").b)])

        self.assertGreater((r21 + phi * paired * ratio2 + (iv.pi - 2 * phi) * ratio0 / (2 * iv.pi)).a, 2)
        self.assertGreater((r21 + (iv.pi / 2) * paired * ratio2).a, 2)
        for i in range(256):
            left = iv.pi / 3 + (phi - iv.pi / 3) * i / 256
            right = iv.pi / 3 + (phi - iv.pi / 3) * (i + 1) / 256 if i < 255 else phi
            p_edge = iv_p(0, d - 1, right)
            edge_cap = iv.mpf([min(p_edge.a, iv.mpf(1).a), min(p_edge.b, iv.mpf(1).b)])
            edge = iv.mpf([max(edge_cap.a, r21.a), max(edge_cap.b, r21.b)])
            val = edge + left * paired * ratio2 + (iv.pi - 2 * right) * ratio0 / (2 * iv.pi)
            self.assertGreater(val.a, 2)

        low = iv_upsilon(alpha)
        high = iv.pi - low
        split = iv_frac(Fraction(122, 100))
        for left, right in ((low, split), (split, high)):
            rad = iv_inner_radius(alpha, right)
            cutoff = min(stop, Fraction(floor(float(rad.a) * 100000), 100000))
            self.assertLess(iv_frac(cutoff).b, rad.a)
            r33 = iv_radial(d, 3, 0, cutoff, steps, filled=True)
            per, sol = iv_angular_terms(alpha, left)
            c_per = r32 * ratio2 / 2 - ratio0 / (4 * iv.pi)
            c_sol = r33 * ratio3 - r31 / (2 * iv.pi)
            self.assertGreater(c_per.a, 0)
            self.assertGreater(c_sol.a, 0)
            bound = ratio0 / 2 + r31 + per * c_per + sol * c_sol
            self.assertGreater(bound.a, 2)

    def test_independent_mpmath_iv_d34_critical_cross_checks(self):
        """Cross-check d=34 azimuth condition and tightest critical three-ray interval in mpmath.iv."""
        alpha = iv_frac(Fraction(10722, 10000))
        low = iv_upsilon(alpha)
        high = iv.pi - low
        # Verify far-face azimuth inequality 2*cos(high/2) > cos(alpha) independently.
        self.assertGreater((2 * iv.cos(high / 2) - iv.cos(alpha)).a, 0)
        # Cross-check d=34 radial integrand terms at representative radii in mpmath.iv.
        for l, m, r_num, r_den in (
            (2, 1, 1, 2),
            (3, 2, 3, 4),
            (3, 1, 7, 8),
            (3, 0, 15, 16),
        ):
            dim = 34 - l + m
            rad = Fraction(r_num, r_den)
            for k in range(m + 1, min(m + 5, dim - 1)):
                arb_val = verifier.retained(dim, m, k, fmpq(r_num, r_den), True)
                iv_val = iv_retained(dim, m, k, rad, True)
                assert_arb_agrees_with_iv(self, arb_val, iv_val, tol="1e-25")

    def test_tamper_resistance_and_boundary_negative_controls(self):
        # 1. Undecided Arb ball straddling zero must fail require().
        undecided = arb(0, "1e-50")
        with self.assertRaisesRegex(ArithmeticError, "undecided ball"):
            verifier.require(undecided > 0, "undecided ball", undecided)

        # 2. First open dimension d=33 must be rejected.
        with self.assertRaisesRegex(ArithmeticError, "two-ray case"):
            verifier.check_dimension(33, 256, baseline=False)

        # 3. Dimension 41 must be rejected by the Betke-Henk baseline.
        with self.assertRaisesRegex(ArithmeticError, "two-ray case"):
            verifier.check_dimension(41, 256, baseline=True)

        # 4. Coarse radial grid in d=35 must fail cleanly rather than overestimating.
        verifier.radial_sums.cache_clear()
        with redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(ArithmeticError, "three-ray case"):
                verifier.check_dimension(35, 128, baseline=False)

        # 5. Excessively large angle limits must fail both branches of check_g.
        with self.assertRaisesRegex(ArithmeticError, "small-zeta Bernoulli bound"):
            verifier.check_g(0, 33, arb("1.5"))
        with self.assertRaisesRegex(ArithmeticError, "g subdivision exhausted"):
            verifier.check_g(1, 32, arb("1.35"))

        # 6. Nonpositive angular coefficients must fail three_ray_bound.
        with self.assertRaisesRegex(ArithmeticError, "three-ray angle coefficients"):
            verifier.three_ray_bound(
                arb(2), arb(1), arb(1), arb(1), arb(0), arb(1), arb(1), arb(1)
            )
        with self.assertRaisesRegex(ArithmeticError, "three-ray angle coefficients"):
            verifier.three_ray_bound(
                arb(0), arb(1), arb(1), arb(10), arb(1), arb(0), arb(1), arb(1)
            )

    def test_cli_positive_and_negative_controls(self):
        # Positive control: Betke-Henk d=42 baseline.
        ok_base = subprocess.run(
            [sys.executable, "-I", str(VERIFY_SCRIPT), "--baseline", "42"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(ok_base.returncode, 0, msg=ok_base.stderr)
        self.assertIn("d=42", ok_base.stdout)
        self.assertIn("near-line=[0.448848", ok_base.stdout)
        self.assertIn("two-ray=[0.002002", ok_base.stdout)
        self.assertIn("three-ray=[0.018433", ok_base.stdout)

        # Positive control: fast certification of d=41.
        ok_41 = subprocess.run(
            [sys.executable, "-I", str(VERIFY_SCRIPT), "--steps", "256", "41"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(ok_41.returncode, 0, msg=ok_41.stderr)
        self.assertIn("d=41", ok_41.stdout)

        # Negative controls: out-of-range CLI arguments and uncertified dimensions.
        for bad_args in (["--steps", "8", "41"], ["29"], ["43"], ["--steps", "128", "33"]):
            with self.subTest(args=bad_args):
                res = subprocess.run(
                    [sys.executable, "-I", str(VERIFY_SCRIPT), *bad_args],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertNotEqual(res.returncode, 0)


if __name__ == "__main__":
    unittest.main()
