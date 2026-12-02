"""Certify the local volume comparisons in the sausage proof."""

import argparse
from functools import lru_cache
from math import comb, factorial

from flint import arb, ctx, fmpq


def require(condition, name, value):
    if not condition:
        raise ArithmeticError(f"{name}: {value}")


def moments(dimension, a_squared, b_squared, endpoint):
    """Moments of (a²+b²t²)^(-D/2) on [0, endpoint]."""
    if endpoint == 0:
        return [arb(0)] * (dimension - 1)

    a, b = a_squared.sqrt(), b_squared.sqrt()
    u = b * endpoint / a
    c = 1 + u**2
    if dimension % 2:
        zero = (u + c.sqrt()).log()
        start = 3
    else:
        zero = u.atan()
        start = 4
    for d in range(start, dimension + 1, 2):
        zero = (u * c ** (-arb(d - 2) / 2) + (d - 3) * zero) / (d - 2)

    power = c ** (-arb(dimension - 2) / 2)
    integrals = [zero, (1 - power) / (dimension - 2)]
    for n in range(2, dimension - 1):
        integrals.append(
            ((n - 1) * integrals[n - 2] - u ** (n - 1) * power)
            / (dimension - n - 1)
        )

    return [
        integral * (a / b) ** (n + 1) / a**dimension
        for n, integral in enumerate(integrals)
    ]


def retained(dimension, m, k, radius, filled):
    """Angular survival, or its integral over the transverse ball."""
    exponent = dimension - k - 2
    a_squared = arb(1 - radius**2)
    b_squared = fmpq(k + 1 - m, k + 3 - m)
    whole = radius**2 >= b_squared
    if not filled and whole:
        return arb(0)
    b_squared = arb(b_squared)
    split = arb(1) if whole else arb(radius) / b_squared.sqrt()

    def integral(endpoint):
        values = moments(dimension, a_squared, b_squared, endpoint)
        return sum((-1)**j * comb(k, j) * values[exponent + j] for j in range(k + 1))

    total = integral(arb(1))
    require(total > 0, "radial normalizer", total)
    after = arb(0) if whole else total - integral(split)
    if not filled:
        return after / total
    beta = sum(
        (-1)**j * comb(k, j) * split ** (exponent + j + 1) / (exponent + j + 1)
        for j in range(k + 1)
    )
    return (beta + after) / total


@lru_cache(maxsize=None)
def radial_sums(d, l, m, cutoff, steps, filled):
    """Cumulative right endpoint lower sums, with one k per interval."""
    dimension = d - l + m
    weight = l - m
    totals = [arb(0)]
    previous = fmpq(0)
    grid = (fmpq(i, steps) for i in range(1, steps))
    for end in (*grid, cutoff):
        end = min(end, cutoff)
        if filled:
            candidates = range(m + 1, min(m + 5, dimension - 1))
        else:
            k = ((1 + end**2) / (1 - end**2) + m).floor() + 1
            candidates = [int(k)] if k + 2 <= dimension else []
        value = arb(0)
        for k in candidates:
            value = value.max(retained(dimension, m, k, end, filled).lower())
        totals.append(totals[-1] + arb((end**weight - previous**weight) / weight) * value)
        if end == cutoff:
            break
        previous = end
    return totals


def radial(d, l, m, cutoff, steps, filled):
    return radial_sums(d, l, m, cutoff, steps, filled)[-1]


def kappa(d):
    if d % 2 == 0:
        return arb.pi() ** (d // 2) / factorial(d // 2)
    return arb(2)**d * arb.pi() ** ((d - 1) // 2) * factorial((d - 1) // 2) / factorial(d)


def primitive(power, d, start, stop, left_height, right_height):
    """Integral of r^power times the d-th power of an affine height."""
    width = stop - start
    terms = [
        left_height ** (d - j) * right_height**j
        for j in range(d + 1)
    ]
    plain = sum(terms) / (d + 1)
    if power == 0:
        return width * plain
    weighted = sum((j + 1) * term for j, term in enumerate(terms)) / ((d + 1) * (d + 2))
    return width * (start * plain + width * weighted)


def p(power, d, angle):
    sine = angle.sin()
    stop = angle.cos() / (1 + sine)
    return primitive(power, d, arb(0), stop, 1 / sine, arb(1))


def g(power, d, angle, zeta):
    sine = angle.sin()
    diameter = (4 - zeta**2).sqrt()
    stop = ((2 - zeta) / (2 + zeta)).sqrt()
    cross = ((diameter - 2 * sine) / (2 + zeta - 2 * sine)).max(arb(0))
    peak = (2 + cross * zeta) / diameter
    return (
        primitive(power, d, arb(0), cross, 2 / diameter, peak)
        + primitive(power, d, cross, stop, peak, arb(1))
    )


def check_g(power, d, angle):
    """Check the g minimum uniformly for every angle up to angle."""
    cap = arb(1) / (power + 1)
    near = arb(1) / 64
    zeta = arb(0).union(near)
    sine = angle.sin()
    diameter = (4 - zeta**2).sqrt()
    mu = (diameter - 2 * sine) / (2 + zeta - 2 * sine)
    require(d * mu ** (power + 2) > power + 2, "small-zeta Bernoulli bound", mu)

    def bisect(left, right, function, depth=0):
        bound = function(left.union(right))
        if bound >= cap:
            return
        require(depth < 26, "g subdivision exhausted", (left, right, bound))
        middle = (left + right) / 2
        bisect(left, middle, function, depth + 1)
        bisect(middle, right, function, depth + 1)

    end = 2 * angle.cos()
    bisect(near, end, lambda z: g(power, d, angle, z))
    # Beyond this end the maximum feasible angle is acos(zeta/2).
    # At that angle the first segment has zero width.
    bisect(
        end,
        arb(2).sqrt(),
        lambda z: primitive(
            power, d, arb(0), ((2 - z) / (2 + z)).sqrt(),
            1 / (1 - (z / 2)**2).sqrt(), arb(1),
        ),
    )


def v(angle):
    chord = 2 * (angle / 2).sin()
    return (arb.pi() - angle) / 2 - chord.acos() + chord * (1 - chord**2).sqrt()


def upsilon(alpha):
    c = alpha.cos()
    return (c**2 / 4 + c * (c**2 / 16 + arb(1) / 2).sqrt()).acos()


def inner_radius(alpha, gamma):
    cosine = (gamma / 2).cos()
    return 2 / (
        1 / cosine**2 + ((1 + alpha.cos() / cosine) / alpha.sin()) ** 2
    ).sqrt()


def angular_terms(alpha, gamma):
    """Angles at the simultaneous extremum beta = gamma/2."""
    off = alpha.cos() * (gamma / 2).cos()
    perimeter = gamma + 2 * off.acos()
    det_root = gamma.sin() * alpha.sin()
    solid_angle = 2 * arb.atan2(det_root, 1 + gamma.cos() + 2 * off)
    return perimeter, solid_angle


def rational_below(value, denominator):
    return fmpq(int((value.lower() * denominator).lower().floor().unique_fmpz()), denominator)


def three_ray_bound(ratio0, ratio2, ratio3, edge, face, interior, perimeter, solid_angle):
    perimeter_coefficient = face * ratio2 / 2 - ratio0 / (4 * arb.pi())
    angle_coefficient = interior * ratio3 - edge / (2 * arb.pi())
    require(perimeter_coefficient > 0 and angle_coefficient > 0,
            "three-ray angle coefficients", (perimeter_coefficient, angle_coefficient))
    return ratio0 / 2 + edge + perimeter * perimeter_coefficient + solid_angle * angle_coefficient


def check_three_rays_34(alpha, phi, steps, stop, ratio0, ratio2, ratio3, r31, r32):
    pi = arb.pi()
    low = upsilon(alpha)
    high = pi - low
    require(2 * (high / 2).cos() > alpha.cos(), "far-face azimuth comparison", high)
    sums = radial_sums(34, 3, 0, stop, steps, True)
    margins = [arb(1), arb(1)]
    intervals = 2048
    for i in range(intervals):
        left = low + (high - low) * i / intervals
        right = low + (high - low) * (i + 1) / intervals
        projective = right.min(pi - left).min(pi / 2)
        edge = r31
        if projective <= phi:
            edge = edge.max(p(0, 33, projective).min(arb(1)))
        cosine = (right / 2).cos()
        for back in (False, True):
            extra = alpha.cos() / cosine if back else arb(0)
            radius = 2 / (1 / cosine**2 + ((1 + extra) / alpha.sin())**2).sqrt()
            cutoff = rational_below(radius, steps)
            interior = sums[min(len(sums) - 1, int(cutoff * steps))]
            if back:
                perimeter = pi + left
                solid_angle = 2 * (alpha.sin() * (left / 2).tan()).atan()
            else:
                perimeter, solid_angle = angular_terms(alpha, left)
            bound = three_ray_bound(
                ratio0, ratio2, ratio3, edge, r32, interior, perimeter, solid_angle,
            )
            require(bound > 2, "three-ray azimuth range", (left, right, back, bound))
            margins[back] = margins[back].min(bound - 2)
    print(f"  three-ray forward={margins[0]}  backward={margins[1]}", flush=True)


def check_dimension(d, steps, baseline=False):
    pi = arb.pi()
    ratio0, ratio2, ratio3 = (kappa(d - i) / kappa(d - 1) for i in (0, 2, 3))
    refined = d == 34 and not baseline
    alpha = arb("1.11" if baseline else "1.0722" if refined else "1.077")
    phi = arb("1.16" if baseline else "1.24")
    check_g(0, d - 1, phi)
    check_g(1, d - 2, alpha)

    require(p(0, d - 1, pi / 3) > 1, "short-edge transverse profile", d)
    planar = p(1, d - 2, pi / 3).min(arb("0.5"))
    require(planar * ratio2 > ratio0 / (2 * pi), "endpoint excess coefficient", d)
    require(pi / 3 > v(pi / 6), "opposite-ray sector comparison", d)
    require(p(1, d - 2, pi / 4) > arb("0.5"), "small angle plane profile", d)
    chord_slope = v(pi / 8) * ratio2 / (pi / 4)
    require(chord_slope > 1 + pi / 8, "small opposite-ray angle", chord_slope)
    near_line_margin = arb(1)
    for i in range(64):
        left = pi / 4 + pi * i / (12 * 64)
        right = pi / 4 + pi * (i + 1) / (12 * 64)
        planar = p(1, d - 2, right).min(arb("0.5"))
        near_line_margin = near_line_margin.min(2 * planar * v(left / 2) * ratio2 - 1)
    require(near_line_margin > 0, "opposite-ray case", near_line_margin)

    # The cut removes only a nonnegative end of the radius integral.
    stop = fmpq(31, 32)
    r21 = radial(d, 2, 1, stop, steps, not baseline)
    r31 = radial(d, 3, 2, stop, steps, not baseline)
    r32 = radial(d, 3, 1, stop, steps, not baseline)
    paired = (2 * p(1, d - 2, alpha)).min(arb("0.5"))
    if baseline:
        require(p(0, d - 1, phi) > 1, "baseline edge profile", d)
        p2_min = (1 + (pi / 3) * paired * ratio2).min(r21 + phi * paired * ratio2)
    else:
        # The strip above phi needs only the radial edge bound. Its bound is
        # affine in the angle, so its endpoints suffice.
        p2_min = (r21 + phi * paired * ratio2 + (pi - 2 * phi) * ratio0 / (2 * pi)).min(
            r21 + (pi / 2) * paired * ratio2
        )
        for i in range(256):
            left = pi / 3 + (phi - pi / 3) * i / 256
            right = pi / 3 + (phi - pi / 3) * (i + 1) / 256 if i < 255 else phi
            edge = p(0, d - 1, right).min(arb(1)).max(r21)
            value = edge + left * paired * ratio2 + (pi - 2 * right) * ratio0 / (2 * pi)
            p2_min = p2_min.min(value)
    require(p2_min > 2, "two-ray case", p2_min)

    print(f"d={d}  near-line={near_line_margin}  two-ray={p2_min-2}", flush=True)
    print(f"  omega(2,1)={r21}  omega(3,2)={r31}  omega(3,1)={r32}", flush=True)
    if refined:
        check_three_rays_34(alpha, phi, steps, stop, ratio0, ratio2, ratio3, r31, r32)
        return

    low = upsilon(alpha)
    high = pi - low
    ranges = [(low, high)] if baseline else [(low, arb("1.22")), (arb("1.22"), high)]
    for left, right in ranges:
        radius = inner_radius(alpha, right).min(arb(1))
        cutoff = min(stop, rational_below(radius, 100000))
        r33 = radial(d, 3, 0, cutoff, steps, not baseline)
        vertex = arb(0) if baseline else ratio0
        perimeter, omega = angular_terms(alpha, left)
        bound = three_ray_bound(vertex, ratio2, ratio3, r31, r32, r33, perimeter, omega)
        require(bound > 2, "three-ray case", (left, right, bound))
        print(f"  three-ray={bound-2}  radius={cutoff}  omega(3,0)={r33}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int)
    parser.add_argument("--baseline", action="store_true")
    parser.add_argument("dimensions", type=int, nargs="*")
    args = parser.parse_args()
    if args.steps is not None and args.steps < 16:
        parser.error("use at least 16 subdivisions")
    dimensions = args.dimensions or ([42] if args.baseline else range(34, 42))
    if any(d < 30 or d > 42 for d in dimensions):
        parser.error("dimensions must be between 30 and 42")
    ctx.prec = 320
    ctx.threads = 1
    for d in dimensions:
        steps = args.steps or (8192 if d == 34 and not args.baseline else 1024)
        check_dimension(d, steps, args.baseline)


if __name__ == "__main__":
    main()
