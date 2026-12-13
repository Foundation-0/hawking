"""Independent controls for doi:10.5281/zenodo.24616012, pp. 2 and 25–26."""

from fractions import Fraction as Q


# Energies in 10^-11 MeV. CODATA 2022 central values and quoted uncertainties
# https://physics.nist.gov/cuu/Constants/Table/allascii.txt
UNIT = 10**11
ELECTRON, ELECTRON_U = 51099895069, 16
PROTON, PROTON_U = 93827208943000, 29000
INV_ALPHA = Q(137035999177, 10**9)

# Displayed central masses in 10^-6 MeV, p. 2, rows 4–60 in order (including
# repeats). The neutrino entries are outside the synthetic test's energy range.
TABLE = (
    510999, 2160000, 4700000, 92900000, 105658376, 139570390, 497611000,
    600000000, 775260000, 775110000, 782660000, 838000000, 891880000,
    895560000, 938272089, 939565422, 957780000, 980000000, 1019460000,
    1115683000, 1230000000, 1232000000, 1273000000, 1314860000, 1318200000,
    1383800000, 1403000000, 1515000000, 1570000000, 1650000000, 1650000000,
    1670000000, 1672450000, 1675000000, 1675000000, 1776930000, 1842000000,
    1854000000, 1860000000, 1930000000, 2006860000, 2018000000, 2090000000,
    2112200000, 2252000000, 2297000000, 2317800000, 2792000000, 3525370000,
    3637800000, 4186000000, 5366930000, 10259800000, 80362000000,
    91187900000, 125130000000, 172600000000,
)


def ceil(x):
    return -((-x.numerator) // x.denominator)


def pi_interval():
    """Machin's identity with consecutive alternating partial sums."""
    def atan(d, n):
        return sum(Q((-1)**j, (2*j + 1) * d**(2*j + 1)) for j in range(n))

    lo = 16 * atan(5, 12) - 4 * atan(239, 7)
    hi = 16 * atan(5, 13) - 4 * atan(239, 6)
    return Q(int(lo * UNIT), UNIT), Q(ceil(hi * UNIT), UNIT)


def fits(target, tolerance, star, powers, limit):
    """Invert the energy window, then test every denominator up to limit.

    y = (a/b) pi^k. Below E* use x = -1-y, above it use x = y. Require
    the entire outward enclosure to fit, including the uncertainty in pi.
    """
    low = ceil(target * (1 - tolerance))
    high = int(target * (1 + tolerance))
    s, t = star
    if high < s:
        left, right = Q(low, s - low), Q(high, t - high)
    elif low > t:
        left, right = Q(t, high - t), Q(s, low - s)
    else:
        raise ArithmeticError("window straddles E*")
    for p, r in powers:
        lower, upper = left / p, right / r
        # ceil(b * lower) is the first admissible numerator.
        n, d = lower.as_integer_ratio()
        u, v = upper.as_integer_ratio()
        for b in range(1, limit + 1):
            a = (n*b + d - 1) // d
            if a > limit:
                break
            if a*v <= b*u:
                return True
    return False


def masses():
    lo, hi = pi_interval()
    powers = []
    for k in range(-2, 3):
        l, h = sorted((lo**k, hi**k))
        powers.append((Q(int(l * UNIT), UNIT), Q(ceil(h * UNIT), UNIT)))
    l2, h2 = powers[-1]
    scale = 120 * ELECTRON * INV_ALPHA
    s, t = int(scale / h2), ceil(scale / l2)
    # Recompute the electron (x = -1 - 4/(675 pi²)) and proton (x = pi²).
    e_lo = int(4 * s / (675*h2 + 4))
    e_hi = ceil(4 * t / (675*l2 + 4))
    p_hi = ceil(t * (1 + 1/l2))
    miss = Q(ELECTRON - e_lo, ELECTRON)

    # Replication of the target grid from Foundation-0/continuum, check I.
    synthetic = [(j**3 + 7) * UNIT // 40 for j in range(1, 191)]
    table = [m * 100000 for m in TABLE]
    paired = [m * (9 if i % 2 else 11) // 10 for i, m in enumerate(table)]

    def hits(values, limit=1000, divisor=1):
        return sum(fits(m, miss/divisor, (s, t), powers, limit) for m in values)

    return {
        "electron_miss_in_u": (ELECTRON - e_hi) // ELECTRON_U,
        "fixed_hits": hits(synthetic, limit=1),
        "paired_hits": hits(paired),
        "proton_miss_in_u": (PROTON - p_hi) // PROTON_U,
        "synthetic_hits": hits(synthetic),
        "synthetic_n": len(synthetic),
        "synthetic_tighter_hits": hits(synthetic, divisor=10),
        "table_hits": hits(table),
        "table_n": len(table),
        "tolerance_numerator": ELECTRON - e_lo,
    }


def transport(gamma):
    """Test p. 25 in rational coordinates, retaining the positive scale via κ²."""
    def address(i):
        n = 1 + i
        return Q(5*n, 7), (-1)**i * gamma[i]/n, Q(n+1, n)

    def arrow(a, b):
        x, phase, energy = a
        y, angle, level = b
        return y-x, angle-phase, (angle-phase) / Q(3, 2), level/energy

    def compose(a, b):
        return a[0]+b[0], a[1]+b[1], a[2]+b[2], a[3]*b[3]

    ids = (0, 0, 0, 1)
    points = [address(i) for i in range(len(gamma))]
    ring = points + points[:3]
    for i in range(len(points)):
        a, b, c, d = ring[i:i+4]
        ab, bc, cd = arrow(a, b), arrow(b, c), arrow(c, d)
        if (arrow(a, a) != ids or compose(ab, arrow(b, a)) != ids
                or compose(ab, bc) != arrow(a, c)
                or compose(compose(ab, bc), cd) != arrow(a, d)
                or compose(ab, compose(bc, cd)) != arrow(a, d)):
            raise ArithmeticError("transport law failed")


def controls():
    result = masses()
    if (result["electron_miss_in_u"] < 647000 or result["proton_miss_in_u"] < 2075000
            or result["synthetic_hits"] != 188 or result["synthetic_tighter_hits"] != 178
            or result["fixed_hits"] or result["paired_hits"] != 56
            or result["table_hits"] != 57):
        raise ArithmeticError("mass comparison failed")

    # Fisher–Yates shuffles with a reproducible Park–Miller stream. The same
    # permutation gives an unrelated increasing sequence via cumulative gaps.
    seen = set()
    state = 1729
    for _ in range(128):
        seq = list(range(1, 13))
        for i in range(11, 0, -1):
            state = state * 16807 % 2147483647
            j = state % (i+1)
            seq[i], seq[j] = seq[j], seq[i]
        if tuple(seq) in seen or seq == sorted(seq):
            raise ArithmeticError("repeated or unchanged shuffle")
        seen.add(tuple(seq))
        transport([Q(n, 17) for n in seq])
        transport([Q(sum(seq[:i]), 17) for i in range(1, 13)])
    result.update(permutations=len(seen), increasing=len(seen),
                  transport_paths=24 * len(seen))
    return result
