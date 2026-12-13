"""Recompute the canonical certificate. The horizon experiment alone uses floats."""

from fractions import Fraction as Q
from itertools import product
from math import lcm
from pathlib import Path
import json
import sys

# Isolated mode omits the script directory. Use only the adjacent study modules.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from controls import controls
from geometry import design_valid, geometry, molien_valid


def require(condition, message):
    if not condition:
        raise ValueError(message)


HALF = Q(1, 2)
BULK = Q(53 * 64, 45 * 16)


def propagate(edge):
    diamond = edge + 1
    return edge, diamond, diamond / (diamond + HALF), diamond - 1 + HALF


def sen_valid(row):
    edge, diamond, ratio, mass = row
    return (2 * edge == BULK - 1 and diamond == edge + 1
            and ratio * (2 * diamond + 1) == 2 * diamond
            and mass == diamond - HALF and 2 * mass == BULK)


def anomaly():
    # Sen (1.2) in spin order, per field. The fermion is Dirac.
    local = [Q(n, 90) for n in (2, 7, -26, Q(-233, 2), 424)]
    good = propagate((BULK - 1) / 2)
    bad = propagate(BULK / 2 - 1)
    require(local[-1] == BULK == Q(212, 45) and sen_valid(good), "heat kernel")
    require(good == (Q(167, 90), Q(257, 90), Q(257, 302), Q(106, 45)), "ensemble")
    require(bad == (Q(122, 90), Q(212, 90), Q(212, 257), Q(167, 90)), "transcription")
    require(all(bad[i] - good[i] == -HALF for i in (0, 1, 3)), "half shift")
    require(bad[2] - good[2] == Q(-2025, 77614), "nonlinear shift")
    return dict(bulk=str(BULK), chain=list(map(str, good)),
                spin_log_area=[str(c / 2) for c in local], transcription=list(map(str, bad)))


def bareiss(matrix):
    """Fraction-free determinant on a symmetric matrix with positive pivots."""
    a = [list(row) for row in matrix]
    prev = 1
    for k in range(len(a) - 1):
        pivot = a[k][k]
        require(pivot > 0, "non-positive pivot")
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                a[i][j], rem = divmod(a[i][j] * pivot - a[i][k] * a[k][j], prev)
                require(rem == 0, "inexact Bareiss step")
        prev = pivot
    return a[-1][-1]


LINKS = ((1, -1, 0), (0, 2, -2))
MATTER = (1, 0, 1)
AXES = range(3)
GRAM = tuple(tuple(sum(r[i] * r[j] for r in LINKS) + (i == j) * MATTER[i]
                   for j in AXES) for i in AXES)


def minors_valid(minors):
    return len(minors) == 3 and all(
        m > 0 and m == bareiss([row[:k] for row in GRAM[:k]])
        for k, m in enumerate(minors, 1))


def energy(v):
    direct = sum(GRAM[i][j] * v[i] * v[j] for i in AXES for j in AXES)
    x, y, z = v
    # Eq. (4.15) at H=diag(2,1/2). The tangent is V, and
    # half the trace of (H⁻¹V)² supplies the two shear terms.
    a, b = x - y, y - z
    v11, v12, v22 = 2*a, 2*b, Q(-a, 2)
    p, r, u, w = Q(v11, 2), Q(v12, 2), 2*v12, 2*v22
    require(p + w == 0 and (p*p + 2*r*u + w*w)/2 == a*a + 4*b*b, "metric")
    factors = [a*a, 4*b*b, x*x, z*z]
    total = 0
    for term in factors:
        before = Q(1, 1 + total)
        total += term
        require(0 < Q(1, 1 + total) <= before, "area attenuation")
    require(total == direct and (total > 0 or not any(v)), "quadratic form")
    return total


def horizon(a, b):
    # Keep the operations separate. A correctly rounded subtraction of two
    # exact inputs alone cannot reverse their order.
    s = 2**52
    x, y = Q(s + a, s), Q(s + b, s)
    exact = x*x + y*y - 2*x*y
    u, v = float(x), float(y)
    observed = (u*u + v*v) - 2*(u*v)
    require(Q(u) == x and Q(v) == y and exact == (x - y)**2, "input rounding")
    return exact, Q(observed)


def horizon_valid(a, b, claimed):
    exact, observed = horizon(a, b)
    return observed < 0 < exact and claimed == exact


def focusing():
    minors = [2, 9, 13]
    require(minors_valid(minors), "Sylvester")
    for v in product(range(-3, 4), repeat=3):
        energy(v)
    xi = energy((1, 0, 1))
    require(1 - xi < 0, "first-order sign")
    # For n>=2, (1+xi*n^2)^-1 <= (1/(n-1)-1/n)/xi.
    for n in range(2, 257):
        require(Q(1, 1 + energy((n, 0, n))) <= (Q(1, n-1) - Q(1, n)) / xi, "UV tail")
    a, b = 47453120, 47453146
    exact, observed = horizon(a, b)
    require(horizon_valid(a, b, Q(676, 2**104)) and observed == Q(-2, 2**52), "horizon")
    return dict(attenuation=str(Q(1, 1 + xi)), binary64=str(observed),
                exact=str(exact), linear=1-xi, minors=minors)


def markov_valid(vacuum, survivors, moment, d):
    """All weights share one denominator. Survivors include the vacuum."""
    return (d > 0 and survivors >= vacuum > 0
            and vacuum * (vacuum * d + moment) >= vacuum * d * survivors)


def fock():
    cases = equal = 0
    for b in range(2, 11):
        d = lcm(*range(1, b + 1))
        # Cutoffs immediately before and at the first two non-vacuum levels.
        diagonal = [int(all(n % j == 0 for j in range(1, b+1))) for n in range(2*d+1)]
        for m in (d-1, d, 2*d-1, 2*d):
            require(sum(diagonal[:m+1]) == 1 + m // d, "cutoff rank")
            require(max(diagonal[1:m+1]) == int(m >= d), "projector norm")
        support = (0, 1, d, d+1, 2*d)
        for w0, *tail in product(range(1, 5), *([range(4)] * 4)):
            weights = (w0, *tail)
            moment = sum(n*w for n, w in zip(support, weights))
            survived = sum(diagonal[n]*w for n, w in zip(support, weights))
            require(markov_valid(w0, survived, moment, d), "Markov")
            f = Q(w0, survived)
            bound = Q(w0*d, w0*d + moment)
            require(f >= bound, "fidelity")
            cases += 1
            equal += f == bound
    q, mu, d = Q(2, 5), Q(18, 5), 6
    require(q == q / (q + mu/d), "saturation")
    return dict(cases=cases, equal=equal, saturation=str(q))


def adversarial():
    """Feed plausible false claims to the same predicates as the positive cases."""
    counts = {}

    def reject(kind, accepted):
        require(not accepted, f"false accept in {kind}")
        counts[kind] = counts.get(kind, 0) + 1

    reject("chain", sen_valid(propagate(BULK / 2 - 1)))
    for i in range(4):
        for delta in (-2, -1, 1, 2):
            row = list(propagate((BULK - 1)/2))
            row[i] += Q(delta, 90)
            reject("chain", sen_valid(row))
    for order, *degrees in ((10, 2, 10, 10), (28, 4, 14, 16), (24, 6, 8, 12),
                            (48, 8, 12, 18), (120, 12, 20, 30)):
        # Preserve the degree sum to test the residue independently.
        d1, d2, d3 = degrees
        reject("molien", molien_valid(order, d1 + 1, d2, d3 + 1))
        for i, delta in product(range(3), (-1, 1)):
            poisoned = degrees.copy()
            poisoned[i] += delta
            reject("molien", molien_valid(order, *poisoned))
    for group, degree in (("2T", 6), ("2O", 8), ("2I", 12)):
        reject("design", design_valid(group, degree))
    for d in (2, 6, 12, 60, 420, 840, 2520, 27720):
        # At saturation, either reduce the moment or inflate the surviving weight.
        reject("fock", markov_valid(2, 5, 3*d - 1, d))
        reject("fock", markov_valid(2, 6, 3*d, d))
    for i, delta in product(range(3), (-1, 0, 2)):
        minors = [2, 9, 13]
        minors[i] *= delta
        reject("minors", minors_valid(minors))
    for a in range(47453120, 47453134, 2):
        b = 47453146
        exact, observed = horizon(a, b)
        require(exact > 0 > observed, "cancellation control")
        reject("horizon", horizon_valid(a, b, observed))
    return counts


if __name__ == "__main__":
    result = dict(anomaly=anomaly(), controls=controls(), focusing=focusing(), fock=fock(),
                  geometry=geometry(), rejected=adversarial())
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))
