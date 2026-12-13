"""Unit quaternions, left quotients, and spherical designs on S³."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import prod


def _check(ok, witness):
    if not ok:
        raise ValueError(witness)


def _hamilton(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)


def _frame():
    """Clear R in brackets and curl. Work in the orientation (i,j,k)."""
    basis = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    axes = basis[1:]
    # The identity is trilinear, so these checks give (h x) e = h (x e)
    # for arbitrary quaternions. Right deck transformations need inversion.
    for h, x, e in product(basis, repeat=3):
        _check(_hamilton(_hamilton(h, x), e) == _hamilton(h, _hamilton(x, e)),
               "left equivariance")
    # Polarise <x e, x f> = |x|² <e, f> in x. This also gives tangency
    # by setting f=1. Conjugation on the unit sphere exchanges the actions.
    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    def conjugate(x):
        return (x[0], -x[1], -x[2], -x[3])

    for h, x in product(basis, repeat=2):
        _check(conjugate(_hamilton(h, x)) == _hamilton(conjugate(x), conjugate(h)),
               "inversion")
        for e, f in product(basis, repeat=2):
            gram = (dot(_hamilton(h, e), _hamilton(x, f))
                    + dot(_hamilton(x, e), _hamilton(h, f)))
            _check(gram == 2*dot(h, x)*dot(e, f), "round metric")
        # The differential of inversion takes g e to -e g⁻¹. With
        # x = g⁻¹ this is the right-equivariant transported frame.
        for e in axes:
            neg = tuple(-component for component in e)
            _check(_hamilton(neg, _hamilton(x, h)) == _hamilton(_hamilton(neg, x), h),
                   "transported right equivariance")
    i, j, _ = axes
    _check(_hamilton(i, j) != _hamilton(j, i), "right action obstruction")

    def bracket(a, b, k):
        return (_hamilton(axes[a], axes[b])[k+1]
                - _hamilton(axes[b], axes[a])[k+1])

    for a in range(3):
        _check(sum(bracket(a, b, b) for b in range(3)) == 0, "divergence")
        for b in range(3):
            gram = dot(axes[a], axes[b])
            # (*d X_a^flat)(X_b), via dθ(Y,Z) = −θ([Y,Z]).
            curl = -bracket((b+1) % 3, (b+2) % 3, a)
            _check(gram == int(a == b) and curl == -2*gram, "Beltrami")

    # Coefficients of cos τ, sin τ in the X₁, X₂ plane (τ = 2ct/R).
    # With R and c cleared, Maxwell requires E' = −cB and (cB)' = E.
    electric = (i, j)
    magnetic = (tuple(-x for x in j), i)

    def derivative(pair):
        return pair[1], tuple(-x for x in pair[0])

    _check(derivative(magnetic) == electric, "Faraday")
    _check(derivative(electric) == tuple(tuple(-x for x in v) for v in magnetic),
           "Ampère")
    for a, b in product(range(2), repeat=2):
        _check(dot(electric[a], electric[b]) == dot(magnetic[a], magnetic[b])
               and dot(electric[a], magnetic[b]) + dot(electric[b], magnetic[a]) == 0,
               "null field")


def molien_valid(order, d1, d2, d3):
    """Check the SU(2) degree relation and the double pole after cancellation."""
    return (all(type(n) is int and n > 0 for n in (order, d1, d2, d3))
            and d3 + 2 == d1 + d2 and 2*order == d1*d2)


def _weights(n, dihedral, degrees):
    """Check Klein's series independently on the cyclic and dicyclic rows."""
    d1, d2, d3 = degrees
    coeff = Counter()
    for k in range(d1 + d2 + 1):
        # C_n acts on z^j w^(k-j) by the weight 2j-k. For the binary
        # dihedral extension (n=2m), the other coset has trace zero and
        # contributes 1/(1+q²). Both series clear to degree ≤ d1+d2.
        count = sum((2*j-k) % n == 0 for j in range(k+1))
        if dihedral:
            trace = 0 if k % 2 else (-1)**(k//2)
            count = Fraction(count + trace, 2)
        coeff[k] = count
        numerator = count - coeff[k-d1] - coeff[k-d2] + coeff[k-d1-d2]
        _check(numerator == int(k in (0, d3)), (n, dihedral, k))


def _triangle(p, q):
    # α^p = β^q = γ² = αβγ. Eliminating γ = α+β in the abelianisation
    # leaves rows (p−2,−2), (−2,q−2). Their index is |H₁|.
    return abs((p-2)*(q-2) - 4)


# Coordinates are integer pairs (a,b) for (a + b√d)/4. The octahedral
# extension uses d=2. The tetrahedral and icosahedral cases use d=5.
@cache
def _vertices(group):
    d = 2 if group == "2O" else 5
    zero = (0, 0)
    half = (2, 0)
    points = set()

    def orbit(seed, even=False):
        for perm in permutations(range(4)):
            inversions = sum(x > y for i, x in enumerate(perm) for y in perm[i+1:])
            if even and inversions % 2:
                continue
            for signs in product((-1, 1), repeat=4):
                points.add(tuple((s*seed[i][0], s*seed[i][1])
                                 for s, i in zip(signs, perm)))

    orbit(((4, 0), zero, zero, zero))
    orbit((half,)*4)
    if group == "2O":
        orbit(((0, 2), (0, 2), zero, zero))
    elif group == "2I":
        orbit((zero, half, (-1, 1), (1, 1)), even=True)
    _check(len(points) == {"2T": 24, "2O": 48, "2I": 120}[group], group)
    _check(((-4, 0), zero, zero, zero) in points, "central involution")
    for v in points:
        _check(sum(a*a + d*b*b for a, b in v) == 16 and
               sum(a*b for a, b in v) == 0, "unit norm")
        # Each monomial with any odd exponent cancels under one reflection.
        for j, (a, b) in enumerate(v):
            _check(v[:j] + ((-a, -b),) + v[j+1:] in points, "reflection")
    return d, frozenset(points)


def _closure(group):
    d, points = _vertices(group)
    scaled = {tuple((4*a, 4*b) for a, b in v) for v in points}
    components = [tuple(zip(*v)) for v in points]
    for (a, b), (c, e) in product(components, repeat=2):
        terms = zip(_hamilton(a, c), _hamilton(b, e),
                    _hamilton(a, e), _hamilton(b, c))
        _check(tuple((x+d*y, z+w) for x, y, z, w in terms) in scaled, group)


def _trace_average(group, degrees):
    """Prove the rational identity by more samples than its degree bound."""
    d, points = _vertices(group)
    traces = Counter(v[0] for v in points)
    d1, d2, d3 = degrees
    # Multiply by all distinct quadratics 1-tr(g)t+t² and the two Klein
    # factors. The difference has degree ≤ 2 #traces + d1 + d2.
    bound = 2*len(traces) + d1 + d2
    for j in range(2, bound + 3):
        t = Fraction(1, j)
        expected = (1 + t**d3) / ((1 - t**d1)*(1 - t**d2))
        real = radical = 0
        for (a, b), count in traces.items():
            # tr(g) = 2 Re(g). Rationalise the inverse quadratic at 1/j.
            x, y = 2*(j*j+1) - a*j, -b*j
            scale = Fraction(2*j*j*count, x*x - d*y*y)
            real += scale*x
            radical -= scale*y
        _check(radical == 0 and real == len(points)*expected, (group, j))


@cache
def _moment(group, powers):
    d, points = _vertices(group)
    real = radical = 0
    for v in points:
        a, b = 1, 0
        for (x, y), k in zip(v, powers):
            for _ in range(k):
                a, b = a*x + d*b*y, a*y + b*x
        real += a
        radical += b
    _check(radical == 0, (group, powers, radical))
    return Fraction(real, len(points) * 4**sum(powers))


def design_valid(group, degree):
    """Check all even mixed moments. Reflections in _vertices handle odds."""
    _vertices(group)
    if type(degree) is not int or degree < 0:
        return False
    for k in range(degree//2 + 1):
        for a in range(k+1):
            for b in range(k-a+1):
                for c in range(k-a-b+1):
                    powers = (2*a, 2*b, 2*c, 2*(k-a-b-c))
                    sphere = Fraction(prod(prod(range(1, e, 2)) for e in powers),
                                      prod(range(4, 4+2*k, 2)))
                    if _moment(group, powers) != sphere:
                        return False
    return True


def geometry():
    _frame()
    rows = 0
    for n in range(1, 65):
        degrees = (2, n, n)
        _check(molien_valid(n, *degrees), ("cyclic", n))
        _weights(n, False, degrees)
        # C_n is its own abelianisation. Its half-turn exists iff n is even.
        _check(any(2*j == n for j in range(n)) == (n % 2 == 0), n)
        rows += 1
    for m in range(2, 65):
        degrees = (4, 2*m, 2*m+2)
        _check(molien_valid(4*m, *degrees) and _triangle(m, 2) == 4, m)
        _weights(2*m, True, degrees)
        rows += 1

    report = {}
    for p, group, degrees, first_miss, expected in (
        (3, "2T", (6, 8, 12), 6, Fraction(3, 32)),
        (4, "2O", (8, 12, 18), 8, Fraction(15, 256)),
        (5, "2I", (12, 20, 30), 12, Fraction(133, 4096)),
    ):
        order = len(_vertices(group)[1])
        _closure(group)
        _check(_triangle(p, 3) == 6-p, ("abelianisation", group))
        _check(molien_valid(order, *degrees), ("residue", group))
        _trace_average(group, degrees)
        _check(design_valid(group, first_miss-1), ("design", group))
        _check(not design_valid(group, first_miss), ("overclaim", group))
        value = _moment(group, (first_miss, 0, 0, 0))
        _check(value == expected, ("zonal", group))
        key = group[1].lower() + str(first_miss)
        report[key + "_num"] = value.numerator
        report[key + "_den"] = value.denominator
        rows += 1
    report["ade_rows"] = rows
    report["i_even"] = [str(_moment("2I", (k, 0, 0, 0))) for k in range(0, 12, 2)]
    return report
