#ifndef NULLCONE_CONTROLS_H
#define NULLCONE_CONTROLS_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* All interval arithmetic is outward. The largest product in the mass
   calculation is 120 m_e alpha^(-1) unit in scaled integers, below 10^35. */
typedef __int128 ctrl_int;
typedef struct { ctrl_int lo, hi; } ctrl_interval;

static void ctrl_require(int ok)
{
    if (!ok) {
        fputs("matched control failed\n", stderr);
        exit(EXIT_FAILURE);
    }
}

static ctrl_int ctrl_ceil(ctrl_int n, ctrl_int d)
{
    return (n + d - 1) / d;
}

/* Machin's identity. Consecutive even/odd partial sums bound atan(1/d).
   Round each signed term outwards before adding, retaining five guard digits. */
static ctrl_interval ctrl_atan(int d, int count)
{
    const ctrl_int scale = 10000000000000000LL;
    ctrl_int lo = 0, hi = 0, power = d;
    for (int j = 0; j <= count; ++j) {
        ctrl_int den = power * (2*j + 1);
        if (j % 2) {
            lo -= ctrl_ceil(scale, den);
            hi -= scale / den;
        } else {
            if (j < count)
                lo += scale / den;
            hi += ctrl_ceil(scale, den);
        }
        if (j < count) power *= d * d;
    }
    return (ctrl_interval){lo, hi};
}

/* Energies in 10^-11 MeV. The reference values are from CODATA 2022. */
static const ctrl_int ctrl_unit = 100000000000LL;
static const ctrl_int ctrl_electron = 51099895069LL;

static ctrl_interval ctrl_star(ctrl_interval power[5])
{
    ctrl_interval f = ctrl_atan(5, 12), g = ctrl_atan(239, 6);
    ctrl_int l = (16*f.lo - 4*g.hi) / 100000;
    ctrl_int h = ctrl_ceil(16*f.hi - 4*g.lo, 100000);
    ctrl_int u = ctrl_unit;
    power[0] = (ctrl_interval){u*u*u / (h*h), ctrl_ceil(u*u*u, l*l)};
    power[1] = (ctrl_interval){u*u / h, ctrl_ceil(u*u, l)};
    power[2] = (ctrl_interval){u, u};
    power[3] = (ctrl_interval){l, h};
    power[4] = (ctrl_interval){l*l / u, ctrl_ceil(h*h, u)};
    ctrl_int scale = 120 * ctrl_electron * 137035999177LL * u;
    return (ctrl_interval){scale / (power[4].hi * 1000000000),
                           ctrl_ceil(scale, power[4].lo * 1000000000)};
}

/* Invert the allowed band for y=(a/b)pi^k. Below E* the energy is
   E*y/(1+y), above it E*(1+1/y), with E here denoting E*. */
static int ctrl_fits(ctrl_int m, ctrl_int miss, int divisor, int limit,
                     ctrl_interval star, const ctrl_interval power[5])
{
    ctrl_int width = (m * miss) / (divisor * ctrl_electron);
    ctrl_int lo = m - width, hi = m + width;
    ctrl_int ln, ld, un, ud;
    if (hi < star.lo) {
        ln = lo; ld = star.lo - lo;
        un = hi; ud = star.hi - hi;
    } else {
        ctrl_require(lo > star.hi);
        ln = star.hi; ld = hi - star.hi;
        un = star.lo; ud = lo - star.lo;
    }
    for (int k = 0; k < 5; ++k) {
        for (int b = 1; b <= limit; ++b) {
            ctrl_int a = ctrl_ceil(b * ln * ctrl_unit, ld * power[k].lo);
            if (a > limit)
                break;
            if (a * ud * power[k].hi <= b * un * ctrl_unit)
                return 1;
        }
    }
    return 0;
}

/* Real translation in sevenths, phase in 1/(17 lcm(1,...,12)), time in
   one third of that unit (omega=3/2). k^2 is a positive rational. */
typedef struct { int dx, phase, time; long long num, den; } ctrl_arrow;

static ctrl_arrow ctrl_edge(int n, int m, const int *phase)
{
    int d = phase[m-1] - phase[n-1];
    return (ctrl_arrow){5*(m-n), d, 2*d, (m+1)*n, m*(n+1)};
}

static ctrl_arrow ctrl_compose(ctrl_arrow x, ctrl_arrow y)
{
    return (ctrl_arrow){x.dx+y.dx, x.phase+y.phase, x.time+y.time,
                        x.num*y.num, x.den*y.den};
}

static int ctrl_equal(ctrl_arrow x, ctrl_arrow y)
{
    return x.dx == y.dx && x.phase == y.phase && x.time == y.time &&
           x.num*y.den == x.den*y.num;
}

static void ctrl_transport(const int seq[12], int increasing)
{
    int phase[12], sum = 0;
    for (int i = 0; i < 12; ++i) {
        sum += seq[i];
        int gamma = increasing ? sum : seq[i];
        phase[i] = (i % 2 ? -gamma : gamma) * (27720 / (i+1));
    }
    const ctrl_arrow id = {0, 0, 0, 1, 1};
    for (int a = 1; a <= 12; ++a) {
        int b = 1+a%12, c = 1+b%12, d = 1+c%12;
        ctrl_arrow ab = ctrl_edge(a,b,phase), bc = ctrl_edge(b,c,phase);
        ctrl_arrow cd = ctrl_edge(c,d,phase), ad = ctrl_edge(a,d,phase);
        ctrl_require(ctrl_equal(ctrl_edge(a,a,phase), id));
        ctrl_require(ctrl_equal(ctrl_compose(ab,ctrl_edge(b,a,phase)), id));
        ctrl_require(ctrl_equal(ctrl_compose(ab,bc), ctrl_edge(a,c,phase)));
        ctrl_require(ctrl_equal(ctrl_compose(ctrl_compose(ab,bc),cd), ad));
        ctrl_require(ctrl_equal(ctrl_compose(ab,ctrl_compose(bc,cd)), ad));
    }
}

static int ctrl_shuffles(void)
{
    int seen[128][12];
    long long state = 1729;
    for (int row = 0; row < 128; ++row) {
        int *seq = seen[row];
        for (int i = 0; i < 12; ++i)
            seq[i] = i+1;
        int changed = 0;
        for (int i = 11; i > 0; --i) {
            state = state * 16807 % 2147483647;
            int j = (int)(state % (i+1));
            int tmp = seq[i];
            seq[i] = seq[j];
            seq[j] = tmp;
            changed |= i != j;
        }
        ctrl_require(changed);
        for (int prev = 0; prev < row; ++prev)
            ctrl_require(memcmp(seq, seen[prev], sizeof seen[prev]) != 0);
        ctrl_transport(seq, 0);
        ctrl_transport(seq, 1);
    }
    return 128;
}

static void controls(void)
{
    /* doi:10.5281/zenodo.24616012, p. 2 rows 4–60 in 10^-6 MeV. */
    static const long long table[] = {
        510999, 2160000, 4700000, 92900000, 105658376, 139570390, 497611000,
        600000000, 775260000, 775110000, 782660000, 838000000, 891880000,
        895560000, 938272089, 939565422, 957780000, 980000000, 1019460000,
        1115683000, 1230000000, 1232000000, 1273000000, 1314860000, 1318200000,
        1383800000, 1403000000, 1515000000, 1570000000, 1650000000, 1650000000,
        1670000000, 1672450000, 1675000000, 1675000000, 1776930000, 1842000000,
        1854000000, 1860000000, 1930000000, 2006860000, 2018000000, 2090000000,
        2112200000, 2252000000, 2297000000, 2317800000, 2792000000, 3525370000,
        3637800000, 4186000000, 5366930000, 10259800000, 80362000000,
        91187900000, 125130000000, 172600000000
    };
    ctrl_interval power[5], star = ctrl_star(power);
    ctrl_int u = ctrl_unit;
    ctrl_int e_lo = 4 * star.lo * u / (675 * power[4].hi + 4*u);
    ctrl_int e_hi = ctrl_ceil(4 * star.hi * u, 675 * power[4].lo + 4*u);
    ctrl_int p_hi = ctrl_ceil(star.hi * (power[4].lo + u), power[4].lo);
    ctrl_int miss = ctrl_electron - e_lo;
    int e_err = (int)((ctrl_electron - e_hi) / 16);
    int p_err = (int)((93827208943000LL - p_hi) / 29000);
    int fixed = 0, hits = 0, tighter = 0, physical = 0, paired = 0;
    int n = (int)(sizeof table / sizeof table[0]);
    for (int j = 1; j <= 190; ++j) {
        ctrl_int m = (j*j*j+7) * u / 40;
        fixed += ctrl_fits(m, miss, 1, 1, star, power);
        hits += ctrl_fits(m, miss, 1, 1000, star, power);
        tighter += ctrl_fits(m, miss, 10, 1000, star, power);
    }
    for (int i = 0; i < n; ++i) {
        ctrl_int m = table[i] * 100000;
        physical += ctrl_fits(m, miss, 1, 1000, star, power);
        m = m * (i % 2 ? 9 : 11) / 10;
        paired += ctrl_fits(m, miss, 1, 1000, star, power);
    }
    ctrl_require(e_err >= 647000 && p_err >= 2075000);
    ctrl_require(!fixed && hits == 188 && tighter == 178);
    ctrl_require(physical == 57 && paired == 56);
    int shuffled = ctrl_shuffles();
    printf("{\"electron_miss_in_u\":%d,\"fixed_hits\":%d,\"increasing\":%d,"
           "\"paired_hits\":%d,\"permutations\":%d,\"proton_miss_in_u\":%d,"
           "\"synthetic_hits\":%d,\"synthetic_n\":190,\"synthetic_tighter_hits\":%d,"
           "\"table_hits\":%d,\"table_n\":%d,\"tolerance_numerator\":%d,"
           "\"transport_paths\":%d}",
           e_err, fixed, shuffled, paired, shuffled, p_err, hits, tighter,
           physical, n, (int)miss, shuffled*24);
}
#endif
