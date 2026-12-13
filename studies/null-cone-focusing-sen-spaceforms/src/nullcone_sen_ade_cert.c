/* Fixed, bounded witnesses. GCC or Clang with signed 128-bit integers. */
#include <float.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "controls.h"

typedef __int128 wide;

static void check(int ok, const char *what) {
    if (!ok) {
        fprintf(stderr, "failed: %s\n", what);
        exit(EXIT_FAILURE);
    }
}

static wide gcd_w(wide a, wide b) {
    while (b) {
        wide r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static void number(wide n) {
    if (n < 0) {
        putchar('-');
        n = -n;
    }
    if (n >= 10) number(n / 10);
    putchar('0' + (int)(n % 10));
}

static void ratio(wide n, wide d) {
    check(d > 0, "denominator");
    wide g = gcd_w(n < 0 ? -n : n, d);
    putchar('"');
    number(n / g);
    if (d != g) {
        putchar('/');
        number(d / g);
    }
    putchar('"');
}

/* Use units of 1/90 except for the modular ratio. */
typedef struct { wide edge, diamond, qn, qd, mass; } Chain;

static Chain propagate(wide edge) {
    wide d = edge + 90;
    return (Chain){edge, d, d, d + 45, d - 90 + 45};
}

static int sen_valid(Chain r) {
    return (r.edge + 45 == 212 && r.diamond == r.edge + 90 && r.qd > 0 &&
            r.qn * (r.diamond + 45) == r.diamond * r.qd &&
            r.mass == r.diamond - 45 && r.mass == 212);
}

static void print_chain(Chain r) {
    putchar('[');
    ratio(r.edge, 90);
    putchar(',');
    ratio(r.diamond, 90);
    putchar(',');
    ratio(r.qn, r.qd);
    putchar(',');
    ratio(r.mass, 90);
    putchar(']');
}

static void anomaly(void) {
    const int spin[] = {4, 14, -52, -233, 848};
    wide bulk = spin[4]/4;
    check(53*64 == bulk*16 && bulk*4 == spin[4], "heat kernel");
    Chain a = propagate(bulk - 45), b = propagate(bulk - 90);
    check(sen_valid(a) && a.edge == 167 && a.diamond == 257 &&
          a.qn*302 == 257*a.qd && a.mass*45 == 106*90, "ensemble");
    check(!sen_valid(b) && b.edge == 122 && b.diamond == 212 &&
          b.qn*257 == 212*b.qd && b.mass == 167 &&
          b.edge-a.edge == -45 && b.diamond-a.diamond == -45 &&
          b.mass-a.mass == -45 && b.qn*a.qd - a.qn*b.qd == -2025,
          "transcription shift");
    printf("{\"bulk\":");
    ratio(bulk, 45);
    printf(",\"chain\":");
    print_chain(a);
    printf(",\"spin_log_area\":[");
    for (int i = 0; i < 5; ++i) {
        if (i) putchar(',');
        ratio(spin[i], 360);
    }
    printf("],\"transcription\":");
    print_chain(b);
    putchar('}');
}

/* A leading principal block of the tridiagonal Gram matrix has
   determinant d_i = g_ii d_{i-1} - g_{i,i-1}² d_{i-2}. */
static int minors_valid(const wide minors[3]) {
    const int diag[3] = {2,5,5}, off[3] = {0,-1,-4};
    wide prev = 1, earlier = 0;
    for (int i = 0; i < 3; ++i) {
        wide d = diag[i]*prev - off[i]*off[i]*earlier;
        if (d <= 0 || d != minors[i]) return 0;
        earlier = prev;
        prev = d;
    }
    return 1;
}

static wide energy(wide x, wide y, wide z) {
    wide xi = (x-y)*(x-y) + 4*(y-z)*(y-z) + x*x + z*z;
    check(xi == 2*x*x + 5*y*y + 5*z*z - 2*x*y - 8*y*z &&
          (xi > 0 || (!x && !y && !z)), "Gram form");
    return xi;
}

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024,
               "binary64 required");
static const wide spacing_den = (wide)1 << 52;

/* Round at each operation, including on platforms that would contract
   the product and addition. Return the measured signed number of ulps. */
static int rounded(int a, int b) {
    double s = (double)spacing_den;
    double x = 1 + a/s, y = 1 + b/s;
    volatile double xx = x*x, yy = y*y, xy = x*y;
    volatile double sum = xx + yy;
    return (int)((sum - 2*xy)*s);
}

static int horizon_valid(int a, int b, wide claimed) {
    wide x = spacing_den + a, y = spacing_den + b;
    wide exact = x*x + y*y - 2*x*y;
    return exact > 0 && exact == claimed && rounded(a, b) < 0;
}

static void focusing(void) {
    const wide minors[3] = {2,9,13};
    check(minors_valid(minors), "Sylvester");
    for (int x = -3; x <= 3; ++x)
        for (int y = -3; y <= 3; ++y)
            for (int z = -3; z <= 3; ++z) energy(x, y, z);
    wide xi = energy(1, 0, 1);
    check(1-xi < 0, "linear attenuation");
    for (int n = 2; n <= 256; ++n)
        check(xi*n*(n-1) <= 1 + energy(n, 0, n), "telescoping tail");
    int a = 47453120, b = 47453146, delta = rounded(a, b);
    check(horizon_valid(a, b, 676) && delta == -2, "cancellation");
    printf("{\"attenuation\":");
    ratio(1, 1+xi);
    printf(",\"binary64\":");
    ratio(delta, spacing_den);
    printf(",\"exact\":");
    ratio((a-b)*(a-b), spacing_den*spacing_den);
    printf(",\"linear\":");
    number(1-xi);
    printf(",\"minors\":[2,9,13]}");
}

static int markov_valid(wide vacuum, wide survivors, wide moment, wide d) {
    return d > 0 && survivors >= vacuum && vacuum > 0 &&
           vacuum*(vacuum*d + moment) >= vacuum*d*survivors;
}

static void fock(void) {
    int cases = 0, equal = 0, d = 1;
    for (int b = 2; b <= 10; ++b) {
        d = d*b/(int)gcd_w(d, b);
        int rank = 0, norm = 0;
        for (int n = 0; n <= 2*d; ++n) {
            int kept = 1;
            for (int j = 2; j <= b; ++j) kept &= (n % j == 0);
            rank += kept;
            if (n && kept) norm = 1;
            check(kept == (n % d == 0) && rank == 1 + n/d &&
                  norm == (n >= d), "projector");
        }
        for (int w = 1; w <= 4; ++w) {
            for (int t = 0; t < 256; ++t) {
                /* Base-four digits at n = 1, d, d+1, 2d. */
                int i = t%4, j = (t/4)%4, k = (t/16)%4, l = t/64;
                int survivors = w+j+l;
                wide moment = i + j*d + k*(d+1) + l*2*d;
                check(markov_valid(w, survivors, moment, d), "Markov");
                ++cases;
                equal += moment == d*(survivors-w);
            }
        }
    }
    check(markov_valid(2, 5, 18, 6) && 2*(2*6+18) == 2*6*5, "saturation");
    printf("{\"cases\":%d,\"equal\":%d,\"saturation\":", cases, equal);
    ratio(2*6, 2*6+18);
    putchar('}');
}

typedef struct { int order, d1, d2, d3; } Series;
static const Series exceptional[] = {{24,6,8,12}, {48,8,12,18}, {120,12,20,30}};

static int molien_valid(Series r) {
    return r.order > 0 && r.d1 > 0 && r.d2 > 0 && r.d3 > 0 &&
           r.d3+2 == r.d1+r.d2 && (wide)r.d1*r.d2 == 2*(wide)r.order;
}

/* Sum reflection orbits. Coordinates here are squared and multiplied by 8.
   In particular the two golden coordinates give 3 ± sqrt(5). */
typedef struct { wide a, b; } Pair;
typedef struct { wide n, d; } Moment;

static Pair power_product(const Pair v[4], const int exponents[4]) {
    Pair p = {1,0};
    for (int i = 0; i < 4; ++i) {
        Pair t = v[i];
        for (int j = 0; j < exponents[i]; ++j)
            p = (Pair){p.a*t.a + 5*p.b*t.b, p.a*t.b + p.b*t.a};
    }
    return p;
}

static Moment moment(int order, const int e[4]) {
    wide den = order, real = 16, radical = 0;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < e[i]; ++j) {
            real *= 2;   /* hypercube */
            den *= 8;
        }
    }
    for (int i = 0; i < 4; ++i) {
        Pair axis[4] = {{0,0}};
        axis[i].a = 8;
        real += 2*power_product(axis,e).a;
        if (order == 48) {
            for (int j = i+1; j < 4; ++j) {
                Pair edge[4] = {{0,0}};
                edge[i].a = edge[j].a = 4;
                real += 4*power_product(edge,e).a;
            }
        }
    }
    if (order == 120) {
        /* Each ordered pair of slots for 0 and 2 extends uniquely
           to an even permutation of (0,2,3-sqrt(5),3+sqrt(5)). */
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                if (i == j) continue;
                Pair v[4] = {{0,0}};
                v[j].a = 2;
                int sign = (i+j-(j>i)) % 2 ? 1 : -1;
                for (int k = 0; k < 4; ++k) {
                    if (k == i || k == j) continue;
                    v[k] = (Pair){3,sign};
                    sign = -sign;
                }
                Pair p = power_product(v,e);
                real += 8*p.a;
                radical += 8*p.b;
            }
        }
    }
    check(radical == 0, "radical cancellation");
    return (Moment){real,den};
}

static int design_valid(int order, int degree) {
    for (int k = 0; 2*k <= degree; ++k)
        for (int a = 0; a <= k; ++a)
            for (int b = 0; b <= k-a; ++b)
                for (int c = 0; c <= k-a-b; ++c) {
                    int e[] = {a,b,c,k-a-b-c};
                    Moment value = moment(order,e);
                    wide n = 1, d = 1;
                    for (int i = 0; i < 4; ++i)
                        for (int j = 1; j <= e[i]; ++j) n *= 2*j-1;
                    for (int j = 0; j < k; ++j) d *= 4+2*j;
                    if (value.n*d != value.d*n) return 0;
                }
    return 1;
}

static Moment zonal(int order, int k) {
    Moment m = moment(order, (int[]){k,0,0,0});
    wide g = gcd_w(m.n, m.d);
    return (Moment){m.n/g,m.d/g};
}

static void geometry(void) {
    int rows = 0;
    for (int n = 1; n <= 64; ++n) {
        check(molien_valid((Series){n,2,n,n}), "cyclic");
        ++rows;
    }
    for (int m = 2; m <= 64; ++m) {
        check(molien_valid((Series){4*m,4,2*m,2*m+2}), "binary dihedral");
        ++rows;
    }
    for (int j = 0; j < 3; ++j) {
        Series r = exceptional[j];
        check(molien_valid(r) && design_valid(r.order, r.d1-1), "exceptional");
        ++rows;
    }
    Moment t = zonal(24,3), o = zonal(48,4), i = zonal(120,6);
    check(t.n == 3 && t.d == 32 && o.n == 15 && o.d == 256 &&
          i.n == 133 && i.d == 4096, "first missed moments");
    printf("{\"ade_rows\":%d,\"i12_den\":4096,\"i12_num\":133,\"i_even\":[",rows);
    for (int k = 0; k < 6; ++k) {
        Moment value = zonal(120,k);
        if (k) putchar(',');
        ratio(value.n, value.d);
    }
    printf("],\"o8_den\":256,\"o8_num\":15,\"t6_den\":32,\"t6_num\":3}");
}

static void reject(int *count, int accepted) {
    check(!accepted, "mutant accepted");
    ++*count;
}

static void adversarial(void) {
    int chain = 0, design = 0, fock_count = 0, horizon = 0, minors = 0, molien = 0;
    reject(&chain, sen_valid(propagate(122)));
    for (int delta = -2; delta <= 2; ++delta) {
        if (!delta) continue;
        for (int i = 0; i < 4; ++i) {
            Chain r = propagate(167);
            wide *field[] = {&r.edge, &r.diamond, &r.qn, &r.mass};
            if (i == 2) {
                r.qn *= 90;
                r.qd *= 90;
                r.qn += delta*302;
            } else {
                *field[i] += delta;
            }
            reject(&chain, sen_valid(r));
        }
    }
    Series series[] = {{10,2,10,10},{28,4,14,16},exceptional[0],exceptional[1],exceptional[2]};
    for (int j = 0; j < 5; ++j) {
        Series shifted = series[j];
        ++shifted.d1;
        ++shifted.d3;
        reject(&molien, molien_valid(shifted));
        for (int i = 0; i < 3; ++i) {
            for (int delta = -1; delta <= 1; delta += 2) {
                Series r = series[j];
                int *field[] = {&r.d1,&r.d2,&r.d3};
                *field[i] += delta;
                reject(&molien, molien_valid(r));
            }
        }
    }
    for (int i = 0; i < 3; ++i) {
        reject(&design, design_valid(exceptional[i].order, exceptional[i].d1));
        const int factors[] = {-1,0,2};
        for (int j = 0; j < 3; ++j) {
            wide v[] = {2,9,13};
            v[i] *= factors[j];
            reject(&minors, minors_valid(v));
        }
    }
    const int periods[] = {2,6,12,60,420,840,2520,27720};
    for (int i = 0; i < 8; ++i) {
        int d = periods[i];
        reject(&fock_count, markov_valid(2, 5, 3*d-1, d));
        reject(&fock_count, markov_valid(2, 6, 3*d, d));
    }
    for (int a = 47453120; a < 47453134; a += 2) {
        int b = 47453146;
        wide v = rounded(a,b)*spacing_den;
        check(v < 0 && a != b, "horizon control");
        reject(&horizon, horizon_valid(a,b,v));
    }
    printf("{\"chain\":%d,\"design\":%d,\"fock\":%d,\"horizon\":%d,"
           "\"minors\":%d,\"molien\":%d}",chain,design,fock_count,horizon,minors,molien);
}

/* Read prepared candidates through volatile storage so the compiler
   cannot substitute the generating formula in the verifier. */
typedef struct {
    Series series;
    int vacuum, survivors, moment, d, expected;
} Candidate;

static void benchmark(void) {
    enum { pool = 65536, rows = 1024 * pool };
    static volatile Candidate input[pool];
    const int divisors[] = {2,6,12,60,420,840,2520,27720};
    uint32_t state = 123456789;
    for (int i = 0; i < pool; ++i) {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        int m = 2 + (state & 65535), d = divisors[(state >> 16) & 7];
        int vacuum = 1 + ((state >> 19) & 255), tail = 1 + (state >> 27);
        int bad_degree = (i%64 == 0), bad_moment = (i%64 == 1);
        Series r;
        switch (i%5) {
            case 0: r = (Series){m,2,m,m}; break;
            case 1: r = (Series){4*m,4,2*m,2*m+2}; break;
            default: r = exceptional[i%5-2];
        }
        r.d3 += bad_degree;
        int moment_n = tail*d + (bad_moment ? -1 : (int)(state & 31));
        input[i] = (Candidate){r, vacuum, vacuum+tail, moment_n, d,
                               !(bad_degree || bad_moment)};
    }
    int accepted = 0, correct = 0;
    struct timespec start, stop;
    check(timespec_get(&start, TIME_UTC) == TIME_UTC, "start time");
    for (int i = 0; i < rows; ++i) {
        Candidate x = input[i%pool];
        int ok = molien_valid(x.series) &
                 markov_valid(x.vacuum, x.survivors, x.moment, x.d);
        accepted += ok;
        correct += ok == x.expected;
    }
    check(timespec_get(&stop, TIME_UTC) == TIME_UTC, "stop time");
    double elapsed = (double)(stop.tv_sec-start.tv_sec) + (stop.tv_nsec-start.tv_nsec)*1e-9;
    check(correct == rows && elapsed > 0, "benchmark verdict");
    fprintf(stderr, "%d paired checks (%d accepted) in %.6f s, %.2f M checks/s\n",
            rows, accepted, elapsed, 1e-6*rows/elapsed);
    check(rows/elapsed >= 20000000, "throughput below 20M/s");
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1],"--bench") == 0) {
        benchmark();
        return 0;
    }
    check(argc == 1, "expected no arguments or --bench");
    printf("{\"anomaly\":");
    anomaly();
    printf(",\"controls\":");
    controls();
    printf(",\"fock\":");
    fock();
    printf(",\"focusing\":");
    focusing();
    printf(",\"geometry\":");
    geometry();
    printf(",\"rejected\":");
    adversarial();
    puts("}");
    return 0;
}
