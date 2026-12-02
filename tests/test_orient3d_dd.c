/* Unit test for itest_orient3d_dd: (i) on explicit points it equals orient3d_dd; (ii) against
 * 128-bit integer arithmetic on explicit and LNC points; (iii) an LNC point o placed exactly on
 * a line through f parallel to d0-d1 gives det3(o-f, d0-d1, w0-w1) = 0, and moving one endpoint of
 * o by one ulp gives the sign of that move. Needs GEOMETRY_COMPILE_TESTS_IMPLICIT. Build ad hoc
 * against the built libs (see test_trimesh_repair.c header), with
 * -I external/robust_predicates. Exit 0 = all pass. */

#include "gtests_implicit.h"
#include "predicates_basic.h"
#include <stdio.h>
#include <math.h>

__extension__ typedef __int128 i128;

static int n_fail = 0;
static unsigned long long rng = 88172645463325252ull;
static unsigned long long next(void)
{
    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
    return rng;
}
static long long rnd(long long lo, long long hi) { return lo + (long long)((next() >> 11) % (unsigned long long)(hi - lo + 1)); }
static double rndd(void) { return (double)(next() >> 11) * 0x1p-53 * 2.0 - 1.0; }

static i128 det3(const long long a[3], const long long b[3], const long long c[3])
{
    return (i128)a[0] * ((i128)b[1] * c[2] - (i128)b[2] * c[1])
         + (i128)a[1] * ((i128)b[2] * c[0] - (i128)b[0] * c[2])
         + (i128)a[2] * ((i128)b[0] * c[1] - (i128)b[1] * c[0]);
}

static s_point pt(double x, double y, double z) { s_point p = {{{x, y, z}}}; return p; }

static void fail(const char *what, int got, int want)
{
    if (n_fail++ < 10) fprintf(stderr, "FAIL: %s: got %d, expected %d\n", what, got, want);
}

/* (i) random doubles, some sets made nearly degenerate (c-d = a-b rounded) */
static void test_explicit(int n)
{
    s_implicit_pred_reg *reg = itest_registry_create();
    for (int it = 0; it < n; it++) {
        double c[6][3];
        double s = ldexp(1.0, (int)rnd(-60, 60));
        for (int i = 0; i < 6; i++) for (int k = 0; k < 3; k++) c[i][k] = rndd() * s;
        if (it % 3 == 0) for (int k = 0; k < 3; k++) c[5][k] = c[4][k] - (c[0][k] - c[1][k]) * 0.5;
        for (int i = 0; i < 6; i++) itest_point_set_explicit(reg, i, pt(c[i][0], c[i][1], c[i][2]));
        int want = orient3d_dd(c[0][0], c[0][1], c[0][2], c[1][0], c[1][1], c[1][2], c[2][0], c[2][1], c[2][2],
                               c[3][0], c[3][1], c[3][2], c[4][0], c[4][1], c[4][2], c[5][0], c[5][1], c[5][2]);
        int got = itest_orient3d_dd(reg, 0, 1, 2, 3, 4, 5);
        if (got != want) fail("explicit vs orient3d_dd", got, want);
        if (itest_orient3d_dd(reg, 1, 0, 2, 3, 4, 5) != -want) fail("explicit, swapped pair", -got, want);
        if (itest_orient3d_dd(reg, 2, 3, 0, 1, 4, 5) != -want) fail("explicit, swapped rows", -got, want);
    }
    itest_registry_destroy(reg);
}

/* (ii) integer coordinates, every other point an LNC midpoint of two integer points */
static void test_integer(int n, int *zeros)
{
    for (int it = 0; it < n; it++) {
        s_implicit_pred_reg *reg = itest_registry_create();
        long long c[6][3];
        const long long m = it % 2 ? 2 : 1000;
        for (int i = 0; i < 6; i++) for (int k = 0; k < 3; k++) c[i][k] = 2 * rnd(-m, m);
        for (int i = 0; i < 6; i++) {
            if (i % 2 == it % 2) {
                long long off[3] = {rnd(-m, m), rnd(-m, m), rnd(-m, m)};
                itest_point_set_explicit(reg, 6 + 2*i, pt((double)(c[i][0] - off[0]), (double)(c[i][1] - off[1]), (double)(c[i][2] - off[2])));
                itest_point_set_explicit(reg, 7 + 2*i, pt((double)(c[i][0] + off[0]), (double)(c[i][1] + off[1]), (double)(c[i][2] + off[2])));
                itest_point_set_lnc(reg, i, 6 + 2*i, 7 + 2*i, 0.5);
            } else itest_point_set_explicit(reg, i, pt((double)c[i][0], (double)c[i][1], (double)c[i][2]));
        }
        long long r[3][3];
        for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) r[i][k] = c[2*i][k] - c[2*i+1][k];
        i128 d = det3(r[0], r[1], r[2]);
        int want = (d > 0) - (d < 0);
        if (want == 0) (*zeros)++;
        int got = itest_orient3d_dd(reg, 0, 1, 2, 3, 4, 5);
        if (got != want) fail("integer/LNC vs i128", got, want);
        itest_registry_destroy(reg);
    }
}

/* (iii) f near 2^52 (ulp 1); p = f + a*D, q = f + b*D; o = t*p + (1-t)*q lies exactly on the
 * line f + u*D. det3(o-f, d0-d1, w0-w1) = 0. With q moved by +1 in coordinate k, o moves by
 * (1-t)*e_k, so the sign is sign(det3(e_k, D, W)). Counts how often the rounded o would decide wrong. */
static void test_on_line(int n, int *rounded_wrong)
{
    for (int it = 0; it < n; it++) {
        long long f[3], D[3], W[3], d1[3], w1[3];
        const double base = 0x1p52;
        for (int k = 0; k < 3; k++) {
            f[k] = rnd(-1000000, 1000000);
            D[k] = rnd(-1000, 1000);
            W[k] = rnd(-1000, 1000);
            d1[k] = rnd(-1000000, 1000000);
            w1[k] = rnd(-1000000, 1000000);
        }
        long long a = rnd(-1000, 1000), b = rnd(-1000, 1000);
        if (a == b) b++;
        double t = 0.1 + 0.8 * (rndd() * 0.5 + 0.5);
        int k0 = (int)rnd(0, 2);
        for (int shift = -1; shift <= 1; shift++) {
            s_implicit_pred_reg *reg = itest_registry_create();
            /* ids: 0 o, 1 f, 2 d0, 3 d1, 4 w0, 5 w1, 6 p, 7 q */
            double P[3], Q[3];
            for (int k = 0; k < 3; k++) {
                P[k] = base + (double)(f[k] + a * D[k]);
                Q[k] = base + (double)(f[k] + b * D[k] + (k == k0 ? shift : 0));
            }
            itest_point_set_explicit(reg, 6, pt(P[0], P[1], P[2]));
            itest_point_set_explicit(reg, 7, pt(Q[0], Q[1], Q[2]));
            itest_point_set_lnc(reg, 0, 6, 7, t);
            itest_point_set_explicit(reg, 1, pt(base + f[0], base + f[1], base + f[2]));
            itest_point_set_explicit(reg, 2, pt(base + d1[0] + D[0], base + d1[1] + D[1], base + d1[2] + D[2]));
            itest_point_set_explicit(reg, 3, pt(base + d1[0], base + d1[1], base + d1[2]));
            itest_point_set_explicit(reg, 4, pt(base + w1[0] + W[0], base + w1[1] + W[1], base + w1[2] + W[2]));
            itest_point_set_explicit(reg, 5, pt(base + w1[0], base + w1[1], base + w1[2]));
            long long e[3] = {0, 0, 0};
            e[k0] = shift;
            i128 d = det3(e, D, W);
            int want = (d > 0) - (d < 0);
            int got = itest_orient3d_dd(reg, 0, 1, 2, 3, 4, 5);
            if (got != want) fail("on line (shift -1/0/+1)", got, want);
            double o[3];
            itest_get_approx_coords(reg, 0, o);
            int r = orient3d_dd(o[0], o[1], o[2], base + f[0], base + f[1], base + f[2],
                                base + d1[0] + D[0], base + d1[1] + D[1], base + d1[2] + D[2], base + d1[0], base + d1[1], base + d1[2],
                                base + w1[0] + W[0], base + w1[1] + W[1], base + w1[2] + W[2], base + w1[0], base + w1[1], base + w1[2]);
            if (r != want) (*rounded_wrong)++;
            itest_registry_destroy(reg);
        }
    }
}

int main(void)
{
    itest_init();
    int zeros = 0, rounded_wrong = 0;
    test_explicit(20000);
    test_integer(20000, &zeros);
    test_on_line(3000, &rounded_wrong);
    if (zeros < 500) { n_fail++; fprintf(stderr, "FAIL: only %d zero cases\n", zeros); }
    printf("test_orient3d_dd: 20000 explicit, 20000 integer/LNC (%d zero), 9000 on-line (rounded o wrong in %d); %d failures\n",
           zeros, rounded_wrong, n_fail);
    return n_fail != 0;
}
