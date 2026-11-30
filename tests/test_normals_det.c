/* Unit test for itest_normals_det: against 128-bit integer arithmetic, on explicit
 * and LNC points with integer coordinates, over a wide range of scales.
 * Needs GEOMETRY_COMPILE_TESTS_IMPLICIT. Build ad hoc against the built libs (see
 * test_trimesh_repair.c header). Exit 0 = all pass. */

#include "gtests_implicit.h"
#include <stdio.h>
#include <math.h>

__extension__ typedef __int128 i128;

static int n_fail = 0;
static unsigned long long rng = 88172645463325252ull;
static int rnd(int lo, int hi)
{
    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
    return lo + (int)((rng >> 11) % (unsigned)(hi - lo + 1));
}

static void cross(const long long a[3], const long long b[3], long long o[3])
{
    for (int k = 0; k < 3; k++) o[k] = a[(k+1)%3] * b[(k+2)%3] - a[(k+2)%3] * b[(k+1)%3];
}

static i128 det3(const long long a[3], const long long b[3], const long long c[3])
{
    long long n[3];
    cross(b, c, n);
    return (i128)a[0] * n[0] + (i128)a[1] * n[1] + (i128)a[2] * n[2];
}

/* e = the six points relative to v */
static int expected(long long e[6][3])
{
    i128 d = det3(e[0], e[1], e[3]) * det3(e[2], e[4], e[5])
           - det3(e[0], e[1], e[2]) * det3(e[3], e[4], e[5]);
    return (d > 0) - (d < 0);
}

/* v + e[i], times scale. lnc: register every point as the midpoint of two others
 * (coordinates doubled, so that the endpoints are integers too). */
static void check(const int v[3], long long e[6][3], double scale, int lnc, int *zeros)
{
    s_implicit_pred_reg *reg = itest_registry_create();
    for (int i = 0; i < 7; i++) {
        s_point p = {{{0, 0, 0}}}, off = p, lo, hi;
        for (int k = 0; k < 3; k++) {
            p.coords[k] = (double)(v[k] + (i ? e[i-1][k] : 0)) * scale;
            off.coords[k] = lnc ? rnd(-1000, 1000) * scale : 0.0;
            lo.coords[k] = p.coords[k] - off.coords[k];
            hi.coords[k] = p.coords[k] + off.coords[k];
        }
        if (lnc && i % 2 == lnc - 1) {
            itest_point_set_explicit(reg, 7 + 2*i, lo);
            itest_point_set_explicit(reg, 8 + 2*i, hi);
            itest_point_set_lnc(reg, i, 7 + 2*i, 8 + 2*i, 0.5);
        } else itest_point_set_explicit(reg, i, p);
    }
    int want = expected(e);
    int got = itest_normals_det(reg, 0, 1, 2, 3, 4, 5, 6);
    int swp = itest_normals_det(reg, 0, 3, 4, 1, 2, 5, 6);   /* exchange two normals */
    int rev = itest_normals_det(reg, 0, 1, 2, 3, 4, 6, 5);   /* reverse a normal */
    if (got != want || swp != -want || rev != -want) {
        if (n_fail++ < 10)
            fprintf(stderr, "FAIL: scale %g, lnc %d: got %d %d %d, expected %d\n", scale, lnc, got, swp, rev, want);
    }
    if (want == 0) (*zeros)++;
    itest_registry_destroy(reg);
}

int main(void)
{
    itest_init();
    const double scales[] = { 1.0, 0x1p-3, 0x1p165, 0x1p300, 0x1p-120 };
    int n = 0, zeros = 0;
    for (int it = 0; it < 4000; it++) {
        int v[3];
        long long e[6][3];
        const int m = it % 2 ? 2 : 200;
        for (int k = 0; k < 3; k++) v[k] = rnd(-m, m);
        for (int i = 0; i < 6; i++) for (int k = 0; k < 3; k++) e[i][k] = rnd(-m, m);
        if (it % 4 == 0) {
            /* plane (v,r,s) through the common line x, then s moved by 0 or 1: the
             * value is zero, or tiny next to its terms (beyond double precision) */
            long long n1[3], n2[3], x[3];
            for (int i = 0; i < 4; i++) for (int k = 0; k < 3; k++) e[i][k] = rnd(-3, 3);
            cross(e[0], e[1], n1);
            cross(e[2], e[3], n2);
            cross(n1, n2, x);
            for (int k = 0; k < 3; k++) {
                int w = rnd(-3, 3);
                e[4][k] = 1000003*x[k] + w;
                e[5][k] = -700001*x[k] + 5*w + (k == 0 ? it / 4 % 2 : 0);
            }
        }
        for (int s = 0; s < 5; s++, n++) check(v, e, scales[s], it % 3, &zeros);
    }
    if (zeros < 1000) { n_fail++; fprintf(stderr, "FAIL: only %d zero cases\n", zeros); }
    printf("test_normals_det: %d cases (%d zero), %d failures\n", n, zeros, n_fail);
    return n_fail != 0;
}
