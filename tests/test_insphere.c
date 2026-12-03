/* Unit test for itest_insphere and itest_perturbed_insphere on explicit points:
 * against 128-bit integer arithmetic, on integer points that are random, exactly
 * cospherical, or cospherical with one coordinate moved by 1, each set scaled by
 * a power of two to the ends of the range [2^-128, 2^150] of nonzero coordinate
 * magnitudes (must match the oracle) and just past them, and to subnormals
 * (only reported). Needs GEOMETRY_COMPILE_TESTS_IMPLICIT. Exit 0 = all pass. */

#include "gtests_implicit.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

__extension__ typedef __int128 i128;

static int n_fail = 0, n_report = 0;
static unsigned long long rng = 88172645463325252ull;
static int rnd(int lo, int hi)
{
    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
    return lo + (int)((rng >> 11) % (unsigned)(hi - lo + 1));
}

/* Shewchuk's insphere determinant with e as origin; itest_insphere returns
 * minus its sign (-1 = e inside the sphere of a positively oriented a, b, c, d). */
static int expected(long long p[5][3])
{
    i128 d[4][4];
    for (int i = 0; i < 4; i++) {
        for (int k = 0; k < 3; k++) d[i][k] = p[i][k] - p[4][k];
        d[i][3] = d[i][0] * d[i][0] + d[i][1] * d[i][1] + d[i][2] * d[i][2];
    }
    /* Laplace expansion along the lift column; every 3x3 minor fits easily */
    i128 det = 0;
    for (int r = 0; r < 4; r++) {
        int row[3], n = 0;
        for (int i = 0; i < 4; i++) if (i != r) row[n++] = i;
        i128 *a = d[row[0]], *b = d[row[1]], *c = d[row[2]];
        i128 m = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
               + a[2] * (b[0] * c[1] - b[1] * c[0]);
        det += ((r + 3) % 2 ? -1 : 1) * d[r][3] * m;
    }
    return (det < 0) - (det > 0);
}

/* both predicates on the five points times 2^k; must: fail on a disagreement */
static void check(long long p[5][3], int k, int must, const char *what)
{
    s_implicit_pred_reg *reg = itest_registry_create();
    for (int i = 0; i < 5; i++) {
        s_point q = {{{0, 0, 0}}};
        for (int j = 0; j < 3; j++) q.coords[j] = ldexp((double)p[i][j], k);
        itest_point_set_explicit(reg, i, q);
    }
    int want = expected(p);
    int got = itest_insphere(reg, 0, 1, 2, 3, 4);
    int swp = itest_insphere(reg, 1, 0, 2, 3, 4);
    int per = itest_perturbed_insphere(reg, 0, 1, 2, 3, 4);
    if (got != want || swp != -want || (want != 0 && per != want)) {
        if (must) n_fail++; else n_report++;
        if ((must ? n_fail : n_report) <= 10)
            fprintf(stderr, "%s: %s, scale 2^%d: got %d %d %d, expected %d\n",
                    must ? "FAIL" : "out of range", what, k, got, swp, per, want);
    }
    itest_registry_destroy(reg);
}

/* 2^e <= x < 2^(e+1) */
static int ilog2(long long x) { int e = 0; while (x >>= 1) e++; return e; }

static void check_scales(long long p[5][3], const char *what)
{
    long long lo = 0, hi = 0;
    for (int i = 0; i < 5; i++) for (int j = 0; j < 3; j++) {
        long long a = llabs(p[i][j]);
        if (a && (!lo || a < lo)) lo = a;
        if (a > hi) hi = a;
    }
    if (!hi) return;
    int klo = -128 - ilog2(lo);         /* smallest nonzero |x| in [2^-128, 2^-127) */
    int khi = 150 - ilog2(hi) - 1;      /* largest |x| in [2^149, 2^150) */
    if ((hi & (hi - 1)) == 0) khi++;    /* power of two: exactly 2^150 */
    check(p, 0, 1, what);
    check(p, klo, 1, what);
    check(p, khi, 1, what);
    if ((lo & (lo - 1)) == 0) check(p, klo - 1, 0, what);   /* one coordinate 2^-129 */
    check(p, khi + 1, 0, what);                             /* largest > 2^150 */
    check(p, -1070, 0, what);                               /* subnormals */
}

#define NR 8
#define MAXP 4096
static const int radii[NR] = {3, 9, 25, 45, 65, 105, 325, 1000};
static long long sph[NR][MAXP][3];
static int nsph[NR];

/* lattice points on the sphere of radius radii[i] about the origin */
static void sphere_points(int i)
{
    int r = radii[i], np = 0;
    for (int x = -r; x <= r; x++) for (int y = -r; y <= r; y++) {
        long long z2 = (long long)r * r - x * x - y * y;
        if (z2 < 0) continue;
        long long z = (long long)sqrt((double)z2);
        while (z * z > z2) z--;
        while ((z + 1) * (z + 1) <= z2) z++;
        if (z * z != z2) continue;
        for (int s = (z ? -1 : 1); s <= 1 && np < MAXP; s += 2) {
            sph[i][np][0] = x; sph[i][np][1] = y; sph[i][np][2] = s * z; np++;
        }
    }
    nsph[i] = np;
}

int main(void)
{
    itest_init();
    for (int i = 0; i < NR; i++) sphere_points(i);
    int n = 0;
    for (int it = 0; it < 3000; it++, n++) {
        long long p[5][3];
        if (it % 3 == 0) {
            for (int i = 0; i < 5; i++) for (int j = 0; j < 3; j++) p[i][j] = rnd(-1024, 1024);
            check_scales(p, "random");
            continue;
        }
        /* five lattice points on a sphere of radius r about an integer centre */
        int ri = rnd(0, NR - 1), r = radii[ri];
        int m = 1024 - r, c[3];
        for (int j = 0; j < 3; j++) c[j] = it % 4 ? rnd(-m, m) : 0;
        for (int i = 0; i < 5; i++) {
            const long long *q = sph[ri][rnd(0, nsph[ri] - 1)];
            for (int j = 0; j < 3; j++) p[i][j] = q[j] + c[j];
        }
        if (it % 3 == 2) {
            int j = rnd(0, 2);
            p[rnd(0, 4)][j] += c[j] < 0 ? 1 : -1;   /* stays inside [-1024, 1024] */
        }
        check_scales(p, it % 3 == 2 ? "moved" : "cospherical");
    }
    printf("test_insphere: %d point sets, %d failures, %d out-of-range disagreements\n", n, n_fail, n_report);
    return n_fail != 0;
}
