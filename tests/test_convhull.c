/* Unit tests for quickhull_3d(), exact checks of its output on a random sphere
 * (every point extreme), a cube lattice (coplanar and collinear ties) and the
 * sphere with every point doubled (duplicates):
 *   every input point on the inner side of, or on, every face (test_orientation);
 *   closed and consistently wound (each directed edge once, its reverse once);
 *   isused true exactly for the face vertices; face counts.
 * Build (ad hoc, from the geometry root, with the library already built):
 *   cc -std=c11 -O2 -I include tests/test_convhull.c build/libgeometry.a \
 *      build/external/robust_predicates/libpredicates_basic.a -lc++ -lm \
 *      -o test_convhull
 * Exit 0 = all pass. */

#include "convh.h"
#include "gtests.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int n_fail = 0;
#define CHECK(cond, ...) do { \
        if (!(cond)) { n_fail++; fprintf(stderr, "FAIL: " __VA_ARGS__); \
                       fprintf(stderr, "\n"); } \
    } while (0)

static unsigned long long rng = 88172645463325252ull;
static double rnd01(void)
{
    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
    return (double)(rng >> 11) * 0x1p-53;
}

static int edge_cmp(const void *pa, const void *pb)
{
    const int *a = pa, *b = pb;
    if (a[0] != b[0]) return a[0] < b[0] ? -1 : 1;
    if (a[1] != b[1]) return a[1] < b[1] ? -1 : 1;
    return 0;
}

/* Hull of P with the checks above; returns the face count (-1 if the hull failed) */
static int check_hull(const char *name, const s_points *P)
{
    bool *isused = malloc(P->N * sizeof(bool));
    int *faces = NULL, Nf = 0;
    int ret = quickhull_3d(P, isused, &faces, &Nf);
    CHECK(ret == 1, "%s: quickhull_3d returned %d", name, ret);
    if (ret != 1) { free(isused); return -1; }

    /* every point on the inner side or on every face */
    int n_out = 0;
    for (int f = 0; f < Nf; f++) {
        s_point v[3] = { P->p[faces[f*3+0]], P->p[faces[f*3+1]], P->p[faces[f*3+2]] };
        for (int i = 0; i < P->N; i++)
            if (test_orientation(v, P->p[i]) < 0) n_out++;
    }
    CHECK(n_out == 0, "%s: %d point-face pairs on the outer side", name, n_out);

    /* closed, consistently wound: directed edges distinct, each with its reverse */
    int *edges = malloc(Nf * 3 * 2 * sizeof(int));
    for (int f = 0; f < Nf; f++)
        for (int k = 0; k < 3; k++) {
            edges[(f*3+k)*2+0] = faces[f*3+k];
            edges[(f*3+k)*2+1] = faces[f*3+(k+1)%3];
        }
    qsort(edges, Nf*3, 2*sizeof(int), edge_cmp);
    int n_dup = 0, n_open = 0;
    for (int e = 0; e < Nf*3; e++) {
        if (e > 0 && !edge_cmp(edges + 2*e, edges + 2*(e-1))) n_dup++;
        int rev[2] = { edges[2*e+1], edges[2*e] };
        if (!bsearch(rev, edges, Nf*3, 2*sizeof(int), edge_cmp)) n_open++;
    }
    CHECK(n_dup == 0 && n_open == 0, "%s: %d repeated and %d unmatched directed edges",
          name, n_dup, n_open);

    /* isused == is a face vertex */
    bool *on_face = calloc(P->N, sizeof(bool));
    for (int j = 0; j < Nf*3; j++) on_face[faces[j]] = true;
    int n_bad = 0;
    for (int i = 0; i < P->N; i++) if (isused[i] != on_face[i]) n_bad++;
    CHECK(n_bad == 0, "%s: isused differs from the face vertices at %d points", name, n_bad);

    free(on_face); free(edges); free(faces); free(isused);
    return Nf;
}

int main(void)
{
    /* random sphere: every point is a hull vertex, so Nf = 2N - 4 */
    int N = 2000;
    s_points S = { .N = N, .p = malloc(N * sizeof(s_point)) };
    for (int i = 0; i < N; i++) {
        double z = 2*rnd01() - 1, t = 6.283185307179586 * rnd01(), r = sqrt(1 - z*z);
        S.p[i] = (s_point){{{ r*cos(t), r*sin(t), z }}};
    }
    int Nf_sphere = check_hull("sphere", &S);
    CHECK(Nf_sphere == 2*N - 4, "sphere: Nf %d, expected %d", Nf_sphere, 2*N - 4);

    /* the same sphere with every point doubled: same hull size */
    s_points D = { .N = 2*N, .p = malloc(2*N * sizeof(s_point)) };
    for (int i = 0; i < N; i++) D.p[2*i] = D.p[2*i+1] = S.p[i];
    int Nf_dup = check_hull("sphere x2", &D);
    CHECK(Nf_dup == Nf_sphere, "sphere x2: Nf %d, expected %d", Nf_dup, Nf_sphere);

    /* cube lattice 6^3: only the 8 corners are extreme, the rest are ties */
    s_points L = { .N = 216, .p = malloc(216 * sizeof(s_point)) };
    for (int i = 0; i < 216; i++)
        L.p[i] = (s_point){{{ i % 6, (i / 6) % 6, i / 36 }}};
    check_hull("lattice 6^3", &L);

    free(S.p); free(D.p); free(L.p);
    if (n_fail) { fprintf(stderr, "%d check(s) failed\n", n_fail); return 1; }
    printf("test_convhull: all checks passed\n");
    return 0;
}
