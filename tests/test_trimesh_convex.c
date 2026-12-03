/* Unit tests for trimesh_is_convex().
 * Build (ad hoc, from the geometry root, with the library already built):
 *   cc -std=c11 -O2 -I include tests/test_trimesh_convex.c build/libgeometry.a \
 *      build/external/robust_predicates/libpredicates_basic.a -lc++ -lm \
 *      -o test_trimesh_convex
 * Exit 0 = all pass. */

#include "trimesh.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static int n_fail = 0;
#define CHECK(cond, ...) do { \
        if (!(cond)) { n_fail++; fprintf(stderr, "FAIL: " __VA_ARGS__); \
                       fprintf(stderr, "\n"); } \
    } while (0)

/* Axis-aligned box [o, o+s]^3 appended to (P, F); vertex i has bits x,y,z.
 * If tent_dz is finite, the top face (z = o+s) is split into 4 triangles around
 * an extra apex at its centre, raised by tent_dz (negative = dent). */
static void add_box(s_point *P, int *np, int *F, int *nf, double o, double s,
                    double tent_dz)
{
    int b = *np;
    for (int i = 0; i < 8; i++)
        P[(*np)++] = (s_point){{{ o + s*(i & 1), o + s*((i >> 1) & 1), o + s*((i >> 2) & 1) }}};
    int quads[6][4] = { {0,1,3,2}, {4,5,7,6}, {0,1,5,4}, {2,3,7,6}, {0,2,6,4}, {1,3,7,5} };
    for (int q = 0; q < 6; q++) {
        int *Q = quads[q];
        if (q == 1 && isfinite(tent_dz)) {
            int a = *np;
            P[(*np)++] = (s_point){{{ o + 0.5*s, o + 0.5*s, o + s + tent_dz }}};
            for (int e = 0; e < 4; e++) {
                F[(*nf)*3+0] = b + Q[e]; F[(*nf)*3+1] = b + Q[(e+1)%4]; F[(*nf)*3+2] = a;
                (*nf)++;
            }
            continue;
        }
        F[(*nf)*3+0] = b+Q[0]; F[(*nf)*3+1] = b+Q[1]; F[(*nf)*3+2] = b+Q[2]; (*nf)++;
        F[(*nf)*3+0] = b+Q[0]; F[(*nf)*3+1] = b+Q[2]; F[(*nf)*3+2] = b+Q[3]; (*nf)++;
    }
}

static s_trimesh build(s_point *P, int np, int *F, int nf)
{
    return trimesh_from_arrays(P, np, F, nf);
}

int main(void)
{
    s_point P[64]; int F[64*3]; int np, nf;

    /* plain cube: convex */
    np = nf = 0; add_box(P, &np, F, &nf, 0, 1, NAN);
    s_trimesh m = build(P, np, F, nf);
    CHECK(trimesh_is_valid(&m), "cube constructor");
    CHECK(trimesh_is_convex(&m), "cube should be convex");
    free_trimesh(&m);

    /* coplanar split of the top face (apex exactly on the plane): convex */
    np = nf = 0; add_box(P, &np, F, &nf, 0, 1, 0.0);
    m = build(P, np, F, nf);
    CHECK(trimesh_is_convex(&m), "coplanar-split cube should be convex");
    free_trimesh(&m);

    /* apex raised by 1e-12: still convex (tiny tent) */
    np = nf = 0; add_box(P, &np, F, &nf, 0, 1, 1e-12);
    m = build(P, np, F, nf);
    CHECK(trimesh_is_convex(&m), "1e-12 tent should be convex");
    free_trimesh(&m);

    /* apex lowered by 1e-12: non-convex (tiny dent) -- exactness check */
    np = nf = 0; add_box(P, &np, F, &nf, 0, 1, -1e-12);
    m = build(P, np, F, nf);
    CHECK(trimesh_is_valid(&m), "dent constructor");
    CHECK(!trimesh_is_convex(&m), "1e-12 dent should be NON-convex");
    free_trimesh(&m);

    /* deep dent: non-convex */
    np = nf = 0; add_box(P, &np, F, &nf, 0, 1, -0.5);
    m = build(P, np, F, nf);
    CHECK(!trimesh_is_convex(&m), "deep dent should be non-convex");
    free_trimesh(&m);

    /* two disjoint cubes: every edge convex, but 2 components -> not convex */
    np = nf = 0; add_box(P, &np, F, &nf, 0, 1, NAN); add_box(P, &np, F, &nf, 3, 1, NAN);
    m = build(P, np, F, nf);
    CHECK(trimesh_is_valid(&m), "two-cube constructor");
    CHECK(!trimesh_is_convex(&m), "two disjoint cubes should not be convex");
    free_trimesh(&m);

    /* cube with an inner cube cavity: 2 components -> not convex */
    np = nf = 0; add_box(P, &np, F, &nf, -1, 3, NAN); add_box(P, &np, F, &nf, 0, 1, NAN);
    m = build(P, np, F, nf);
    CHECK(trimesh_is_valid(&m), "nested-shell constructor");
    CHECK(!trimesh_is_convex(&m), "shell with cavity should not be convex");
    free_trimesh(&m);

    /* invalid / empty mesh */
    s_trimesh empty = trimesh_NAN;
    CHECK(!trimesh_is_convex(&empty), "empty mesh should not be convex");

    if (n_fail == 0) printf("test_trimesh_convex: ALL PASS\n");
    else printf("test_trimesh_convex: %d FAIL\n", n_fail);
    return n_fail ? 1 : 0;
}
