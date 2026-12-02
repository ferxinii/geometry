/* Unit tests for point_in_trimesh (exact side of a point).
 *   1. octahedron: centre, near points, vertices, edge and face points (ON),
 *      the next doubles beyond a face point;
 *   2. unit cube on lattices k/8 (many rays along faces and through edges),
 *      at the origin and moved to 1e6, against the exact answer;
 *   3. two nested octahedra in one mesh (parity, not orientation).
 * Exit 0 = all pass. */

#include "trimesh.h"
#include <stdio.h>
#include <math.h>

static int n_fail = 0;
#define CHECK(cond, ...) do { \
        if (!(cond)) { n_fail++; fprintf(stderr, "FAIL: " __VA_ARGS__); \
                       fprintf(stderr, "\n"); } \
    } while (0)

static const char *nm(e_geom_test t)
{
    return t == TEST_IN ? "IN" : t == TEST_OUT ? "OUT" : t == TEST_BOUNDARY ? "ON" : "ERROR";
}

static const int octa_f[8*3] = { 0,2,4, 2,1,4, 1,3,4, 3,0,4,
                                 2,0,5, 1,2,5, 3,1,5, 0,3,5 };

static s_trimesh make_octa(double r)
{
    s_point p[6] = { {{{ r,0,0}}}, {{{-r,0,0}}}, {{{0, r,0}}},
                     {{{0,-r,0}}}, {{{0,0, r}}}, {{{0,0,-r}}} };
    return trimesh_from_arrays(p, 6, octa_f, 8);
}

static s_trimesh make_cube(double off)
{
    s_point p[8];
    for (int i = 0; i < 8; i++)
        p[i] = (s_point){ .x = off + (i & 1), .y = off + ((i >> 1) & 1), .z = off + ((i >> 2) & 1) };
    const int f[12*3] = { 0,2,1, 1,2,3,  4,5,6, 5,7,6,  0,1,4, 1,5,4,
                          2,6,3, 3,6,7,  0,4,2, 2,4,6,  1,3,5, 3,7,5 };
    return trimesh_from_arrays(p, 8, f, 12);
}

static void check(const s_trimesh *m, s_point p, e_geom_test want, const char *what)
{
    e_geom_test t = point_in_trimesh(m, p);
    CHECK(t == want, "%s: (%.17g %.17g %.17g) got %s want %s", what, p.x, p.y, p.z, nm(t), nm(want));
}

static void cube_lattice(double off)
{
    s_trimesh m = make_cube(off);
    CHECK(trimesh_is_valid(&m), "cube constructor");
    int n = 0;
    for (int i = -2; i <= 10; i++)
    for (int j = -2; j <= 10; j++)
    for (int k = -2; k <= 10; k++) {
        int c[3] = { i, j, k }, out = 0, on = 0;
        for (int a = 0; a < 3; a++) {
            if (c[a] < 0 || c[a] > 8) out = 1;
            else if (c[a] == 0 || c[a] == 8) on = 1;
        }
        s_point p = {{{ off + i / 8.0, off + j / 8.0, off + k / 8.0 }}};
        check(&m, p, out ? TEST_OUT : on ? TEST_BOUNDARY : TEST_IN, "cube lattice");
        n++;
    }
    printf("cube lattice off %g: %d points\n", off, n);
    free_trimesh(&m);
}

int main(void)
{
    /* 1. octahedron */
    s_trimesh m = make_octa(1.0);
    CHECK(trimesh_is_valid(&m), "octa constructor");
    check(&m, (s_point){{{0, 0, 0}}}, TEST_IN, "centre");
    s_point outs[4] = { {{{2,0,0}}}, {{{0.5,0.5,0.51}}}, {{{0.334,0.334,0.334}}}, {{{100,3,-7}}} };
    for (int i = 0; i < 4; i++) check(&m, outs[i], TEST_OUT, "outside");
    s_point ins[3] = { {{{0.33,0.33,0.33}}}, {{{0.9,0.03,0.03}}}, {{{0,0,0.999}}} };
    for (int i = 0; i < 3; i++) check(&m, ins[i], TEST_IN, "inside");
    for (int i = 0; i < 6; i++) check(&m, m.points.p[i], TEST_BOUNDARY, "vertex");
    check(&m, (s_point){{{0.5, 0.5, 0}}}, TEST_BOUNDARY, "edge point");
    check(&m, (s_point){{{0, -0.25, -0.75}}}, TEST_BOUNDARY, "edge point");
    s_point fp = {{{0.25, 0.25, 0.5}}};                 /* on x+y+z = 1 */
    check(&m, fp, TEST_BOUNDARY, "face point");
    check(&m, (s_point){{{0.25, 0.25, nextafter(0.5, 1)}}}, TEST_OUT, "next double out");
    check(&m, (s_point){{{0.25, 0.25, nextafter(0.5, 0)}}}, TEST_IN,  "next double in");
    free_trimesh(&m);

    /* 2. cube lattices */
    cube_lattice(0.0);
    cube_lattice(1e6);

    /* 3. nested shells: inside the inner one = outside the solid */
    s_point p[12];
    int f[16*3];
    for (int i = 0; i < 6; i++) {
        s_point b = {{{ i == 0 ? 1 : i == 1 ? -1 : 0, i == 2 ? 1 : i == 3 ? -1 : 0,
                        i == 4 ? 1 : i == 5 ? -1 : 0 }}};
        p[i]   = (s_point){ .x = 2*b.x, .y = 2*b.y, .z = 2*b.z };
        p[6+i] = b;
    }
    for (int i = 0; i < 24; i++) { f[i] = octa_f[i]; f[24+i] = octa_f[i] + 6; }
    s_trimesh nest = trimesh_from_arrays(p, 12, f, 16);
    CHECK(trimesh_is_valid(&nest), "nested constructor");
    check(&nest, (s_point){{{0, 0, 0}}}, TEST_OUT, "nested: inner void");
    check(&nest, (s_point){{{1.5, 0, 0}}}, TEST_IN, "nested: between shells");
    check(&nest, (s_point){{{0.5, 0.5, 0}}}, TEST_BOUNDARY, "nested: inner edge");
    check(&nest, (s_point){{{3, 0, 0}}}, TEST_OUT, "nested: beyond");
    free_trimesh(&nest);

    if (n_fail == 0) puts("test_point_in_trimesh: ALL PASS");
    else             printf("test_point_in_trimesh: %d FAILURES\n", n_fail);
    return n_fail != 0;
}
