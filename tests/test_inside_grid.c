/* Unit tests for the inside-classification grid (trimesh_inside_grid_*).
 * The contract is point_in_trimesh_grid == point_in_trimesh for every point:
 *   1. octahedron and unit cube on lattices (the cube's lattice points lie on
 *      voxel walls and on faces), cube also moved to 1e6;
 *   2. flattened octahedron (z * 1e-9): thinner than a voxel;
 *   3. nested shells in one mesh (per-component labels);
 *   4. argv meshes, at the origin and moved to 1e6: random points in the
 *      bbox, points on and next to faces, input vertices, and random points
 *      in every labeled voxel next to a SURFACE voxel (label vs exact test).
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

static unsigned long rng = 1234;
static double U01(void)
{
    rng = rng * 6364136223846793005ul + 1442695040888963407ul;
    return (double)(rng >> 11) * 0x1p-53;
}

static const int octa_f[8*3] = { 0,2,4, 2,1,4, 1,3,4, 3,0,4,
                                 2,0,5, 1,2,5, 3,1,5, 0,3,5 };

static s_trimesh make_octa(double r, double zscale)
{
    s_point p[6] = { {{{ r,0,0}}}, {{{-r,0,0}}}, {{{0, r,0}}},
                     {{{0,-r,0}}}, {{{0,0, r*zscale}}}, {{{0,0,-r*zscale}}} };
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

static s_trimesh make_nested(void)
{
    s_point p[12];
    int f[16*3];
    for (int i = 0; i < 6; i++) {
        s_point b = {{{ i == 0 ? 1 : i == 1 ? -1 : 0, i == 2 ? 1 : i == 3 ? -1 : 0,
                        i == 4 ? 1 : i == 5 ? -1 : 0 }}};
        p[i]   = (s_point){ .x = 2*b.x, .y = 2*b.y, .z = 2*b.z };
        p[6+i] = b;
    }
    for (int i = 0; i < 24; i++) { f[i] = octa_f[i]; f[24+i] = octa_f[i] + 6; }
    return trimesh_from_arrays(p, 12, f, 16);
}

typedef struct { long n, agree, on; } s_tally;

static void ask(s_tally *t, const s_trimesh_inside_grid *g, const s_trimesh *m, s_point p)
{
    e_geom_test a = point_in_trimesh_grid(g, m, p), b = point_in_trimesh(m, p);
    t->n++;
    if (a == b && b != TEST_ERROR) t->agree++;
    else if (t->n - t->agree <= 3)
        fprintf(stderr, "  grid %d exact %d at %.17g %.17g %.17g\n", a, b, p.x, p.y, p.z);
    if (b == TEST_BOUNDARY) t->on++;
}

static void report(const char *name, const s_tally *t)
{
    CHECK(t->agree == t->n, "%s: agreement %ld/%ld", name, t->agree, t->n);
    printf("%-34s agreement %ld/%ld (%ld on the surface)\n", name, t->agree, t->n, t->on);
}

static void sweep_lattice(const char *name, const s_trimesh *m, int res,
                          double lo, double hi, int n)
{
    s_trimesh_inside_grid g;
    CHECK(trimesh_inside_grid_build(m, res, &g) == 1, "%s: grid build", name);
    s_tally t = {0};
    for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
    for (int k = 0; k < n; k++) {
        s_point q = {{{ lo + (hi-lo) * i / (n-1), lo + (hi-lo) * j / (n-1),
                        lo + (hi-lo) * k / (n-1) }}};
        ask(&t, &g, m, q);
    }
    report(name, &t);
    trimesh_inside_grid_free(&g);
}

static void cube_lattice(double off, int res)
{
    s_trimesh m = make_cube(off);
    s_trimesh_inside_grid g;
    CHECK(trimesh_inside_grid_build(&m, res, &g) == 1, "cube grid build");
    s_tally t = {0};
    for (int i = -3; i <= 19; i++)
    for (int j = -3; j <= 19; j++)
    for (int k = -3; k <= 19; k++)
        ask(&t, &g, &m, (s_point){{{ off + i / 16.0, off + j / 16.0, off + k / 16.0 }}});
    char name[64];
    snprintf(name, sizeof name, "cube off %g res %d", off, res);
    report(name, &t);
    trimesh_inside_grid_free(&g);
    free_trimesh(&m);
}

static void real_mesh(const char *fname, double off)
{
    s_trimesh m = trimesh_from_obj(fname);
    CHECK(trimesh_is_valid(&m), "obj load %s", fname);
    if (!trimesh_is_valid(&m)) return;
    for (int i = 0; i < m.points.N; i++)
        for (int a = 0; a < 3; a++) m.points.p[i].coords[a] += off;
    s_point lo = m.points.p[0], hi = lo;
    for (int i = 1; i < m.points.N; i++)
        for (int a = 0; a < 3; a++) {
            lo.coords[a] = fmin(lo.coords[a], m.points.p[i].coords[a]);
            hi.coords[a] = fmax(hi.coords[a], m.points.p[i].coords[a]);
        }
    s_trimesh_inside_grid g;
    CHECK(trimesh_inside_grid_build(&m, 128, &g) == 1, "obj grid build");
    char name[256];

    /* random points in the bbox + 5% */
    s_tally t = {0};
    for (int q = 0; q < 2000; q++) {
        s_point p;
        for (int a = 0; a < 3; a++) {
            double w = hi.coords[a] - lo.coords[a];
            p.coords[a] = lo.coords[a] - 0.05 * w + 1.1 * w * U01();
        }
        ask(&t, &g, &m, p);
    }
    snprintf(name, sizeof name, "%s off %g: uniform", fname, off);
    report(name, &t);

    /* on faces (rounded), moved off by 0 or 1e-15 .. 1e-6 of the extent */
    t = (s_tally){0};
    double ext = fmax(hi.x - lo.x, fmax(hi.y - lo.y, hi.z - lo.z));
    for (int q = 0; q < 2000; q++) {
        const int *F = &m.faces[3 * (int)(U01() * m.Nf)];
        s_point A = m.points.p[F[0]], B = m.points.p[F[1]], C = m.points.p[F[2]];
        double u = U01(), v = U01();
        if (u + v > 1) { u = 1 - u; v = 1 - v; }
        double dep = (q % 3 == 0) ? 0 : pow(10, -15 + 9 * U01()) * ext * (q & 1 ? 1 : -1);
        s_point n = {{{ (B.y-A.y)*(C.z-A.z) - (B.z-A.z)*(C.y-A.y),
                        (B.z-A.z)*(C.x-A.x) - (B.x-A.x)*(C.z-A.z),
                        (B.x-A.x)*(C.y-A.y) - (B.y-A.y)*(C.x-A.x) }}};
        double nn = sqrt(n.x*n.x + n.y*n.y + n.z*n.z);
        s_point p;
        for (int a = 0; a < 3; a++)
            p.coords[a] = A.coords[a] + u * (B.coords[a] - A.coords[a]) +
                          v * (C.coords[a] - A.coords[a]) + dep * n.coords[a] / nn;
        ask(&t, &g, &m, p);
    }
    for (int i = 0; i < m.points.N; i += 1 + m.points.N / 500) ask(&t, &g, &m, m.points.p[i]);
    snprintf(name, sizeof name, "%s off %g: near faces", fname, off);
    report(name, &t);

    /* labeled voxels next to a SURFACE voxel: label vs exact test */
    t = (s_tally){0};
    long cand = 0;
    for (int k = 1; k < g.nz - 1; k++)
    for (int j = 1; j < g.ny - 1; j++)
    for (int i = 1; i < g.nx - 1; i++) {
        size_t id = (size_t)i + (size_t)g.nx * ((size_t)j + (size_t)g.ny * k);
        if (g.label[id] == 2) continue;
        int adj = 0;
        for (int d = 0; d < 3 && !adj; d++)
            for (int s = -1; s <= 1; s += 2) {
                int v[3] = { i, j, k };
                v[d] += s;
                if (g.label[(size_t)v[0] + (size_t)g.nx * ((size_t)v[1] + (size_t)g.ny * v[2])] == 2) adj = 1;
            }
        if (!adj || (cand++ % 40) != 0) continue;
        s_point p = {{{ g.origin.x + (i + U01()) * g.cell, g.origin.y + (j + U01()) * g.cell,
                        g.origin.z + (k + U01()) * g.cell }}};
        e_geom_test want = g.label[id] == 1 ? TEST_IN : TEST_OUT;
        e_geom_test b = point_in_trimesh(&m, p);
        t.n++;
        if (b == want) t.agree++;
        else if (t.n - t.agree <= 3)
            fprintf(stderr, "  voxel %d %d %d label %d exact %d\n", i, j, k, g.label[id], b);
    }
    snprintf(name, sizeof name, "%s off %g: voxel labels", fname, off);
    report(name, &t);

    trimesh_inside_grid_free(&g);
    free_trimesh(&m);
}

int main(int argc, char **argv)
{
    s_trimesh octa = make_octa(1.0, 1.0);
    CHECK(trimesh_is_valid(&octa), "octa constructor");
    sweep_lattice("octa", &octa, 64, -1.4, 1.4, 29);
    free_trimesh(&octa);

    cube_lattice(0.0, 8);
    cube_lattice(0.0, 13);
    cube_lattice(1e6, 8);

    s_trimesh slab = make_octa(1.0, 1e-9);
    CHECK(trimesh_is_valid(&slab), "slab constructor");
    if (trimesh_is_valid(&slab)) sweep_lattice("slab_1e-9", &slab, 64, -1.2, 1.2, 25);
    free_trimesh(&slab);

    s_trimesh nest = make_nested();
    CHECK(trimesh_is_valid(&nest), "nested constructor");
    if (trimesh_is_valid(&nest)) sweep_lattice("nested", &nest, 64, -2.5, 2.5, 29);
    free_trimesh(&nest);

    for (int i = 1; i < argc; i++) {
        real_mesh(argv[i], 0.0);
        real_mesh(argv[i], 1e6);
    }

    if (n_fail == 0) puts("test_inside_grid: ALL PASS");
    else             printf("test_inside_grid: %d FAILURES\n", n_fail);
    return n_fail != 0;
}
