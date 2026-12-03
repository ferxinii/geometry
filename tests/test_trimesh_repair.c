/* Unit tests for trimesh_repaired() -- synthetic meshes only.
 * Build (ad hoc, from the geometry root, with the library already built):
 *   cc -std=c11 -O2 -I include tests/test_trimesh_repair.c <libgeometry.a> \
 *      <librobust_predicates libs> -lc++ -lm -o test_trimesh_repair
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

static double min_q(const s_trimesh *m)
{
    double qmin = 1e300;
    for (int i = 0; i < m->Nf; i++) {
        const int *f = &m->faces[i*3];
        double L2max = 0.0;
        for (int j = 0; j < 3; j++) {
            s_point a = m->points.p[f[(j+1)%3]], b = m->points.p[f[(j+2)%3]];
            double dx=a.x-b.x, dy=a.y-b.y, dz=a.z-b.z;
            double l2 = dx*dx+dy*dy+dz*dz;
            if (l2 > L2max) L2max = l2;
        }
        s_point p0=m->points.p[f[0]], p1=m->points.p[f[1]], p2=m->points.p[f[2]];
        double ux=p1.x-p0.x, uy=p1.y-p0.y, uz=p1.z-p0.z;
        double vx=p2.x-p0.x, vy=p2.y-p0.y, vz=p2.z-p0.z;
        double nx=uy*vz-uz*vy, ny=uz*vx-ux*vz, nz=ux*vy-uy*vx;
        double q = sqrt(nx*nx+ny*ny+nz*nz) / L2max;
        if (q < qmin) qmin = q;
    }
    return qmin;
}

/* regular octahedron */
static s_trimesh make_octa(void)
{
    s_point p[6] = { {{{ 1,0,0}}}, {{{-1,0,0}}}, {{{0, 1,0}}},
                     {{{0,-1,0}}}, {{{0,0, 1}}}, {{{0,0,-1}}} };
    int f[8*3] = { 0,2,4, 2,1,4, 1,3,4, 3,0,4,
                   2,0,5, 1,2,5, 3,1,5, 0,3,5 };
    return trimesh_from_arrays(p, 6, f, 8);
}

/* octahedron with vertex 0 split into a blade pair (0,6) at distance eps:
 * two blade faces (0,2,6) and (3,0,6) seam the split. */
static s_trimesh make_octa_blade(double eps)
{
    s_point p[7] = { {{{ 1,0,0}}}, {{{-1,0,0}}}, {{{0, 1,0}}},
                     {{{0,-1,0}}}, {{{0,0, 1}}}, {{{0,0,-1}}},
                     {{{ 1,0,0}}} };
    p[6].z = eps;
    int f[10*3] = { 6,2,4, 2,1,4, 1,3,4, 3,6,4,
                    2,0,5, 1,2,5, 3,1,5, 0,3,5,
                    0,2,6, 3,0,6 };
    return trimesh_from_arrays(p, 7, f, 10);
}

/* triangular bipyramid whose equatorial edge (0,1) is tiny: its two incident
 * faces are blades, but collapsing (0,1) violates the link condition (vertex 2
 * is a common neighbour besides the two apexes). */
static s_trimesh make_bipyramid_pinch(double eps)
{
    s_point p[5] = { {{{0,0,0}}}, {{{0,0,0}}}, {{{1,0,0}}},
                     {{{0.4, 0.3,  0.35}}}, {{{0.4, 0.3, -0.35}}} };
    p[1].y = eps;
    int f[6*3] = { 0,1,3, 1,2,3, 2,0,3,
                   1,0,4, 2,1,4, 0,2,4 };
    return trimesh_from_arrays(p, 5, f, 6);
}

int main(void)
{
    s_trimesh_repair_stats st;

    /* 1. clean mesh: strict no-op */
    {
        s_trimesh m = make_octa();
        CHECK(trimesh_is_valid(&m), "octa constructor");
        s_trimesh r = trimesh_repaired(&m, NULL, &st);
        CHECK(trimesh_is_valid(&r), "no-op: output valid");
        CHECK(st.n_collapses == 0 && st.n_unfixable == 0,
              "no-op: stats zero (collapses=%d unfixable=%d)",
              st.n_collapses, st.n_unfixable);
        CHECK(r.Nf == m.Nf && r.points.N == m.points.N,
              "no-op: same sizes (%d/%d faces, %d/%d verts)",
              r.Nf, m.Nf, r.points.N, m.points.N);
        CHECK(st.volume_drift == 0.0, "no-op: zero volume drift (%g)",
              st.volume_drift);
        free_trimesh(&m); free_trimesh(&r);
    }

    /* 2. blade pair: one collapse, back to an octahedron */
    {
        double eps = 1e-5;
        s_trimesh m = make_octa_blade(eps);
        CHECK(trimesh_is_valid(&m), "blade constructor");
        s_trimesh r = trimesh_repaired(&m, NULL, &st);
        CHECK(trimesh_is_valid(&r), "blade: output valid");
        CHECK(st.n_collapses == 1, "blade: one collapse (%d)", st.n_collapses);
        CHECK(r.Nf == 8 && r.points.N == 6,
              "blade: octahedron sizes back (%d faces, %d verts)",
              r.Nf, r.points.N);
        CHECK(min_q(&r) > 1e-3, "blade: no degenerate face left (min q %g)",
              min_q(&r));
        CHECK(st.max_displacement <= 0.5 * eps * 1.0001,
              "blade: displacement bound (%g vs %g)",
              st.max_displacement, 0.5 * eps);
        CHECK(st.volume_drift < 10.0 * eps, "blade: volume drift %g",
              st.volume_drift);
        free_trimesh(&m); free_trimesh(&r);
    }

    /* 3. pinch: the link condition must refuse, mesh unchanged */
    {
        s_trimesh m = make_bipyramid_pinch(1e-5);
        CHECK(trimesh_is_valid(&m), "pinch constructor");
        s_trimesh r = trimesh_repaired(&m, NULL, &st);
        CHECK(trimesh_is_valid(&r), "pinch: output valid");
        CHECK(st.n_collapses == 0, "pinch: no collapse applied (%d)",
              st.n_collapses);
        CHECK(st.n_unfixable > 0, "pinch: refusal reported (%d)",
              st.n_unfixable);
        CHECK(r.Nf == m.Nf && r.points.N == m.points.N,
              "pinch: mesh unchanged (%d/%d faces)", r.Nf, m.Nf);
        free_trimesh(&m); free_trimesh(&r);
    }

    /* 4. q_min = 0 disables everything */
    {
        s_trimesh m = make_octa_blade(1e-5);
        s_trimesh_repair_opts o = TRIMESH_REPAIR_DEFAULTS;
        o.q_min = 0.0;
        s_trimesh r = trimesh_repaired(&m, &o, &st);
        CHECK(trimesh_is_valid(&r) && st.n_collapses == 0 && r.Nf == m.Nf,
              "disabled: untouched");
        free_trimesh(&m); free_trimesh(&r);
    }

    if (n_fail == 0) printf("test_trimesh_repair: ALL PASS\n");
    else             printf("test_trimesh_repair: %d FAILURES\n", n_fail);
    return n_fail ? 1 : 0;
}
