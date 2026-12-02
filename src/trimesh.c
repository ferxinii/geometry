#include "trimesh.h"
#include "gtests.h"
#include "hash.h"
#include "dynarray.h"
#include "predicates_basic.h"
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <stdbool.h>


/* -----------------------------------------------------------------------
 * Internal hash helpers (edge keys are sorted int[2] pairs)
 * ----------------------------------------------------------------------- */

static size_t mix64(uint64_t x)
{
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return (size_t)x;
}

static size_t hash_fun_edge(const void *key)
{
    const int *v = key;
    uint64_t h = ((uint64_t)(unsigned)v[0] * 73856093u) ^
                 ((uint64_t)(unsigned)v[1] * 19349663u);
    return mix64(h);
}

static bool hash_eq_edge(const void *k1, const void *k2)
{
    const int *a = k1, *b = k2;
    return a[0] == b[0] && a[1] == b[1];
}


/* -----------------------------------------------------------------------
 * trimesh_is_valid / free / copy
 * ----------------------------------------------------------------------- */

bool trimesh_is_valid(const s_trimesh *m)
{
    return m->points.p != NULL && m->points.N > 0 &&
           m->Nf > 0 &&
           m->faces     != NULL &&
           m->fnormals  != NULL &&
           m->adjacency != NULL;
}

bool trimesh_is_convex(const s_trimesh *m)
{
    if (!trimesh_is_valid(m)) return false;
    const int Nf = m->Nf;

    /* 1. Exactly one connected component (BFS over face adjacency). */
    bool *seen  = calloc((size_t)Nf, sizeof(bool));
    int  *queue = malloc(sizeof(int) * (size_t)Nf);
    if (!seen || !queue) { free(seen); free(queue); return false; }
    int qh = 0, qt = 0;
    seen[0] = true; queue[qt++] = 0;
    while (qh < qt) {
        int f = queue[qh++];
        for (int j = 0; j < 3; j++) {
            int g = m->adjacency[f*3 + j];
            if (g < 0 || g >= Nf) { free(seen); free(queue); return false; }
            if (!seen[g]) { seen[g] = true; queue[qt++] = g; }
        }
    }
    free(seen); free(queue);
    if (qt != Nf) return false;

    /* 2. Every edge locally convex. orient3d(a,b,c,d) > 0 iff d lies on the side
     * OPPOSITE the normal (b-a)x(c-a), i.e. inside for an outward face; so the
     * neighbour's far vertex must give >= 0 (0 = coplanar, allowed). Exact
     * predicate on the stored coordinates. Each edge is checked once (f < g). */
    for (int f = 0; f < Nf; f++) {
        const int *F = &m->faces[f*3];
        s_point tri[3] = { m->points.p[F[0]], m->points.p[F[1]], m->points.p[F[2]] };
        for (int j = 0; j < 3; j++) {
            int g = m->adjacency[f*3 + j];
            if (g < f) continue;
            int va = F[(j+1)%3], vb = F[(j+2)%3];
            const int *G = &m->faces[g*3];
            int d = -1;
            for (int k = 0; k < 3; k++)
                if (G[k] != va && G[k] != vb) { d = G[k]; break; }
            if (d < 0) return false;   /* corrupted adjacency */
            if (test_orientation(tri, m->points.p[d]) < 0) return false;
        }
    }
    return true;
}

void free_trimesh(s_trimesh *m)
{
    free_points(&m->points);
    free(m->faces);
    free(m->fnormals);
    free(m->adjacency);
    memset(m, 0, sizeof(s_trimesh));
}

s_trimesh copy_trimesh(const s_trimesh *m)
{
    if (!trimesh_is_valid(m)) return trimesh_NAN;

    s_trimesh out = trimesh_NAN;
    out.points = copy_points(&m->points);
    if (!out.points.p) return trimesh_NAN;

    out.Nf = m->Nf;

    out.faces = malloc(sizeof(int) * m->Nf * 3);
    if (!out.faces) goto fail;
    memcpy(out.faces, m->faces, sizeof(int) * m->Nf * 3);

    out.fnormals = malloc(sizeof(s_point) * m->Nf);
    if (!out.fnormals) goto fail;
    memcpy(out.fnormals, m->fnormals, sizeof(s_point) * m->Nf);

    out.adjacency = malloc(sizeof(int) * m->Nf * 3);
    if (!out.adjacency) goto fail;
    memcpy(out.adjacency, m->adjacency, sizeof(int) * m->Nf * 3);

    return out;

fail:
    free_trimesh(&out);
    return trimesh_NAN;
}


/* -----------------------------------------------------------------------
 * trimesh_volume
 * ----------------------------------------------------------------------- */

double volume_trimesh(const s_trimesh *m)
{
    s_point c = point_average(&m->points);
    double V = 0.0;
    for (int i = 0; i < m->Nf; i++) {
        s_point v0 = subtract_points(m->points.p[m->faces[i*3+0]], c);
        s_point v1 = subtract_points(m->points.p[m->faces[i*3+1]], c);
        s_point v2 = subtract_points(m->points.p[m->faces[i*3+2]], c);
        V += dot_prod(v0, cross_prod(v1, v2));
    }
    return V / 6.0;
}


/* -----------------------------------------------------------------------
 * trimesh_from_arrays
 * ----------------------------------------------------------------------- */

typedef struct {
    int face;
    int local_edge;
    int count;   /* 0 = empty, 1 = one face seen, 2 = both faces seen */
} s_edge_entry;

s_trimesh trimesh_from_arrays(const s_point *points, int N_points,
                              const int *faces, int N_faces)
{
    if (!points || N_points <= 0 || !faces || N_faces <= 0)
        return trimesh_NAN;

    s_trimesh m = trimesh_NAN;

    /* 1. Copy points */
    m.points.N = N_points;
    m.points.p = malloc(sizeof(s_point) * N_points);
    if (!m.points.p) return trimesh_NAN;
    memcpy(m.points.p, points, sizeof(s_point) * N_points);

    /* 2. Copy faces */
    m.Nf = N_faces;
    m.faces = malloc(sizeof(int) * N_faces * 3);
    if (!m.faces) goto fail;
    memcpy(m.faces, faces, sizeof(int) * N_faces * 3);

    /* 3. Per-face normals: n = cross(B-A, C-A) */
    m.fnormals = malloc(sizeof(s_point) * N_faces);
    if (!m.fnormals) goto fail;
    for (int i = 0; i < N_faces; i++) {
        s_point A = m.points.p[m.faces[i*3+0]];
        s_point B = m.points.p[m.faces[i*3+1]];
        s_point C = m.points.p[m.faces[i*3+2]];
        m.fnormals[i] = cross_prod(subtract_points(B, A), subtract_points(C, A));
    }

    /* 4. Build adjacency via edge hash */
    m.adjacency = malloc(sizeof(int) * N_faces * 3);
    if (!m.adjacency) goto fail;
    for (int i = 0; i < N_faces * 3; i++) m.adjacency[i] = -1;

    s_hash_table ht;
    if (!hash_init(&ht, sizeof(int)*2, sizeof(s_edge_entry),
                   (size_t)N_faces * 4, (size_t)N_faces * 3,
                   hash_fun_edge, hash_eq_edge, NULL))
        goto fail;

    bool adj_ok = true;
    for (int i = 0; i < N_faces && adj_ok; i++) {
        for (int j = 0; j < 3 && adj_ok; j++) {
            /* local edge j connects (j+1)%3 and (j+2)%3 */
            int va = m.faces[i*3 + (j+1)%3];
            int vb = m.faces[i*3 + (j+2)%3];
            int key[2] = { va < vb ? va : vb, va < vb ? vb : va };

            s_edge_entry *e = hash_get_or_create(&ht, key);
            if (!e) { adj_ok = false; break; }

            if (e->count == 0) {
                e->face = i; e->local_edge = j; e->count = 1;
            } else if (e->count == 1) {
                m.adjacency[i*3 + j]                        = e->face;
                m.adjacency[e->face*3 + e->local_edge]      = i;
                e->count = 2;
            } else {
                fprintf(stderr, "trimesh_from_arrays: non-manifold edge (%d,%d).\n", va, vb);
                adj_ok = false;
            }
        }
    }
    hash_free(&ht);
    if (!adj_ok) goto fail;

    /* Validate: every edge must have exactly 2 incident faces (closed mesh) */
    for (int i = 0; i < N_faces * 3; i++) {
        if (m.adjacency[i] == -1) {
            fprintf(stderr, "trimesh_from_arrays: boundary edge on face %d local %d "
                    "(mesh not closed).\n", i / 3, i % 3);
            goto fail;
        }
    }

    /* 5. BFS to propagate consistent winding across the mesh.
     *
     * For a consistently oriented mesh adjacent faces always traverse their
     * shared edge in OPPOSITE directions.  If we find a neighbour that
     * traverses the shared edge in the SAME direction as the current face,
     * we flip it (swap vertex positions 1<->2, negate normal, swap adjacency
     * entries 1<->2 to keep the adjacency table correct after the flip).
     */
    {
        bool *visited = calloc((size_t)N_faces, sizeof(bool));
        int  *queue   = malloc(sizeof(int) * (size_t)N_faces);
        if (!visited || !queue) { free(visited); free(queue); goto fail; }

        for (int start = 0; start < N_faces; start++) {
            if (visited[start]) continue;

            int qhead = 0, qtail = 0;
            visited[start] = true;
            queue[qtail++] = start;

            while (qhead < qtail) {
                int fi = queue[qhead++];
                for (int j = 0; j < 3; j++) {
                    int nbr = m.adjacency[fi*3 + j];
                    if (visited[nbr]) continue;
                    visited[nbr] = true;

                    /* Directed edge of fi at local j: va -> vb */
                    int va = m.faces[fi*3 + (j+1)%3];
                    int vb = m.faces[fi*3 + (j+2)%3];

                    /* Find which local edge of nbr is this shared edge */
                    int k = -1;
                    for (int kk = 0; kk < 3; kk++) {
                        int ea = m.faces[nbr*3 + (kk+1)%3];
                        int eb = m.faces[nbr*3 + (kk+2)%3];
                        if ((ea == va && eb == vb) || (ea == vb && eb == va))
                            { k = kk; break; }
                    }
                    /* k == -1 would mean corrupted adjacency; can't happen here */

                    int ea = m.faces[nbr*3 + (k+1)%3];
                    int eb = m.faces[nbr*3 + (k+2)%3];

                    if (ea == va && eb == vb) {
                        /* Same direction -> flip neighbour */
                        int tmp;
                        tmp = m.faces[nbr*3+1];
                        m.faces[nbr*3+1] = m.faces[nbr*3+2];
                        m.faces[nbr*3+2] = tmp;

                        m.fnormals[nbr] = scale_point(m.fnormals[nbr], -1.0);

                        /* Swapping vertex positions 1<->2 also swaps local edges 1<->2
                         * (local edge k is opposite vertex at position k), so the
                         * adjacency entries for positions 1 and 2 must be swapped. */
                        tmp = m.adjacency[nbr*3+1];
                        m.adjacency[nbr*3+1] = m.adjacency[nbr*3+2];
                        m.adjacency[nbr*3+2] = tmp;
                    }

                    queue[qtail++] = nbr;
                }
            }
        }
        free(visited);
        free(queue);
    }

    /* 6. Global orientation via divergence-theorem signed volume.
     *
     * V = (1/6) sum_i dot(v0_i, cross(v1_i, v2_i))
     *
     * Vertices are shifted by the mesh centroid before summing to reduce
     * floating-point cancellation for meshes far from the origin.
     * V < 0 means normals point inward; flip the entire mesh.
     */
    {
        s_point c = point_average(&m.points);
        double V = 0.0;
        for (int i = 0; i < N_faces; i++) {
            s_point v0 = subtract_points(m.points.p[m.faces[i*3+0]], c);
            s_point v1 = subtract_points(m.points.p[m.faces[i*3+1]], c);
            s_point v2 = subtract_points(m.points.p[m.faces[i*3+2]], c);
            V += dot_prod(v0, cross_prod(v1, v2));
        }
        V /= 6.0;

        if (V < 0.0) {
            for (int i = 0; i < N_faces; i++) {
                int tmp = m.faces[i*3+1];
                m.faces[i*3+1] = m.faces[i*3+2];
                m.faces[i*3+2] = tmp;

                m.fnormals[i] = scale_point(m.fnormals[i], -1.0);

                tmp = m.adjacency[i*3+1];
                m.adjacency[i*3+1] = m.adjacency[i*3+2];
                m.adjacency[i*3+2] = tmp;
            }
        }
    }

    return m;

fail:
    free_trimesh(&m);
    return trimesh_NAN;
}


/* -----------------------------------------------------------------------
 * trimesh_from_obj
 * ----------------------------------------------------------------------- */

s_trimesh trimesh_from_obj(const char *fname)
{
    FILE *f = fopen(fname, "r");
    if (!f) {
        fprintf(stderr, "trimesh_from_obj: cannot open '%s'\n", fname);
        return trimesh_NAN;
    }

    s_dynarray dverts = dynarray_initialize(sizeof(s_point),    256);
    s_dynarray dfaces = dynarray_initialize(3 * sizeof(int),    512);
    if (!dverts.items || !dfaces.items) goto fail;

    char line[1024];
    int lineno = 0;
    while (fgets(line, sizeof(line), f)) {
        lineno++;

        if (line[0] == 'v' && (line[1] == ' ' || line[1] == '\t')) {
            /* Vertex position */
            double x, y, z;
            if (sscanf(line + 1, "%lf %lf %lf", &x, &y, &z) != 3) {
                fprintf(stderr, "trimesh_from_obj: bad vertex on line %d\n", lineno);
                goto fail;
            }
            s_point v = {.x=x, .y=y, .z=z};
            if (!dynarray_push(&dverts, &v)) goto fail;

        } else if (line[0] == 'f' && (line[1] == ' ' || line[1] == '\t')) {
            /* Face: parse vertex indices, handling v, v/vt, v/vt/vn, v//vn */
            const char *p = line + 1;
            int idx[4], n = 0;
            while (n < 4) {
                while (*p == ' ' || *p == '\t') p++;
                if (*p == '\n' || *p == '\r' || *p == '\0') break;
                int vi;
                if (sscanf(p, "%d", &vi) != 1) break;
                idx[n++] = vi > 0 ? vi - 1 : (int)dverts.N + vi;   /* 1-indexed, negative OK */
                while (*p && *p != ' ' && *p != '\t' && *p != '\n' && *p != '\r') p++;
            }
            if (n < 3) {
                fprintf(stderr, "trimesh_from_obj: degenerate face on line %d\n", lineno);
                goto fail;
            }
            /* Fan triangulation: (0,1,2), (0,2,3), ... */
            for (int t = 1; t < n - 1; t++) {
                int tri[3] = {idx[0], idx[t], idx[t+1]};
                if (!dynarray_push(&dfaces, tri)) goto fail;
            }
        }
        /* All other lines (vn, vt, #, g, s, mtllib, usemtl, ...) are ignored */
    }
    fclose(f);
    f = NULL;

    if (dverts.N == 0 || dfaces.N == 0) {
        fprintf(stderr, "trimesh_from_obj: no geometry found in '%s'\n", fname);
        goto fail;
    }

    s_trimesh m = trimesh_from_arrays(dverts.items, (int)dverts.N,
                                      dfaces.items,  (int)dfaces.N);
    dynarray_free(&dverts);
    dynarray_free(&dfaces);
    return m;

fail:
    if (f) fclose(f);
    dynarray_free(&dverts);
    dynarray_free(&dfaces);
    return trimesh_NAN;
}


/* -----------------------------------------------------------------------
 * exact inside test (see trimesh.h)
 * ----------------------------------------------------------------------- */

static inline int pit_o3(s_point a, s_point b, s_point c, s_point d)
{
    return orient3d(a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z, d.x, d.y, d.z);
}

static inline int pit_o2(s_point a, s_point b, s_point c, int i, int j)
{
    return orient2d(a.coords[i], a.coords[j], b.coords[i], b.coords[j],
                    c.coords[i], c.coords[j]);
}

/* abc collinear (zero area), exact */
static bool pit_collinear(s_point a, s_point b, s_point c)
{
    return !pit_o2(a, b, c, 1, 2) && !pit_o2(a, b, c, 2, 0) && !pit_o2(a, b, c, 0, 1);
}

/* p coplanar with abc: is p in the closed triangle? Exact, through the first
 * coordinate projection in which abc has nonzero area (an affine bijection of
 * the plane). A collinear abc contains nothing (its points lie on the edges of
 * the neighbouring faces). */
static bool pit_in_triangle(s_point a, s_point b, s_point c, s_point p)
{
    for (int ax = 0; ax < 3; ax++) {
        int i = (ax + 1) % 3, j = (ax + 2) % 3;
        int s = pit_o2(a, b, c, i, j);
        if (!s) continue;
        return pit_o2(a, b, p, i, j) != -s && pit_o2(b, c, p, i, j) != -s &&
               pit_o2(c, a, p, i, j) != -s;
    }
    return false;
}

/* Segment pq against triangle abc; sp = orient3d(a,b,c,p); p is not on the
 * closed triangle. 1: pq crosses its interior; 0: misses it; -1: degenerate
 * (q on the plane, or pq through an edge or a vertex). Exact. */
static int pit_cross(s_point a, s_point b, s_point c, s_point p, s_point q, int sp)
{
    int sq = pit_o3(a, b, c, q);
    if (sq == 0) return pit_collinear(a, b, c) ? 0 : -1;
    if (sp == 0 || sp == sq) return 0;   /* sp == 0: pq meets the plane only at p */
    int t1 = pit_o3(p, q, a, b), t2 = pit_o3(p, q, b, c), t3 = pit_o3(p, q, c, a);
    if (t1 != 0 && t1 == t2 && t2 == t3) return 1;
    if ((t1 > 0 || t2 > 0 || t3 > 0) && (t1 < 0 || t2 < 0 || t3 < 0)) return 0;
    return -1;
}

/* Fixed list of ray directions: one coordinate +-1, the other two from the
 * fractional parts of multiples of sqrt(2)-1 and sqrt(3)-1 (no rational
 * ratios, so no three of them are coplanar on ordinary inputs). */
#define PIT_NDIR 32
static s_point pit_direction(int k, int *ax)
{
    double u = fmod((k + 1) * 0.41421356237309515, 1.0) * 2.0 - 1.0;
    double v = fmod((k + 1) * 0.73205080756887719, 1.0) * 2.0 - 1.0;
    double s = (k & 1) ? -1.0 : 1.0;
    *ax = (k / 2) % 3;
    s_point d;
    d.coords[*ax] = s;
    d.coords[(*ax + 1) % 3] = u;
    d.coords[(*ax + 2) % 3] = v;
    return d;
}

static void pit_bbox(const s_trimesh *m, s_point *lo, s_point *hi)
{
    *lo = *hi = m->points.p[0];
    for (int i = 1; i < m->points.N; i++)
        for (int a = 0; a < 3; a++) {
            double x = m->points.p[i].coords[a];
            if (x < lo->coords[a]) lo->coords[a] = x;
            if (x > hi->coords[a]) hi->coords[a] = x;
        }
}

static bool pit_outside_box(s_point p, s_point lo, s_point hi)
{
    for (int a = 0; a < 3; a++)
        if (p.coords[a] < lo.coords[a] || p.coords[a] > hi.coords[a]) return true;
    return false;
}

/* q = p + L d with q outside the bbox (checked exactly), so q is outside. */
static bool pit_far_point(s_point p, int k, s_point lo, s_point hi, s_point *q)
{
    int ax;
    s_point d = pit_direction(k, &ax);
    double L = 2.0 * (hi.coords[ax] - lo.coords[ax]) + 1.0;
    for (int it = 0; it < 64; it++, L *= 2.0) {
        for (int a = 0; a < 3; a++) q->coords[a] = p.coords[a] + L * d.coords[a];
        double x = q->coords[ax];
        if (!isfinite(x)) return false;
        if (x < lo.coords[ax] || x > hi.coords[ax]) return true;
    }
    return false;
}

e_geom_test point_in_trimesh(const s_trimesh *m, s_point p)
{
    if (!trimesh_is_valid(m)) return TEST_ERROR;
    s_point lo, hi;
    pit_bbox(m, &lo, &hi);
    if (pit_outside_box(p, lo, hi)) return TEST_OUT;

    bool on_checked = false;
    for (int k = 0; k < PIT_NDIR; k++) {
        s_point q;
        if (!pit_far_point(p, k, lo, hi, &q)) continue;
        int cnt = 0;
        bool deg = false;
        for (int f = 0; f < m->Nf; f++) {
            const int *F = &m->faces[3*f];
            s_point a = m->points.p[F[0]], b = m->points.p[F[1]], c = m->points.p[F[2]];
            int sp = pit_o3(a, b, c, p);
            if (!on_checked && sp == 0 && pit_in_triangle(a, b, c, p)) return TEST_BOUNDARY;
            if (deg) continue;   /* the first pass still finishes the ON check */
            int r = pit_cross(a, b, c, p, q, sp);
            if (r < 0) { deg = true; if (on_checked) break; }
            else cnt += r;
        }
        on_checked = true;
        if (!deg) return (cnt & 1) ? TEST_IN : TEST_OUT;
    }
    if (!on_checked) {
        for (int f = 0; f < m->Nf; f++) {
            const int *F = &m->faces[3*f];
            s_point a = m->points.p[F[0]], b = m->points.p[F[1]], c = m->points.p[F[2]];
            if (pit_o3(a, b, c, p) == 0 && pit_in_triangle(a, b, c, p)) return TEST_BOUNDARY;
        }
    }
    fprintf(stderr, "point_in_trimesh: every ray of the direction list meets an edge "
            "or a vertex (p = %.17g %.17g %.17g)\n", p.x, p.y, p.z);
    return TEST_ERROR;
}


/* -----------------------------------------------------------------------
 * inside-classification grid (see trimesh.h)
 * ----------------------------------------------------------------------- */

#define IG_OUT     0
#define IG_IN      1
#define IG_SURF    2
#define IG_UNKNOWN 3

/* Target points in a voxel, in voxel units from its centre (all inside it). */
#define IG_NTARGET 8
static const double ig_target[IG_NTARGET][3] = {
    { 0.0, 0.0, 0.0 },        { 0.311, -0.273, 0.193 }, { -0.237, 0.171, -0.293 },
    { 0.137, 0.371, -0.113 }, { -0.411, -0.071, 0.233 }, { 0.197, -0.431, -0.373 },
    { -0.113, 0.293, 0.417 }, { 0.433, 0.117, -0.457 } };

/* Triangle-box overlap, separating axis test (13 axes). Box centred at c with
 * half edge h. Projections onto any axis vector are a valid separation test,
 * so the rounded axes only need the projections bounded: an error of at most
 * ulp(M) + 1e-12 h per coordinate (M = largest coordinate of the grid, at
 * most 1e4 voxels per axis), which the caller adds to h. A box that the
 * triangle touches is never reported as separate. */
static int ig_tri_box_overlap(s_point c, double h, s_point va, s_point vb, s_point vc)
{
    const double v0[3] = { va.x - c.x, va.y - c.y, va.z - c.z };
    const double v1[3] = { vb.x - c.x, vb.y - c.y, vb.z - c.z };
    const double v2[3] = { vc.x - c.x, vc.y - c.y, vc.z - c.z };
    const double e0[3] = { v1[0]-v0[0], v1[1]-v0[1], v1[2]-v0[2] };
    const double e1[3] = { v2[0]-v1[0], v2[1]-v1[1], v2[2]-v1[2] };
    const double e2[3] = { v0[0]-v2[0], v0[1]-v2[1], v0[2]-v2[2] };

    /* ties count as overlap */
#define IG_AXIS3(a0, a1, a2) do { \
        double _p0 = (a0)*v0[0] + (a1)*v0[1] + (a2)*v0[2]; \
        double _p1 = (a0)*v1[0] + (a1)*v1[1] + (a2)*v1[2]; \
        double _p2 = (a0)*v2[0] + (a1)*v2[1] + (a2)*v2[2]; \
        double _mn = fmin(_p0, fmin(_p1, _p2)), _mx = fmax(_p0, fmax(_p1, _p2)); \
        double _r  = h * (fabs(a0) + fabs(a1) + fabs(a2)); \
        if (_mn > _r || _mx < -_r) return 0; \
    } while (0)

    /* 3 box axes */
    IG_AXIS3(1.0, 0.0, 0.0);
    IG_AXIS3(0.0, 1.0, 0.0);
    IG_AXIS3(0.0, 0.0, 1.0);
    /* 9 axes e_i x unit_j */
    IG_AXIS3(0.0, -e0[2],  e0[1]);
    IG_AXIS3( e0[2], 0.0, -e0[0]);
    IG_AXIS3(-e0[1],  e0[0], 0.0);
    IG_AXIS3(0.0, -e1[2],  e1[1]);
    IG_AXIS3( e1[2], 0.0, -e1[0]);
    IG_AXIS3(-e1[1],  e1[0], 0.0);
    IG_AXIS3(0.0, -e2[2],  e2[1]);
    IG_AXIS3( e2[2], 0.0, -e2[0]);
    IG_AXIS3(-e2[1],  e2[0], 0.0);
    /* triangle normal; all three vertices projected, since the rounded normal
     * is not exactly normal to a thin triangle */
    IG_AXIS3(e0[1]*e1[2] - e0[2]*e1[1], e0[2]*e1[0] - e0[0]*e1[2],
             e0[0]*e1[1] - e0[1]*e1[0]);
#undef IG_AXIS3
    return 1;
}

static inline size_t ig_idx(const s_trimesh_inside_grid *g, int i, int j, int k)
{ return (size_t)i + (size_t)g->nx * ((size_t)j + (size_t)g->ny * (size_t)k); }

static inline s_point ig_point(const s_trimesh_inside_grid *g, const int v[3], const double t[3])
{
    s_point p;
    for (int a = 0; a < 3; a++)
        p.coords[a] = g->origin.coords[a] + (v[a] + 0.5 + t[a]) * g->cell;
    return p;
}

static inline int ig_surf_rank(const s_trimesh_inside_grid *g, size_t id)
{
    size_t w = id >> 6;
    uint64_t below = g->surf_bits[w] & ((UINT64_C(1) << (id & 63)) - 1);
    return (int)g->surf_rank[w] + __builtin_popcountll(below);
}

/* Label of the component of voxel v: the exact test at a target point of v. */
static int ig_component_label(const s_trimesh_inside_grid *g, const s_trimesh *m, const int v[3])
{
    for (int t = 0; t < IG_NTARGET; t++) {
        e_geom_test r = point_in_trimesh(m, ig_point(g, v, ig_target[t]));
        if (r == TEST_IN)  return IG_IN;
        if (r == TEST_OUT) return IG_OUT;
    }
    return -1;
}

static int ig_cmp_int(const void *a, const void *b)
{
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

int trimesh_inside_grid_build(const s_trimesh *m, int res, s_trimesh_inside_grid *g)
{
    memset(g, 0, sizeof *g);
    if (!trimesh_is_valid(m)) return 0;
    if (res <= 0) res = 128;
    if (res > 10000) return 0;

    pit_bbox(m, &g->lo, &g->hi);
    double ext[3], emax = 0.0;
    for (int a = 0; a < 3; a++) {
        ext[a] = g->hi.coords[a] - g->lo.coords[a];
        if (ext[a] > emax) emax = ext[a];
    }
    if (!(emax > 0.0) || !isfinite(emax)) return 0;

    /* two empty voxel layers on every side */
    g->cell = emax / res;
    int n[3];
    double M = 0.0;
    for (int a = 0; a < 3; a++) {
        g->origin.coords[a] = g->lo.coords[a] - 2.0 * g->cell;
        n[a] = (int)ceil(ext[a] / g->cell) + 4;
        double far = g->origin.coords[a] + n[a] * g->cell;
        M = fmax(M, fmax(fabs(g->origin.coords[a]), fabs(far)));
    }
    g->nx = n[0]; g->ny = n[1]; g->nz = n[2];
    if ((double)n[0] * n[1] * n[2] > (double)INT32_MAX) { memset(g, 0, sizeof *g); return 0; }
    size_t total = (size_t)n[0] * (size_t)n[1] * (size_t)n[2];

    /* Margin of the box test: a query p whose rounded voxel index is v lies
     * within h + ulp(M) + 1e-11 h of v's rounded centre, per coordinate; the
     * box test's own rounding is bounded in ig_tri_box_overlap. So every face
     * that touches such a p, or a point between two 6-adjacent voxels, is
     * rasterized into v. */
    double h = 0.5 * g->cell;
    double delta = 1e-9 * h + 16.0 * (nextafter(M, INFINITY) - M);
    double hh = h + delta;

    g->label = malloc(total);
    s_dynarray pairs = dynarray_initialize(2 * sizeof(int), 1024);
    int *stack = NULL;
    if (!g->label || !pairs.items) goto fail;
    memset(g->label, IG_UNKNOWN, total);

    /* 1. conservative rasterization; pairs (voxel, face), faces ascending */
    for (int f = 0; f < m->Nf; f++) {
        s_point a = m->points.p[m->faces[3*f]];
        s_point b = m->points.p[m->faces[3*f+1]];
        s_point c = m->points.p[m->faces[3*f+2]];
        int v0[3], v1[3];
        for (int q = 0; q < 3; q++) {
            double fmn = fmin(a.coords[q], fmin(b.coords[q], c.coords[q])) - delta;
            double fmx = fmax(a.coords[q], fmax(b.coords[q], c.coords[q])) + delta;
            v0[q] = (int)floor((fmn - g->origin.coords[q]) / g->cell) - 1;
            v1[q] = (int)floor((fmx - g->origin.coords[q]) / g->cell) + 1;
            if (v0[q] < 0) v0[q] = 0;
            if (v1[q] > n[q] - 1) v1[q] = n[q] - 1;
        }
        int v[3];
        for (v[2] = v0[2]; v[2] <= v1[2]; v[2]++)
        for (v[1] = v0[1]; v[1] <= v1[1]; v[1]++)
        for (v[0] = v0[0]; v[0] <= v1[0]; v[0]++) {
            if (!ig_tri_box_overlap(ig_point(g, v, ig_target[0]), hh, a, b, c)) continue;
            size_t id = ig_idx(g, v[0], v[1], v[2]);
            g->label[id] = IG_SURF;
            int pr[2] = { (int)id, f };
            if (!dynarray_push(&pairs, pr)) goto fail;
        }
    }

    /* 2. rank of each SURFACE voxel, and its faces (CSR) */
    size_t nw = total / 64 + 1;
    g->surf_bits = calloc(nw, sizeof(uint64_t));
    g->surf_rank = malloc(nw * sizeof(uint32_t));
    if (!g->surf_bits || !g->surf_rank) goto fail;
    for (size_t id = 0; id < total; id++)
        if (g->label[id] == IG_SURF) g->surf_bits[id >> 6] |= UINT64_C(1) << (id & 63);
    uint32_t acc = 0;
    for (size_t w = 0; w < nw; w++) {
        g->surf_rank[w] = acc;
        acc += (uint32_t)__builtin_popcountll(g->surf_bits[w]);
    }
    g->N_surf = (int)acc;
    g->face_start = calloc((size_t)g->N_surf + 1, sizeof(int));
    g->face_id = malloc((pairs.N ? pairs.N : 1) * sizeof(int));
    if (!g->face_start || !g->face_id) goto fail;
    const int *pr = pairs.items;
    for (size_t e = 0; e < pairs.N; e++) g->face_start[ig_surf_rank(g, (size_t)pr[2*e]) + 1]++;
    for (int s = 0; s < g->N_surf; s++) g->face_start[s+1] += g->face_start[s];
    int *cursor = malloc(((size_t)g->N_surf + 1) * sizeof(int));
    if (!cursor) goto fail;
    memcpy(cursor, g->face_start, ((size_t)g->N_surf + 1) * sizeof(int));
    for (size_t e = 0; e < pairs.N; e++)
        g->face_id[cursor[ig_surf_rank(g, (size_t)pr[2*e])]++] = pr[2*e+1];
    free(cursor);
    dynarray_free(&pairs);

    /* 3. non-surface voxels in 6-connected components, each labeled by one
     * exact test. No surface point lies in or between the voxels of a
     * component (margin above), so the whole component has one side.
     * 6-connectivity: a diagonal step could pass between two SURFACE voxels
     * through an edge of the surface. */
    stack = malloc(total * sizeof(int));
    if (!stack) goto fail;
    for (size_t s = 0; s < total; s++) {
        if (g->label[s] != IG_UNKNOWN) continue;
        int sv[3] = { (int)(s % (size_t)n[0]), (int)((s / (size_t)n[0]) % (size_t)n[1]),
                      (int)(s / ((size_t)n[0] * (size_t)n[1])) };
        int lab = ig_component_label(g, m, sv);
        if (lab < 0) {
            fprintf(stderr, "trimesh_inside_grid_build: no target point of a voxel "
                    "could be classified\n");
            goto fail;
        }
        long top = 0;
        g->label[s] = (uint8_t)lab;
        stack[top++] = (int)s;
        while (top > 0) {
            int cur = stack[--top];
            int ci = cur % n[0], cj = (cur / n[0]) % n[1], ck = cur / (n[0] * n[1]);
            const int di[6] = { 1, -1, 0, 0, 0, 0 };
            const int dj[6] = { 0, 0, 1, -1, 0, 0 };
            const int dk[6] = { 0, 0, 0, 0, 1, -1 };
            for (int d = 0; d < 6; d++) {
                int ni = ci + di[d], nj = cj + dj[d], nk = ck + dk[d];
                if (ni < 0 || ni >= n[0] || nj < 0 || nj >= n[1] || nk < 0 || nk >= n[2])
                    continue;
                size_t nid = ig_idx(g, ni, nj, nk);
                if (g->label[nid] != IG_UNKNOWN) continue;
                g->label[nid] = (uint8_t)lab;
                stack[top++] = (int)nid;
            }
        }
    }
    free(stack);
    return 1;

fail:
    free(stack);
    dynarray_free(&pairs);
    trimesh_inside_grid_free(g);
    return 0;
}

/* Side of p, p in SURFACE voxel v and on none of its faces: walk from v along
 * one axis to the first non-SURFACE voxel w; the segment from p to a target
 * point of w stays in the box made by the walked voxels, so only their faces
 * can cross it. Side = label(w) XOR parity. -1 if every target is degenerate
 * or no walk ends inside the grid. */
static int ig_local_side(const s_trimesh_inside_grid *g, const s_trimesh *m,
                         s_point p, const int v[3])
{
    const int n[3] = { g->nx, g->ny, g->nz };
    int buf_local[512];
    for (int dir = 0; dir < 6; dir++) {
        int ax = dir / 2, step = (dir & 1) ? -1 : 1;
        int w[3] = { v[0], v[1], v[2] };
        size_t nf = 0;
        bool ok = false;
        for (;;) {
            size_t id = ig_idx(g, w[0], w[1], w[2]);
            if (g->label[id] != IG_SURF) { ok = true; break; }
            int s = ig_surf_rank(g, id);
            nf += (size_t)(g->face_start[s+1] - g->face_start[s]);
            w[ax] += step;
            if (w[ax] < 0 || w[ax] >= n[ax]) break;
        }
        if (!ok) continue;

        int *buf = nf <= 512 ? buf_local : malloc(nf * sizeof(int));
        if (!buf) return -1;
        size_t k = 0;
        for (int u[3] = { v[0], v[1], v[2] }; u[ax] != w[ax]; u[ax] += step) {
            int s = ig_surf_rank(g, ig_idx(g, u[0], u[1], u[2]));
            for (int e = g->face_start[s]; e < g->face_start[s+1]; e++) buf[k++] = g->face_id[e];
        }
        qsort(buf, k, sizeof(int), ig_cmp_int);
        size_t nu = 0;
        for (size_t e = 0; e < k; e++) if (nu == 0 || buf[e] != buf[nu-1]) buf[nu++] = buf[e];

        int side = -1;
        for (int t = 0; t < IG_NTARGET && side < 0; t++) {
            s_point q = ig_point(g, w, ig_target[t]);
            int cnt = 0;
            bool deg = false;
            for (size_t e = 0; e < nu && !deg; e++) {
                const int *F = &m->faces[3*buf[e]];
                s_point a = m->points.p[F[0]], b = m->points.p[F[1]], c = m->points.p[F[2]];
                int r = pit_cross(a, b, c, p, q, pit_o3(a, b, c, p));
                if (r < 0) deg = true;
                else cnt += r;
            }
            if (!deg) side = (g->label[ig_idx(g, w[0], w[1], w[2])] == IG_IN) ^ (cnt & 1);
        }
        if (buf != buf_local) free(buf);
        if (side >= 0) return side;
    }
    return -1;
}

e_geom_test point_in_trimesh_grid(const s_trimesh_inside_grid *g, const s_trimesh *m,
                                  s_point p)
{
    if (pit_outside_box(p, g->lo, g->hi)) return TEST_OUT;
    const int n[3] = { g->nx, g->ny, g->nz };
    int v[3];
    for (int a = 0; a < 3; a++) {
        double x = floor((p.coords[a] - g->origin.coords[a]) / g->cell);
        v[a] = x < 0.0 ? 0 : x > n[a] - 1 ? n[a] - 1 : (int)x;
    }
    size_t id = ig_idx(g, v[0], v[1], v[2]);
    if (g->label[id] == IG_IN)  return TEST_IN;
    if (g->label[id] == IG_OUT) return TEST_OUT;

    /* every face through p is in this voxel's list (margin of the build) */
    int s = ig_surf_rank(g, id);
    for (int e = g->face_start[s]; e < g->face_start[s+1]; e++) {
        const int *F = &m->faces[3*g->face_id[e]];
        s_point a = m->points.p[F[0]], b = m->points.p[F[1]], c = m->points.p[F[2]];
        if (pit_o3(a, b, c, p) == 0 && pit_in_triangle(a, b, c, p)) return TEST_BOUNDARY;
    }
    int side = ig_local_side(g, m, p, v);
    if (side == 1) return TEST_IN;
    if (side == 0) return TEST_OUT;
    return point_in_trimesh(m, p);
}

void trimesh_inside_grid_free(s_trimesh_inside_grid *g)
{
    free(g->label);
    free(g->surf_bits);
    free(g->surf_rank);
    free(g->face_start);
    free(g->face_id);
    memset(g, 0, sizeof *g);
}
