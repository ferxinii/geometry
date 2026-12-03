#include "indirect_predicates.h"
#include "dynarray.h"
#include "points.h"
#include <cmath>
extern "C" {
#include "predicates_shewchuk.h"
}

/* point_entry maps a registry-visible point id to where its backing object
 * actually lives.
 *   type/exact_local_id : the EXACT representation used for direct predicate
 *     calls on this id -- explicit_pts[exact_local_id] if type==EXPLICIT3D,
 *     lnc_pts[exact_local_id] if type==LNC.
 *   shadow_local_id : explicit_pts[shadow_local_id] is ALWAYS a valid,
 *     rounded-double explicitPoint3D for this id, regardless of type. The
 *     underlying library's LNC can only combine two EXPLICIT points, so a
 *     nested Steiner (one whose endpoint is itself a prior Steiner) is built
 *     from its parent's shadow, not the parent's exact LNC. For an
 *     EXPLICIT3D id, shadow_local_id == exact_local_id (same slot). */
typedef struct {
    Point_Type type;
    int exact_local_id;
    int shadow_local_id;
} point_entry;

struct implicit_predicate_registry {
    s_dynarray explicit_pts; /* s_dynarray of explicitPoint3D */
    s_dynarray lnc_pts;      /* s_dynarray of implicitPoint3D_LNC */
    s_dynarray entries;      /* s_dynarray of point_entry, indexed by registry id */
};

static genericPoint &resolve(implicit_predicate_registry *reg, int id)
{
    point_entry *e = (point_entry *)dynarray_get_ptr(&reg->entries, (size_t)id);
    if (e->type == EXPLICIT3D)
        return *(genericPoint *)dynarray_get_ptr(&reg->explicit_pts, (size_t)e->exact_local_id);
    return *(genericPoint *)dynarray_get_ptr(&reg->lnc_pts, (size_t)e->exact_local_id);
}

static void ensure_entry(implicit_predicate_registry *reg, int id)
{
    static const point_entry blank = {UNDEF, -1, -1};
    while ((int)reg->entries.N <= id) dynarray_push(&reg->entries, &blank);
}

/* itest_normals_det. Coordinates of any point; LNC points have denominator 1. */
template <class N> struct vec3 { N x, y, z; };

static void coords_of(const genericPoint &g, vec3<interval_number> &o)
{
    if (g.isExplicit3D()) {
        const explicitPoint3D &e = g.toExplicit3D();
        o.x = e.X(); o.y = e.Y(); o.z = e.Z();
    } else {
        interval_number d;
        g.toLNC().getIntervalLambda(o.x, o.y, o.z, d);
    }
}

static void coords_of(const genericPoint &g, vec3<bigfloat> &o)
{
    if (g.isExplicit3D()) {
        const explicitPoint3D &e = g.toExplicit3D();
        o.x = e.X(); o.y = e.Y(); o.z = e.Z();
    } else {
        bigfloat d;
        g.toLNC().getBigfloatLambda(o.x, o.y, o.z, d);
    }
}

template <class N> static N det3(const vec3<N> &a, const vec3<N> &b, const vec3<N> &c)
{
    return a.x * (b.y * c.z - b.z * c.y) + a.y * (b.z * c.x - b.x * c.z) + a.z * (b.x * c.y - b.y * c.x);
}

/* P = {v,a,b,p,q,r,s}.  With [x,y,z] = det3(x-v, y-v, z-v), the value is
 * [a,b,q][p,r,s] - [a,b,p][q,r,s]. */
template <class N> static N normals_det(const vec3<N> P[7])
{
    vec3<N> e[6];
    for (int i = 0; i < 6; i++) {
        e[i].x = P[i+1].x - P[0].x;
        e[i].y = P[i+1].y - P[0].y;
        e[i].z = P[i+1].z - P[0].z;
    }
    return det3(e[0], e[1], e[3]) * det3(e[2], e[4], e[5])
         - det3(e[0], e[1], e[2]) * det3(e[3], e[4], e[5]);
}

/* inSphere of five points. For explicit points whose coordinates are all 0 or
 * of magnitude in [2^-128, 2^150], every value Shewchuk's adaptive insphere
 * computes is a multiple of 2^-1052 below 2^795: nothing underflows or
 * overflows, so its sign is exact, and it is faster than Attene's interval and
 * exact stages. Its sign convention is the opposite of Attene's. */
static bool shewchuk_in_range(double x)
{
    double a = std::fabs(x);
    return x == 0 || (a >= 0x1p-128 && a <= 0x1p150);
}

static int insphere5(genericPoint &a, genericPoint &b, genericPoint &c, genericPoint &d, genericPoint &e)
{
    genericPoint *g[5] = {&a, &b, &c, &d, &e};
    for (int i = 0; i < 5; i++)
        if (!g[i]->isExplicit3D()) return genericPoint::inSphere(a, b, c, d, e);

    double p[5][3];
    for (int i = 0; i < 5; i++) {
        const explicitPoint3D &x = g[i]->toExplicit3D();
        p[i][0] = x.X(); p[i][1] = x.Y(); p[i][2] = x.Z();
    }
#define P15 p[0][0], p[0][1], p[0][2], p[1][0], p[1][1], p[1][2], p[2][0], p[2][1], p[2][2], \
            p[3][0], p[3][1], p[3][2], p[4][0], p[4][1], p[4][2]
    int r = inSphere_filtered(P15);
    if (r != Filtered_Sign::UNCERTAIN) return r;

    bool in_range = true;
    for (int i = 0; i < 5; i++)
        for (int k = 0; k < 3; k++) in_range = in_range && shewchuk_in_range(p[i][k]);
    if (in_range) {
        double v = shewchuk_insphere(p[0], p[1], p[2], p[3], p[4]);
        return (v < 0) - (v > 0);
    }
    return inSphere(P15);
#undef P15
}

extern "C" {

void itest_init()
{
    initFPU();
}

implicit_predicate_registry *itest_registry_create()
{
    implicit_predicate_registry *reg = new implicit_predicate_registry();
    reg->explicit_pts = dynarray_initialize(sizeof(explicitPoint3D), 0);
    reg->lnc_pts      = dynarray_initialize(sizeof(implicitPoint3D_LNC), 0);
    reg->entries      = dynarray_initialize(sizeof(point_entry), 0);
    return reg;
}

void itest_registry_destroy(implicit_predicate_registry *reg)
{
    if (!reg) return;
    dynarray_free(&reg->explicit_pts);
    dynarray_free(&reg->lnc_pts);
    dynarray_free(&reg->entries);
    delete reg;
}

void itest_point_set_explicit(implicit_predicate_registry *reg, int id, s_point p)
{
    ensure_entry(reg, id);
    explicitPoint3D ep(p.x, p.y, p.z);
    int local_id = (int)reg->explicit_pts.N;
    dynarray_push(&reg->explicit_pts, &ep);
    point_entry e = {EXPLICIT3D, local_id, local_id}; /* shadow == exact: same slot */
    dynarray_change_entry(&reg->entries, (unsigned)id, &e);
}

void itest_point_set_lnc(implicit_predicate_registry *reg, int id, int v1, int v2, double t)
{
    /* paper: t*V[v1] + (1-t)*V[v2]
     * library: (1-t_lib)*P + t_lib*Q  ->  P=V[v1], Q=V[v2], t_lib = 1.0-t */
    ensure_entry(reg, id);

    point_entry *e1 = (point_entry *)dynarray_get_ptr(&reg->entries, (size_t)v1);
    point_entry *e2 = (point_entry *)dynarray_get_ptr(&reg->entries, (size_t)v2);
    /* The library's LNC combines two EXPLICIT points, so a nested Steiner --
     * one placed on a sub-segment whose endpoint is a prior Steiner -- must
     * reference that Steiner's explicit shadow, not its exact LNC. */
    int v1_shadow = e1->shadow_local_id;
    int v2_shadow = e2->shadow_local_id;

    const explicitPoint3D &vp1 = *(const explicitPoint3D *)dynarray_get_ptr(&reg->explicit_pts, (size_t)v1_shadow);
    const explicitPoint3D &vp2 = *(const explicitPoint3D *)dynarray_get_ptr(&reg->explicit_pts, (size_t)v2_shadow);

    implicitPoint3D_LNC lnc(&reg->explicit_pts, v1_shadow, v2_shadow, 1.0 - t);
    int lnc_local_id = (int)reg->lnc_pts.N;
    dynarray_push(&reg->lnc_pts, &lnc);

    /* Also store this point's rounded coords as an explicit shadow. A FUTURE
     * LNC that references id as an endpoint resolves through
     * entries[id].shadow_local_id, never through the exact LNC above. The shadow
     * can differ in the last bit from coordinates the caller rounds itself
     * (no FMA here, see CMakeLists.txt). */
    explicitPoint3D shadow(t * vp1.X() + (1.0 - t) * vp2.X(),
                           t * vp1.Y() + (1.0 - t) * vp2.Y(),
                           t * vp1.Z() + (1.0 - t) * vp2.Z());
    int shadow_local_id = (int)reg->explicit_pts.N;
    dynarray_push(&reg->explicit_pts, &shadow);

    point_entry e = {LNC, lnc_local_id, shadow_local_id};
    dynarray_change_entry(&reg->entries, (unsigned)id, &e);
}

int itest_orient3d(implicit_predicate_registry *reg, int a, int b, int c, int d)
{
    return genericPoint::orient3D(resolve(reg, a), resolve(reg, b), resolve(reg, c), resolve(reg, d));
}

int itest_normals_det(implicit_predicate_registry *reg, int v, int a, int b, int p, int q, int r, int s)
{
    const int id[7] = {v, a, b, p, q, r, s};
    vec3<interval_number> I[7];
    for (int i = 0; i < 7; i++) coords_of(resolve(reg, id[i]), I[i]);

    /* Interval products drop NaN (inf * 0), so an overflow must not decide the
     * sign. The degree is 6: below 2^150 nothing overflows, otherwise go exact. */
    const double big = 0x1p150;
    bool in_range = true;
    for (int i = 0; i < 7; i++)
        in_range = in_range && I[i].x < big && I[i].x > -big && I[i].y < big && I[i].y > -big
                            && I[i].z < big && I[i].z > -big;
    if (in_range) {
        setFPUModeToRoundUP();
        interval_number d = normals_det(I);
        setFPUModeToRoundNEAR();
        if (d.signIsReliable()) return d.sign();
    }

    vec3<bigfloat> B[7];
    for (int i = 0; i < 7; i++) coords_of(resolve(reg, id[i]), B[i]);
    return sgn(normals_det(B));
}

int itest_orient3d_dd(implicit_predicate_registry *reg, int a, int b, int c, int d, int e, int f)
{
    const int id[6] = {a, b, c, d, e, f};
    vec3<interval_number> I[6];
    for (int i = 0; i < 6; i++) coords_of(resolve(reg, id[i]), I[i]);

    /* Degree 3: below 2^300 nothing overflows (see itest_normals_det). */
    const double big = 0x1p300;
    bool in_range = true;
    for (int i = 0; i < 6; i++)
        in_range = in_range && I[i].x < big && I[i].x > -big && I[i].y < big && I[i].y > -big
                            && I[i].z < big && I[i].z > -big;
    if (in_range) {
        setFPUModeToRoundUP();
        vec3<interval_number> r[3];
        for (int i = 0; i < 3; i++) {
            r[i].x = I[2*i].x - I[2*i+1].x; r[i].y = I[2*i].y - I[2*i+1].y; r[i].z = I[2*i].z - I[2*i+1].z;
        }
        interval_number d = det3(r[0], r[1], r[2]);
        setFPUModeToRoundNEAR();
        if (d.signIsReliable()) return d.sign();
    }

    vec3<bigfloat> B[6], r[3];
    for (int i = 0; i < 6; i++) coords_of(resolve(reg, id[i]), B[i]);
    for (int i = 0; i < 3; i++) {
        r[i].x = B[2*i].x - B[2*i+1].x; r[i].y = B[2*i].y - B[2*i+1].y; r[i].z = B[2*i].z - B[2*i+1].z;
    }
    return sgn(det3(r[0], r[1], r[2]));
}

int itest_insphere(implicit_predicate_registry *reg, int a, int b, int c, int d, int e)
{
    return insphere5(resolve(reg, a), resolve(reg, b), resolve(reg, c), resolve(reg, d), resolve(reg, e));
}

int itest_perturbed_insphere(implicit_predicate_registry *reg, int i1, int i2, int i3, int i4, int i5)
{
    int r = insphere5(resolve(reg, i1), resolve(reg, i2), resolve(reg, i3), resolve(reg, i4), resolve(reg, i5));
    if (r != 0) return r;

    /* SoS: sort [i1..i5] ascending by insertion sort; track swap parity n. */
    int ids[5] = {i1, i2, i3, i4, i5};
    int n = 0;
    for (int i = 1; i < 5; i++) {
        int key = ids[i], j = i - 1;
        while (j >= 0 && ids[j] > key) { ids[j + 1] = ids[j]; j--; n ^= 1; }
        ids[j + 1] = key;
    }

    /* Try cofactor orient3D calls, skipping each row in turn.
     * Sign for skip k is (-1)^(k+n). */
    for (int skip = 0; skip < 5; skip++) {
        int sub[4], k = 0;
        for (int j = 0; j < 5; j++) if (j != skip) sub[k++] = ids[j];
        int o = genericPoint::orient3D(resolve(reg, sub[0]), resolve(reg, sub[1]),
                                        resolve(reg, sub[2]), resolve(reg, sub[3]));
        if (o != 0) {
            return ((skip ^ n) & 1) ? -o : o;
        }
    }
    return 0; /* all five coincident -- degenerate input */
}

int itest_point_in_tet(implicit_predicate_registry *reg, int p, int t0, int t1, int t2, int t3)
{
    /* Algorithm 3 from the paper: p is inside iff all four orient3D tests are >= 0. */
    if (genericPoint::orient3D(resolve(reg, t0), resolve(reg, t1), resolve(reg, t2), resolve(reg, p))  < 0) return 0;
    if (genericPoint::orient3D(resolve(reg, t0), resolve(reg, t1), resolve(reg, p),  resolve(reg, t3)) < 0) return 0;
    if (genericPoint::orient3D(resolve(reg, t0), resolve(reg, p),  resolve(reg, t2), resolve(reg, t3)) < 0) return 0;
    if (genericPoint::orient3D(resolve(reg, p),  resolve(reg, t1), resolve(reg, t2), resolve(reg, t3)) < 0) return 0;
    return 1;
}

int itest_segment_crosses_triangle(implicit_predicate_registry *reg, int s1, int s2, int v0, int v1, int v2)
{
    /* Algorithm 4 from the paper: interior of s1-s2 crosses interior of <v0,v1,v2>. */
    int o1 = genericPoint::orient3D(resolve(reg, v0), resolve(reg, v1), resolve(reg, v2), resolve(reg, s1));
    int o2 = genericPoint::orient3D(resolve(reg, v0), resolve(reg, v1), resolve(reg, v2), resolve(reg, s2));
    if (o1 == o2) return 0; /* both on same side (or both on plane) */
    int a = genericPoint::orient3D(resolve(reg, v0), resolve(reg, v1), resolve(reg, s1), resolve(reg, s2));
    int b = genericPoint::orient3D(resolve(reg, v1), resolve(reg, v2), resolve(reg, s1), resolve(reg, s2));
    int c = genericPoint::orient3D(resolve(reg, v2), resolve(reg, v0), resolve(reg, s1), resolve(reg, s2));
    if (a * b < 0 || b * c < 0) return 0;
    return 1;
}

int itest_inner_seg_crosses_inner_tri(implicit_predicate_registry *reg, int s1, int s2, int v0, int v1, int v2)
{
    return genericPoint::innerSegmentCrossesInnerTriangle(
        resolve(reg, s1), resolve(reg, s2), resolve(reg, v0), resolve(reg, v1), resolve(reg, v2)) ? 1 : 0;
}

int itest_inner_segs_cross(implicit_predicate_registry *reg, int a, int b, int p, int q)
{
    return genericPoint::innerSegmentsCross(
        resolve(reg, a), resolve(reg, b), resolve(reg, p), resolve(reg, q)) ? 1 : 0;
}

int itest_point_in_inner_tri(implicit_predicate_registry *reg, int p, int a, int b, int c)
{
    return genericPoint::pointInInnerTriangle(
        resolve(reg, p), resolve(reg, a), resolve(reg, b), resolve(reg, c)) ? 1 : 0;
}

int itest_point_in_triangle(implicit_predicate_registry *reg, int p, int a, int b, int c)
{
    /* OUT if not coplanar with the triangle plane. */
    if (genericPoint::orient3D(resolve(reg, a), resolve(reg, b), resolve(reg, c), resolve(reg, p)) != 0) return -1;
    /* Coplanar: pointInTriangle returns in-or-on plus the three edge signs. */
    int o1, o2, o3;
    bool on = genericPoint::pointInTriangle(resolve(reg, p), resolve(reg, a), resolve(reg, b), resolve(reg, c), o1, o2, o3);
    if (!on) return -1;
    return (o1 == 0 || o2 == 0 || o3 == 0) ? 0 : 1;
}

int itest_segments_cross(implicit_predicate_registry *reg, int s1, int s2, int p, int q)
{
    return genericPoint::segmentsCross(
        resolve(reg, s1), resolve(reg, s2), resolve(reg, p), resolve(reg, q)) ? 1 : 0;
}

int itest_get_approx_coords(implicit_predicate_registry *reg, int id, double *out)
{
    if (!reg || id < 0 || id >= (int)reg->entries.N) return 0;
    point_entry *e = (point_entry *)dynarray_get_ptr(&reg->entries, (size_t)id);
    if (e->type == UNDEF) return 0;
    return resolve(reg, id).getApproxXYZCoordinates(out[0], out[1], out[2]) ? 1 : 0;
}

} /* extern "C" */
