#include "points.h"
#include "gtests.h"
#include "dynarray.h"
#include "convh.h"

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include <assert.h>
#include <stdbool.h>


/* ===== Geometry helpers ===== */

static void vertices_face(const s_points *points, const int *faces, int face_id, s_point out[3])
{
    out[0] = points->p[faces[face_id*3+0]];
    out[1] = points->p[faces[face_id*3+1]];
    out[2] = points->p[faces[face_id*3+2]];
}

static void flip_face(int *faces, int face_id)
{
    int tmp = faces[face_id*3+1];
    faces[face_id*3+1] = faces[face_id*3+2];
    faces[face_id*3+2] = tmp;
}

static int next_vid_isused_notinface(int Np, bool isused[Np], int face_ids[3], int current_id)
{
    for (int ii = current_id + 1; ii < Np; ++ii)
        if (isused[ii] && ii != face_ids[0] && ii != face_ids[1] && ii != face_ids[2])
            return ii;
    return -1;
}

static int orient_face_if_needed(const s_points *points, bool isused[points->N],
                                  int Nfaces, int faces[3*Nfaces], int face_id)
{
    int face_vids[3] = {faces[face_id*3+0], faces[face_id*3+1], faces[face_id*3+2]};
    s_point face_vertices[3];
    vertices_face(points, faces, face_id, face_vertices);

    int p = -1;
    p = next_vid_isused_notinface(points->N, isused, face_vids, p);
    if (p == -1) return -1;

    int o = test_orientation(face_vertices, points->p[p]);
    while (o == 0) {
        p = next_vid_isused_notinface(points->N, isused, face_vids, p);
        if (p == -1) return -1;
        o = test_orientation(face_vertices, points->p[p]);
    }

    if (o == -1) { flip_face(faces, face_id); return 1; }
    return 0;
}

/* ===== Initial tetrahedron ===== */

/* Pick 4 non-coplanar seed vertices for the initial tetrahedron.
 * Strategy (from Quickhull): find the 6 AABB extreme points (one per
 * min/max face of the bounding box), pick the most-separated pair (v0,v1),
 * then the point farthest from that edge (v2), then the point farthest
 * from that triangle (v3). */
static int initial_tetra_vids(const s_points *points, int out[4])
{
    int N = points->N;
    assert(N >= 4);

    /* Phase 1: collect the 6 axis-aligned extreme-point indices (min/max for x, y, z).
     * cands[0,2,4] = indices of min-x, min-y, min-z points.
     * cands[1,3,5] = indices of max-x, max-y, max-z points. */
    int     cands[6] = {-1,-1,-1,-1,-1,-1};
    s_point bb_min = {.x =  DBL_MAX, .y =  DBL_MAX, .z =  DBL_MAX};
    s_point bb_max = {.x = -DBL_MAX, .y = -DBL_MAX, .z = -DBL_MAX};
    for (int i = 0; i < N; i++) {
        s_point pt = points->p[i];
        if (pt.x < bb_min.x) { bb_min.x = pt.x; cands[0] = i; }
        if (pt.x > bb_max.x) { bb_max.x = pt.x; cands[1] = i; }
        if (pt.y < bb_min.y) { bb_min.y = pt.y; cands[2] = i; }
        if (pt.y > bb_max.y) { bb_max.y = pt.y; cands[3] = i; }
        if (pt.z < bb_min.z) { bb_min.z = pt.z; cands[4] = i; }
        if (pt.z > bb_max.z) { bb_max.z = pt.z; cands[5] = i; }
    }

    /* Phase 2: v0, v1  -- the most-separated pair among the 6 candidates.
     * Skip same-index pairs (one point can be extreme on multiple axes). */
    int v0 = -1, v1 = -1;
    double best = -1.0;
    for (int a = 0; a < 6; a++) {
        for (int b = a+1; b < 6; b++) {
            if (cands[b] == cands[a]) continue;
            double d = distance_squared(points->p[cands[a]], points->p[cands[b]]);
            if (d > best) { best = d; v0 = cands[a]; v1 = cands[b]; }
        }
    }
    if (v0 < 0) { fprintf(stderr, "ch_quickhull3D: all points coincide.\n"); return 0; }

    /* Phase 3: v2  -- farthest point from the line (v0, v1). */
    int v2 = -1;
    double best2 = -1.0;
    s_point line[2] = {points->p[v0], points->p[v1]};
    for (int i = 0; i < N; i++) {
        if (i == v0 || i == v1) continue;
        double d = distance_sq_point_line(line, points->p[i]);
        if (d > best2) { best2 = d; v2 = i; }
    }
    if (v2 < 0) { fprintf(stderr, "ch_quickhull3D: all points are collinear.\n"); return 0; }

    /* Phase 4: v3  -- farthest point from the plane (v0, v1, v2).
     * If signed_distance_point_to_plane returns NaN (degenerate triangle  --
     * v0,v1,v2 collinear), no v3 is found and v3<0 triggers the error below. */
    s_point tri[3] = {points->p[v0], points->p[v1], points->p[v2]};
    int v3 = -1;
    double best3 = -1.0;
    for (int i = 0; i < N; i++) {
        if (i == v0 || i == v1 || i == v2) continue;
        double d = fabs(signed_distance_point_to_plane(points->p[i], tri));
        if (d > best3) { best3 = d; v3 = i; }
    }

    /* Robust coplanarity check  -- catches collinear inputs too. */
    if (v3 < 0 || test_orientation(tri, points->p[v3]) == 0) {
        fprintf(stderr, "ch_quickhull3D: all points are coplanar.\n");
        return 0;
    }

    out[0] = v0; out[1] = v1; out[2] = v2; out[3] = v3;
    return 1;
}

static int initial_tetrahedron(const s_points *points, bool *isused, int faces[4*3], int adj[4*3])
{
    int vertex_ids[4];
    if (!initial_tetra_vids(points, vertex_ids)) return 0;

    memset(isused, 0, points->N * sizeof(bool));
    isused[vertex_ids[0]] = isused[vertex_ids[1]] = isused[vertex_ids[2]] = isused[vertex_ids[3]] = true;

    for (int i=0; i<4; i++)
        for (int j=0, k=0; j<4; j++)
            if (vertex_ids[j] != vertex_ids[i]) faces[i*3+k++] = vertex_ids[j];

    for (int k=0; k<4; k++)
        if (orient_face_if_needed(points, isused, 4, faces, k) == -1) {
            fprintf(stderr, "ch_quickhull3D: initial tetrahedron orientation failed.\n");
            return 0;
        }

    /* adj[i*3+k] = the face that does NOT contain vertex faces[i*3+k] */
    for (int i = 0; i < 4; i++)
        for (int k = 0; k < 3; k++) {
            int v = faces[i*3+k];
            for (int j = 0; j < 4; j++) {
                if (j == i) continue;
                int *fj = faces + j*3;
                if (fj[0] != v && fj[1] != v && fj[2] != v) { adj[i*3+k] = j; break; }
            }
        }

    return 1;
}

/* ===== Hull state ===== */

typedef struct { int pid; double dist; int next; bool from_strict_face; } s_cl_node;

/* Eye heap entry: the head of one face's conflict list when it was pushed */
typedef struct { double dist; int slot; int node; } s_eye_entry;
typedef struct { s_eye_entry *e; int N, cap; } s_eye_heap;

/* A face lives in a slot. A deleted face leaves a dead slot behind until the next
 * compaction, so slot ids stay valid while a point is added. Live slots keep their
 * relative order (new faces are appended), which fixes how ties are broken. */
typedef struct {
    const s_points *points;
    bool *isused;                 /* caller's buff_isused: true for the hull vertices */

    int  *faces, *adj;            /* 3 per slot; adj[f*3+k] is the face opposite to faces[f*3+k] */
    int   N_slots, N_live, N_dead;
    int   cap_slots;
    bool *alive;
    bool *visible;                /* visible from the current eye point */
    bool *strictly_visible;       /* visible with orientation < 0 (not merged as coplanar) */
    bool *dfs_visited;
    int  *tested_at;              /* last eye point whose visibility walk tested this slot */
    int  *cl_head, *cl_tail;      /* conflict list per slot; the tail only while a list is built */

    s_dynarray cl_arena;          /* s_cl_node */
    int        cl_freelist;
    s_eye_heap eye_heap;
    int        N_eye_points;      /* eye points taken so far: the stamp written to tested_at */

    s_dynarray visible_list, stack, horizon, horizon_nbr, slot_map;   /* int scratch */
} s_hull;

static void *grow_array(void *arr, size_t size, bool *ok)
{
    void *tmp = realloc(arr, size);
    if (!tmp) { *ok = false; return arr; }
    return tmp;
}

static int hull_reserve_slots(s_hull *h, int N_needed)
{
    if (N_needed <= h->cap_slots) return 1;
    int cap = h->cap_slots > 0 ? h->cap_slots : 64;
    while (cap < N_needed) cap *= 2;

    bool ok = true;
    h->faces            = grow_array(h->faces,            3 * cap * sizeof(int),  &ok);
    h->adj              = grow_array(h->adj,              3 * cap * sizeof(int),  &ok);
    h->alive            = grow_array(h->alive,            cap * sizeof(bool), &ok);
    h->visible          = grow_array(h->visible,          cap * sizeof(bool), &ok);
    h->strictly_visible = grow_array(h->strictly_visible, cap * sizeof(bool), &ok);
    h->dfs_visited      = grow_array(h->dfs_visited,      cap * sizeof(bool), &ok);
    h->tested_at        = grow_array(h->tested_at,        cap * sizeof(int),  &ok);
    h->cl_head          = grow_array(h->cl_head,          cap * sizeof(int),  &ok);
    h->cl_tail          = grow_array(h->cl_tail,          cap * sizeof(int),  &ok);
    if (!ok) return 0;

    h->cap_slots = cap;
    return 1;
}

/* New live slot with no marks and an empty conflict list; its face and adj are left to the caller. -1 on error */
static int hull_add_slot(s_hull *h)
{
    if (!hull_reserve_slots(h, h->N_slots + 1)) return -1;
    int f = h->N_slots++;
    h->N_live++;
    h->alive[f] = true;
    h->visible[f] = h->strictly_visible[f] = h->dfs_visited[f] = false;
    h->tested_at[f] = 0;
    h->cl_head[f] = h->cl_tail[f] = -1;
    return f;
}

static int hull_init(s_hull *h, const s_points *points, bool *isused)
{
    *h = (s_hull){ .points = points, .isused = isused, .cl_freelist = -1 };
    h->cl_arena     = dynarray_initialize(sizeof(s_cl_node), 64);
    h->visible_list = dynarray_initialize(sizeof(int), 64);
    h->stack        = dynarray_initialize(sizeof(int), 64);
    h->horizon      = dynarray_initialize(sizeof(int), 64);
    h->horizon_nbr  = dynarray_initialize(sizeof(int), 64);
    h->slot_map     = dynarray_initialize(sizeof(int), 64);
    return h->cl_arena.items && h->visible_list.items && h->stack.items &&
           h->horizon.items && h->horizon_nbr.items && h->slot_map.items;
}

static void hull_free(s_hull *h)
{
    free(h->faces); free(h->adj);
    free(h->alive); free(h->visible); free(h->strictly_visible); free(h->dfs_visited);
    free(h->tested_at); free(h->cl_head); free(h->cl_tail);
    free(h->eye_heap.e);
    dynarray_free(&h->cl_arena);
    dynarray_free(&h->visible_list); dynarray_free(&h->stack);
    dynarray_free(&h->horizon); dynarray_free(&h->horizon_nbr); dynarray_free(&h->slot_map);
}


/* ===== Conflict lists ===== */
/* Each point outside the hull is in the list of its farthest visible face, the
 * list sorted by distance, farthest first; equal distances keep insertion order. */

static s_cl_node *cl_nodes(const s_hull *h)
{
    return h->cl_arena.items;
}

static int cl_alloc(s_dynarray *cl_arena, int *cl_freelist)
{
    if (*cl_freelist >= 0) {
        int node = *cl_freelist;
        *cl_freelist = ((s_cl_node*)cl_arena->items)[node].next;
        return node;
    }
    s_cl_node z = {0, 0.0, -1, false};
    if (!dynarray_push(cl_arena, &z)) return -1;
    return (int)cl_arena->N - 1;
}

static void cl_free(s_hull *h, int node)
{
    cl_nodes(h)[node].next = h->cl_freelist;
    h->cl_freelist = node;
}

static void cl_insert(s_cl_node *arena, int *cl_head, int node, int face)
{
    double dist = arena[node].dist;
    int *prev = &cl_head[face];
    while (*prev >= 0 && arena[*prev].dist >= dist) prev = &arena[*prev].next;
    arena[node].next = *prev;
    *prev = node;
}

/* Unsorted append; cl_sort_by_dist puts the list in order once it is complete */
static void cl_append(s_hull *h, int face, int node)
{
    s_cl_node *nodes = cl_nodes(h);
    nodes[node].next = -1;
    if (h->cl_tail[face] < 0) h->cl_head[face] = node;
    else                      nodes[h->cl_tail[face]].next = node;
    h->cl_tail[face] = node;
}

/* Stable merge sort, distance descending: append + sort gives the list that
 * cl_insert would build from the same insertion order. Returns the new head. */
static int cl_sort_by_dist(s_cl_node *nodes, int head)
{
    if (head < 0 || nodes[head].next < 0) return head;

    /* split after the middle node */
    int slow = head, fast = nodes[head].next;
    while (fast >= 0 && nodes[fast].next >= 0) {
        slow = nodes[slow].next;
        fast = nodes[nodes[fast].next].next;
    }
    int a = nodes[slow].next;
    nodes[slow].next = -1;
    int b = cl_sort_by_dist(nodes, a);
    a = cl_sort_by_dist(nodes, head);

    /* merge; on equal distances the first half goes first */
    int out = -1, *tail = &out;
    while (a >= 0 && b >= 0) {
        int *take = nodes[a].dist >= nodes[b].dist ? &a : &b;
        *tail = *take;
        tail = &nodes[*take].next;
        *take = nodes[*take].next;
    }
    *tail = a >= 0 ? a : b;
    return out;
}

/* Visibility is exact (test_orientation); the float distance only ranks the visible faces.
 * Dead slots are skipped; on equal distances the first slot wins. */
static int farthest_visible_face(const s_hull *h, int from, int to, s_point p, double *out_dist)
{
    const s_points *points = h->points;
    const int *faces = h->faces;
    const bool *alive = h->alive;
    int best_f = -1;
    double best_d = -1.0;
    for (int f = from; f < to; f++) {
        if (!alive[f]) continue;
        s_point fv[3]; vertices_face(points, faces, f, fv);
        if (test_orientation(fv, p) >= 0) continue;
        double d = fabs(signed_distance_point_to_plane(p, fv));
        if (!(d == d)) d = 0.0;
        if (d > best_d) { best_d = d; best_f = f; }
    }
    if (out_dist) *out_dist = best_d;
    return best_f;
}


/* ===== Eye point ===== */
/* A max-heap of list heads replaces a scan of every face per point. Entries are
 * not removed when a list changes; a stale one is dropped when it reaches the top. */

/* Farther first; on a tie the lower slot, the face a scan over the slots meets first */
static bool eye_entry_before(s_eye_entry a, s_eye_entry b)
{
    if (a.dist != b.dist) return a.dist > b.dist;
    return a.slot < b.slot;
}

static int eye_heap_push(s_eye_heap *q, s_eye_entry e)
{
    if (q->N == q->cap) {
        int cap = q->cap > 0 ? 2 * q->cap : 64;
        s_eye_entry *tmp = realloc(q->e, cap * sizeof(s_eye_entry));
        if (!tmp) return 0;
        q->e = tmp;
        q->cap = cap;
    }

    int i = q->N++;
    while (i > 0) {
        int parent = (i - 1) / 2;
        if (!eye_entry_before(e, q->e[parent])) break;
        q->e[i] = q->e[parent];
        i = parent;
    }
    q->e[i] = e;
    return 1;
}

static void eye_heap_pop(s_eye_heap *q)
{
    s_eye_entry last = q->e[--q->N];
    int i = 0;
    for (;;) {
        int child = 2*i + 1;
        if (child >= q->N) break;
        if (child + 1 < q->N && eye_entry_before(q->e[child+1], q->e[child])) child++;
        if (!eye_entry_before(q->e[child], last)) break;
        q->e[i] = q->e[child];
        i = child;
    }
    q->e[i] = last;
}

static int push_list_head(s_hull *h, int face)
{
    int head = h->cl_head[face];
    if (head < 0) return 1;
    s_eye_entry e = { .dist = cl_nodes(h)[head].dist, .slot = face, .node = head };
    return eye_heap_push(&h->eye_heap, e);
}

static bool eye_entry_is_stale(const s_hull *h, s_eye_entry e)
{
    if (!h->alive[e.slot]) return true;
    if (h->cl_head[e.slot] != e.node) return true;
    return cl_nodes(h)[e.node].dist != e.dist;
}

/* Sorts the lists built by cl_append on the slots [from, to) and pushes their heads */
static int finish_appended_lists(s_hull *h, int from, int to)
{
    for (int f = from; f < to; f++) {
        h->cl_head[f] = cl_sort_by_dist(cl_nodes(h), h->cl_head[f]);
        h->cl_tail[f] = -1;
        if (!push_list_head(h, f)) return 0;
    }
    return 1;
}

static int build_initial_conflict_lists(s_hull *h)
{
    for (int i = 0; i < h->points->N; i++) {
        if (h->isused[i]) continue;
        double dist;
        int f = farthest_visible_face(h, 0, h->N_slots, h->points->p[i], &dist);
        if (f < 0) continue;
        int node = cl_alloc(&h->cl_arena, &h->cl_freelist);
        if (node < 0) return 0;
        cl_nodes(h)[node].pid  = i;
        cl_nodes(h)[node].dist = dist;
        cl_append(h, f, node);
    }
    return finish_appended_lists(h, 0, h->N_slots);
}

/* Takes the farthest conflict point off its list. Returns its pid (its face in
 * out_f_eye), -1 when every list is empty, -2 on error. */
static int next_eye_point(s_hull *h, int *out_f_eye)
{
    s_eye_heap *q = &h->eye_heap;
    while (q->N > 0) {
        s_eye_entry top = q->e[0];
        eye_heap_pop(q);
        if (eye_entry_is_stale(h, top)) continue;

        s_cl_node *nodes = cl_nodes(h);
        int f = top.slot;
        if (h->isused[nodes[top.node].pid]) {
            /* Drain heads already on the hull, then offer the list again */
            while (h->cl_head[f] >= 0 && h->isused[nodes[h->cl_head[f]].pid]) {
                int old = h->cl_head[f];
                h->cl_head[f] = nodes[old].next;
                cl_free(h, old);
            }
            if (!push_list_head(h, f)) return -2;
            continue;
        }

        int pid = nodes[top.node].pid;
        h->cl_head[f] = nodes[top.node].next;
        cl_free(h, top.node);
        *out_f_eye = f;
        return pid;
    }
    return -1;
}


/* ===== Visibility ===== */

/* p (coplanar with the face) duplicates one of its vertices or lies in the closed triangle */
static bool point_on_face(const s_hull *h, int face, s_point p)
{
    s_point v[3]; vertices_face(h->points, h->faces, face, v);
    for (int k = 0; k < 3; k++)
        if (p.x == v[k].x && p.y == v[k].y && p.z == v[k].z) return true;
    e_geom_test test = test_point_in_triangle_3D(v, p, 0.0);
    return test == TEST_BOUNDARY || test == TEST_IN;
}

/* Visible set = faces with orientation < 0, plus the coplanar faces (orientation 0)
 * connected to them. The faces with orientation < 0 are connected, so a walk from
 * f_eye over neighbours with orientation <= 0 finds the whole set, testing each face
 * at most once. Fills visible_list and the marks. Returns the count, 0 if p lies on a
 * face it met (marks cleared: p is skipped), -1 on error. */
static int visible_faces_from_eye(s_hull *h, int f_eye, s_point p)
{
    int stamp = ++h->N_eye_points;
    h->visible_list.N = 0;
    h->stack.N = 0;

    h->visible[f_eye] = h->strictly_visible[f_eye] = true;
    h->tested_at[f_eye] = stamp;
    if (!dynarray_push(&h->visible_list, &f_eye) || !dynarray_push(&h->stack, &f_eye)) return -1;

    while (h->stack.N > 0) {
        int f; dynarray_pop(&h->stack, &f);
        for (int k = 0; k < 3; k++) {
            int nbr = h->adj[f*3+k];
            if (nbr < 0 || h->tested_at[nbr] == stamp) continue;
            h->tested_at[nbr] = stamp;

            s_point fv[3]; vertices_face(h->points, h->faces, nbr, fv);
            int o = test_orientation(fv, p);
            if (o > 0) continue;
            if (o == 0 && point_on_face(h, nbr, p)) {
                int *vl = h->visible_list.items;
                for (int j = 0; j < (int)h->visible_list.N; j++) h->visible[vl[j]] = false;
                return 0;
            }

            h->visible[nbr] = true;
            h->strictly_visible[nbr] = o < 0;
            if (!dynarray_push(&h->visible_list, &nbr) || !dynarray_push(&h->stack, &nbr)) return -1;
        }
    }
    return (int)h->visible_list.N;
}

static int lowest_visible_slot(const s_hull *h)
{
    const int *vl = h->visible_list.items;
    int lowest = vl[0];
    for (int j = 1; j < (int)h->visible_list.N; j++)
        if (vl[j] < lowest) lowest = vl[j];
    return lowest;
}


/* ===== Horizon ===== */

static int extract_horizon_dfs(s_hull *h, int start_face, int *out_Nhorizon)
{
    s_dynarray *horizon = &h->horizon, *horizon_nbr = &h->horizon_nbr;
    horizon->N = 0;
    horizon_nbr->N = 0;
    if (!dynarray_ensure_capacity(&h->stack, h->N_slots)) return 0;
    int *dfs_stack = h->stack.items;

    int top = 0;
    dfs_stack[top++] = start_face;
    h->dfs_visited[start_face] = true;

    while (top > 0) {
        int f = dfs_stack[--top];
        for (int k = 0; k < 3; k++) {
            int nbr = h->adj[f*3+k];
            if (nbr < 0) continue;

            if (h->visible[nbr]) {
                if (!h->dfs_visited[nbr]) { h->dfs_visited[nbr] = true; dfs_stack[top++] = nbr; }
                continue;
            }

            /* Non-visible neighbour: candidate horizon edge (canonical vertex order) */
            int vA = h->faces[f*3+(k+1)%3], vB = h->faces[f*3+(k+2)%3];
            int ca = vA < vB ? vA : vB, cb = vA < vB ? vB : vA;

            bool dup = false;
            int dup_hi = -1;
            int *hz = horizon->items;
            for (int hi = 0; hi < (int)horizon->N; hi += 2)
                if (hz[hi] == ca && hz[hi+1] == cb) { dup = true; dup_hi = hi; break; }

            if (dup) {
                /* Sandwiched face: borders two visible arcs  -- mark it visible.
                 * p is not beyond it, so it is not strictly visible. */
                h->visible[nbr] = true;
                h->strictly_visible[nbr] = false;
                if (!dynarray_push(&h->visible_list, &nbr)) return 0;
                if (!h->dfs_visited[nbr]) { h->dfs_visited[nbr] = true; dfs_stack[top++] = nbr; }
                /* Remove duplicate horizon entry by swapping with last */
                int last2 = (int)horizon->N - 2;
                hz[dup_hi] = hz[last2]; hz[dup_hi+1] = hz[last2+1];
                ((int*)horizon_nbr->items)[dup_hi/2] = ((int*)horizon_nbr->items)[horizon_nbr->N-1];
                horizon->N -= 2; horizon_nbr->N -= 1;
            } else {
                if (!dynarray_push(horizon, &ca)) return 0;
                if (!dynarray_push(horizon, &cb)) return 0;
                if (!dynarray_push(horizon_nbr, &nbr)) return 0;
            }
        }
    }

    *out_Nhorizon = (int)(horizon->N / 2);
    return 1;
}


static void sort_horizon_loop(int *horizon, int *horizon_nbr, int Nhorizon)
{
    for (int j = 0; j < Nhorizon - 1; j++) {
        int tail = horizon[j*2+1];
        for (int k = j+1; k < Nhorizon; k++) {
            if (horizon[k*2+0] != tail && horizon[k*2+1] != tail) continue;
            if (horizon[k*2+1] == tail) {
                int t = horizon[k*2+0]; horizon[k*2+0] = horizon[k*2+1]; horizon[k*2+1] = t;
            }
            if (k != j+1) {
                int te;
                te = horizon[(j+1)*2+0]; horizon[(j+1)*2+0] = horizon[k*2+0]; horizon[k*2+0] = te;
                te = horizon[(j+1)*2+1]; horizon[(j+1)*2+1] = horizon[k*2+1]; horizon[k*2+1] = te;
                int tn = horizon_nbr[j+1]; horizon_nbr[j+1] = horizon_nbr[k]; horizon_nbr[k] = tn;
            }
            break;
        }
    }
}


/* ===== Face management ===== */

static int int_cmp(const void *a, const void *b)
{
    int x = *(const int*)a, y = *(const int*)b;
    return (x > y) - (x < y);
}

/* Empties the lists of the visible faces into one pending list. The faces are taken
 * in slot order (sandwiched faces were appended by the horizon step), each list in
 * order, every node pushed on the front. Points already on the hull are freed. */
static int collect_pending_points(s_hull *h)
{
    int *vl = h->visible_list.items;
    int N_vf = (int)h->visible_list.N;
    qsort(vl, N_vf, sizeof(int), int_cmp);

    s_cl_node *nodes = cl_nodes(h);
    int pending = -1;
    for (int j = 0; j < N_vf; j++) {
        int f = vl[j];
        int node = h->cl_head[f];
        h->cl_head[f] = -1;
        while (node >= 0) {
            int next = nodes[node].next;
            if (h->isused[nodes[node].pid]) {
                cl_free(h, node);
            } else {
                nodes[node].from_strict_face = h->strictly_visible[f];
                nodes[node].next = pending;
                pending = node;
            }
            node = next;
        }
    }
    return pending;
}

/* The visible faces become dead slots and their vertices leave the hull, except the
 * horizon vertices: on a closed surface, a vertex of a visible face that is also on
 * a surviving face lies on the horizon. */
static void delete_visible_faces(s_hull *h, int Nhorizon)
{
    const int *vl = h->visible_list.items;
    int N_vf = (int)h->visible_list.N;

    for (int j = 0; j < N_vf; j++) h->alive[vl[j]] = false;

    for (int j = 0; j < N_vf; j++) {
        int f = vl[j];
        h->visible[f] = h->dfs_visited[f] = false;
        h->isused[h->faces[f*3+0]] = h->isused[h->faces[f*3+1]] = h->isused[h->faces[f*3+2]] = false;
        for (int k = 0; k < 3; k++) {
            int nbr = h->adj[f*3+k];
            if (nbr < 0 || !h->alive[nbr]) continue;
            for (int kk = 0; kk < 3; kk++)
                if (h->adj[nbr*3+kk] == f) h->adj[nbr*3+kk] = -1;
        }
    }

    const int *hz = h->horizon.items;
    for (int j = 0; j < 2*Nhorizon; j++) h->isused[hz[j]] = true;

    h->N_live -= N_vf;
    h->N_dead += N_vf;
}

/* The new face (hA, hB, eye) runs along the horizon edge opposite to its surviving neighbour */
static void orient_new_face(int *faces, int face, int nbr, int hA, int hB)
{
    int k = 0;
    while (faces[nbr*3+k] != hA) k++;
    if (faces[nbr*3+(k+1)%3] == hB) flip_face(faces, face);
}

static int add_faces_from_horizon(s_hull *h, int Nhorizon, int query_pid)
{
    const int *horizon = h->horizon.items, *horizon_nbr = h->horizon_nbr.items;
    int start = h->N_slots;

    /* Phase A: create new faces, init adj to -1 */
    for (int j = 0; j < Nhorizon; j++) {
        int fi = hull_add_slot(h);
        if (fi < 0) {
            fprintf(stderr, "ch_quickhull3D: allocation error in add_faces_from_horizon.\n");
            return 0;
        }
        h->faces[fi*3+0] = horizon[j*2+0]; h->faces[fi*3+1] = horizon[j*2+1]; h->faces[fi*3+2] = query_pid;
        h->adj[fi*3+0] = h->adj[fi*3+1] = h->adj[fi*3+2] = -1;
        h->isused[horizon[j*2+0]] = h->isused[horizon[j*2+1]] = true;
    }
    int *f = h->faces, *a = h->adj;

    /* Phase B: orient new faces */
    for (int j = 0; j < Nhorizon; j++)
        orient_new_face(f, start + j, horizon_nbr[j], horizon[j*2+0], horizon[j*2+1]);

    /* Phase C: wire each new face to its old non-visible neighbour. */
    for (int j = 0; j < Nhorizon; j++) {
        int fi  = start + j;
        int nbr = horizon_nbr[j];
        int hA  = horizon[j*2+0], hB = horizon[j*2+1];

        assert(nbr >= 0 && h->alive[nbr]);
        assert((f[nbr*3+0]==hA||f[nbr*3+1]==hA||f[nbr*3+2]==hA) &&
               (f[nbr*3+0]==hB||f[nbr*3+1]==hB||f[nbr*3+2]==hB));

        int k_q = -1;
        for (int k = 0; k < 3; k++) if (f[fi*3+k] == query_pid) { k_q = k; break; }
        assert(k_q >= 0);
        a[fi*3+k_q] = nbr;

        for (int k = 0; k < 3; k++) {
            if (a[nbr*3+k] != -1) continue;
            int ea = f[nbr*3+(k+1)%3], eb = f[nbr*3+(k+2)%3];
            if ((ea==hA&&eb==hB)||(ea==hB&&eb==hA)) { a[nbr*3+k] = fi; break; }
        }
    }

    /* Phase D: wire adj between consecutive new faces along the horizon loop. */
    for (int j = 0; j < Nhorizon; j++) {
        int fi  = start + j;
        int fi1 = start + (j + 1) % Nhorizon;
        if (a[fi*3+0] != -1 && a[fi*3+1] != -1 && a[fi*3+2] != -1) continue;
        for (int ka = 0; ka < 3; ka++) {
            if (f[fi*3+ka] == query_pid || a[fi*3+ka] != -1) continue;
            int ea = f[fi*3+(ka+1)%3], eb = f[fi*3+(ka+2)%3];
            for (int kb = 0; kb < 3; kb++) {
                if (f[fi1*3+kb] == query_pid || a[fi1*3+kb] != -1) continue;
                int ea2 = f[fi1*3+(kb+1)%3], eb2 = f[fi1*3+(kb+2)%3];
                if ((ea==ea2&&eb==eb2)||(ea==eb2&&eb==ea2)) {
                    a[fi*3+ka] = fi1; a[fi1*3+kb] = fi; goto NEXT_J;
                }
            }
        }
        NEXT_J:;
    }

    return 1;
}

/* Moves the live slots to the front, keeping their order, and rebuilds the eye heap */
static int compact_slots(s_hull *h)
{
    if (!dynarray_ensure_capacity(&h->slot_map, h->N_slots)) return 0;
    int *map = h->slot_map.items;
    int N_live = 0;
    for (int j = 0; j < h->N_slots; j++) map[j] = h->alive[j] ? N_live++ : -1;

    for (int j = 0; j < h->N_slots; j++) {
        if (map[j] < 0) continue;
        int nj = map[j];
        for (int k = 0; k < 3; k++) {
            h->faces[nj*3+k] = h->faces[j*3+k];
            h->adj[nj*3+k]   = h->adj[j*3+k] >= 0 ? map[h->adj[j*3+k]] : -1;
        }
        h->cl_head[nj] = h->cl_head[j];
    }

    h->N_slots = N_live;
    h->N_dead = 0;
    h->eye_heap.N = 0;
    for (int j = 0; j < N_live; j++) {
        h->alive[j] = true;
        h->tested_at[j] = 0;
        h->cl_tail[j] = -1;
        if (!push_list_head(h, j)) return 0;
    }
    return 1;
}

/* Each pending point goes to the list of its farthest visible new face. A point that
 * sees no new face and came from a strictly visible face f is inside the new hull:
 * every point of the segment from it to a point of the relative interior of f, but
 * that end, lies beyond the plane of f, so outside the old hull; if the segment left
 * the new hull it would cross a face it is beyond, which cannot be a surviving face.
 * Points of sandwiched or coplanar faces still try the surviving faces. */
static int repartition_points(s_hull *h, int pending, int first_new_face)
{
    while (pending >= 0) {
        s_cl_node *nodes = cl_nodes(h);
        int next = nodes[pending].next;
        int pid  = nodes[pending].pid;
        s_point p = h->points->p[pid];

        if (!h->isused[pid]) {
            double dist;
            int f = farthest_visible_face(h, first_new_face, h->N_slots, p, &dist);
            if (f >= 0) {
                nodes[pending].dist = dist;
                cl_append(h, f, pending);
                pending = next;
                continue;
            }
            if (!nodes[pending].from_strict_face)
                f = farthest_visible_face(h, 0, first_new_face, p, &dist);
            if (f >= 0) {
                int old_head = h->cl_head[f];
                nodes[pending].dist = dist;
                cl_insert(nodes, h->cl_head, pending, f);
                if (h->cl_head[f] != old_head && !push_list_head(h, f)) return 0;
                pending = next;
                continue;
            }
        }
        /* Interior or already on hull: free the node */
        cl_free(h, pending);
        pending = next;
    }
    return finish_appended_lists(h, first_new_face, h->N_slots);
}


#ifndef NDEBUG
// The following are only compiled / used if in debug mode
static int edge_pair_cmp(const void *pa, const void *pb)
{
    const int *a = pa, *b = pb;
    if (a[0] != b[0]) return a[0] < b[0] ? -1 : 1;
    if (a[1] != b[1]) return a[1] < b[1] ? -1 : 1;
    return 0;
}

static int topology_is_valid(int Nfaces, int *faces, s_dynarray *out_edges)
{
    out_edges->N = 0;
    for (int f=0; f<Nfaces; f++) {
        int a0=faces[f*3+0], a1=faces[f*3+1], a2=faces[f*3+2];
        if (!dynarray_push(out_edges, &(int){a0<a1?a0:a1})) return 0;
        if (!dynarray_push(out_edges, &(int){a0<a1?a1:a0})) return 0;
        if (!dynarray_push(out_edges, &(int){a1<a2?a1:a2})) return 0;
        if (!dynarray_push(out_edges, &(int){a1<a2?a2:a1})) return 0;
        if (!dynarray_push(out_edges, &(int){a2<a0?a2:a0})) return 0;
        if (!dynarray_push(out_edges, &(int){a2<a0?a0:a2})) return 0;
    }
    qsort(out_edges->items, Nfaces*3, sizeof(int)*2, edge_pair_cmp);

    int i = 0, seen_boundary = 0;
    while (i < Nfaces*3) {
        int *start = (int*)dynarray_get_ptr(out_edges, 2*i);
        int run_end = i + 1;
        while (run_end < Nfaces*3) {
            int *curr = (int*)dynarray_get_ptr(out_edges, 2*run_end);
            if (!curr) return -1;
            if (curr[0]!=start[0] || curr[1]!=start[1]) break;
            run_end++;
        }
        int run_len = run_end - i;
        if (run_len < 2) {
            seen_boundary = 1;
        } else if (run_len > 2) {
            fprintf(stderr, "ch_quickhull3D: non-manifold edge (%d,%d) shared by %d faces.\n",
                    start[0], start[1], run_len);
            return 1;
        }
        i = run_end;
    }
    return seen_boundary ? 1 : 0;
}
#endif /* NDEBUG */


/* ===== Main algorithm ===== */

int quickhull_3d(const s_points *in_vertices,
                 bool buff_isused[in_vertices->N],
                 int **out_faces, int *N_out_faces)
{
    if (!in_vertices || !buff_isused || !out_faces || !N_out_faces) return -1;
    *out_faces = NULL; *N_out_faces = 0;
    if (in_vertices->N <= 3) return 0;

    s_hull h;
    int ret;
    if (!hull_init(&h, in_vertices, buff_isused)) {
        fprintf(stderr, "ch_quickhull3D: malloc failed.\n");
        goto error;
    }

    for (int k = 0; k < 4; k++)
        if (hull_add_slot(&h) < 0) { fprintf(stderr, "ch_quickhull3D: malloc failed.\n"); goto error; }
    if (!initial_tetrahedron(in_vertices, buff_isused, h.faces, h.adj)) {
        ret = 0;
        goto cleanup;
    }

    if (!build_initial_conflict_lists(&h)) { fprintf(stderr, "ch_quickhull3D: malloc failed.\n"); goto error; }

    for (;;) {
        /* 0. Compact the slots once the dead ones outnumber the live ones */
        if (h.N_dead > h.N_live && !compact_slots(&h))
            { fprintf(stderr, "ch_quickhull3D: compaction error.\n"); goto error; }

        /* 1. Select the eye point: farthest from any conflict-list face */
        int f_eye = -1;
        int current_id = next_eye_point(&h, &f_eye);
        if (current_id == -1) break;
        if (current_id < 0) { fprintf(stderr, "ch_quickhull3D: eye point error.\n"); goto error; }

        /* 2. Classify faces visible from current_id */
        int N_vf = visible_faces_from_eye(&h, f_eye, in_vertices->p[current_id]);
        if (N_vf == -1) { fprintf(stderr, "ch_quickhull3D: visible_faces error.\n"); goto error; }
        if (N_vf == h.N_live) { fprintf(stderr, "ch_quickhull3D: point sees all faces.\n"); goto error; }
        if (N_vf == 0) { continue; }
        buff_isused[current_id] = true;

        /* 3. Extract horizon (may mark sandwiched faces visible) */
        int Nhorizon;
        if (!extract_horizon_dfs(&h, lowest_visible_slot(&h), &Nhorizon))
            { fprintf(stderr, "ch_quickhull3D: horizon extraction error.\n"); goto error; }
        sort_horizon_loop(h.horizon.items, h.horizon_nbr.items, Nhorizon);

        /* 4. Collect pending points from visible faces' conflict lists (sandwiched ones too) */
        int cl_pending = collect_pending_points(&h);

        /* 5. Delete visible faces */
        delete_visible_faces(&h, Nhorizon);

        /* 6. Add new faces connecting horizon to current_id */
        int first_new_face = h.N_slots;
        if (!add_faces_from_horizon(&h, Nhorizon, current_id))
            { fprintf(stderr, "ch_quickhull3D: add_faces error.\n"); goto error; }

        /* 7. Repartition pending points into conflict lists */
        if (!repartition_points(&h, cl_pending, first_new_face))
            { fprintf(stderr, "ch_quickhull3D: repartition error.\n"); goto error; }
    }

    /* The live faces, in slot order */
    if (!compact_slots(&h)) { fprintf(stderr, "ch_quickhull3D: compaction error.\n"); goto error; }
    int Nfaces = h.N_slots;

#ifndef NDEBUG
    /* Topology check */
    { s_dynarray edges = dynarray_initialize(sizeof(int), 0);
      if (!edges.items) goto error;
      if (topology_is_valid(Nfaces, h.faces, &edges)) {
          write_points_to_csv("problematic.csv", "w", in_vertices);
          fprintf(stderr, "ch_quickhull3D: topology invalid  -- problematic points written to problematic.csv"
                          "\n");
          dynarray_free(&edges); goto error;
      }
      dynarray_free(&edges);
    }
#endif

    *out_faces = realloc(h.faces, Nfaces * 3 * sizeof(int));
    *N_out_faces = Nfaces;
    h.faces = NULL;
    hull_free(&h);
    return 1;

error:
    fprintf(stderr, "ch_quickhull3D: error. Faces N = %d\n", h.N_live);
    ret = -1;
cleanup:
    hull_free(&h);
    *out_faces = NULL; *N_out_faces = 0;
    return ret;
}
