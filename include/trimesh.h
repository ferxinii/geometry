#ifndef _GEOMETRY_TRIMESH_H
#define _GEOMETRY_TRIMESH_H

#include <stdint.h>
#include <stdbool.h>
#include "points.h"
#include "gtests.h"

/*
 * Closed, oriented triangle surface mesh.
 * Structurally identical to s_convh but with no convexity constraint,
 * plus face-face adjacency.
 *
 * Convention: local edge j of face i is the edge OPPOSITE vertex j,
 * i.e. it connects faces[i*3 + (j+1)%3] and faces[i*3 + (j+2)%3].
 */
typedef struct trimesh {
    s_points  points;      /* mesh vertices */
    int       Nf;          /* number of triangular faces */
    int      *faces;       /* flat: [v0,v1,v2, v0',v1',v2', ...], length Nf*3 */
    s_point  *fnormals;    /* one unnormalized outward normal per face, length Nf */
    int      *adjacency;   /* adjacency[i*3 + j] = index of face adjacent to face i
                              across local edge j; -1 if none */
} s_trimesh;

#define trimesh_NAN (s_trimesh){0}

bool      trimesh_is_valid(const s_trimesh *m);

/*
 * True iff the mesh bounds a convex solid. Exact and O(Nf):
 *   - exactly one connected component (disjoint blobs or a shell with an inner
 *     cavity are NOT convex even though every edge may be locally convex);
 *   - every edge locally convex: the far vertex of each neighbouring face lies
 *     on or behind the face plane (exact orient3d; coplanar faces pass).
 * Precondition: the constructors' invariant (closed manifold, consistently
 * outward-oriented) and an embedded surface (no self-intersections; not
 * checked). An inward-oriented mesh can only yield false, never a false true.
 */
bool      trimesh_is_convex(const s_trimesh *m);
void      free_trimesh(s_trimesh *m);
s_trimesh copy_trimesh(const s_trimesh *m);
double    volume_trimesh(const s_trimesh *m);

/*
 * Build from raw arrays. Computes normals and adjacency.
 * Validates: closed manifold (every edge has exactly 2 incident faces).
 * Winding is made consistent via BFS; global outward orientation via
 * the divergence-theorem signed volume.
 * Returns trimesh_NAN on error.
 */
s_trimesh trimesh_from_arrays(const s_point *points, int N_points,
                              const int *faces, int N_faces);

/*
 * Load a closed triangle mesh from a Wavefront OBJ file.
 * Handles v/vt, v/vt/vn, and v//vn face formats; polygonal faces are
 * fan-triangulated.  Normals/adjacency are computed; winding and outward
 * orientation are fixed automatically (same as trimesh_from_arrays).
 * Returns trimesh_NAN on error.
 */
s_trimesh trimesh_from_obj(const char *fname);

/*
 * Exact side of p: TEST_IN, TEST_OUT, or TEST_BOUNDARY (p on a face). Parity
 * of the crossings of a segment from p to a point outside the bbox, exact
 * predicates; a segment through an edge or a vertex is replaced by the next
 * of a fixed list of directions. TEST_ERROR (stderr) if the list runs out.
 * O(Nf). Precondition: closed surface (the constructors' invariant).
 */
e_geom_test point_in_trimesh(const s_trimesh *m, s_point p);

/* ---- inside-classification grid -----------------------------------------
 *
 * Exact point_in_trimesh for MANY queries against the SAME mesh, O(1) away
 * from the surface. On a uniform voxel grid:
 *   - every voxel the surface might touch (triangle-box test with a margin
 *     that covers the rounding of the test and of the query's voxel index)
 *     is SURFACE and keeps the list of those faces;
 *   - the other voxels form 6-connected components, each labeled by one
 *     point_in_trimesh at a voxel of it.
 * A query in a labeled voxel returns its label. In a SURFACE voxel it tests
 * the voxel's faces for TEST_BOUNDARY, else counts the crossings of a short
 * segment to the nearest labeled voxel along an axis, against the faces of
 * the voxels in between; only when every such segment is degenerate does it
 * call point_in_trimesh. */
typedef struct trimesh_inside_grid {
    s_point   origin;      /* min corner of the padded grid */
    double    cell;        /* cubic voxel edge length */
    int       nx, ny, nz;
    s_point   lo, hi;      /* bbox of the mesh */
    uint8_t  *label;       /* nx*ny*nz, x-fastest: 0 OUTSIDE, 1 INSIDE, 2 SURFACE */
    uint64_t *surf_bits;   /* SURFACE voxels as bits ... */
    uint32_t *surf_rank;   /* ... and the number of them before each 64-bit word */
    int       N_surf;
    int      *face_start;  /* N_surf + 1: faces of the r-th SURFACE voxel are */
    int      *face_id;     /* face_id[face_start[r] .. face_start[r+1]-1] */
} s_trimesh_inside_grid;

/* Build the grid at resolution res voxels along the longest bbox axis
 * (res <= 0 -> 128, at most 10000). Returns 1 on success, 0 on error
 * (degenerate bbox, allocation failure, a component that cannot be labeled);
 * on error *g is zeroed and safe to _free. */
int  trimesh_inside_grid_build(const s_trimesh *m, int res,
                               s_trimesh_inside_grid *g);

/* Equal to point_in_trimesh(m, p) for every p. m must be the mesh the grid
 * was built from. */
e_geom_test point_in_trimesh_grid(const s_trimesh_inside_grid *g, const s_trimesh *m,
                                  s_point p);

void trimesh_inside_grid_free(s_trimesh_inside_grid *g);

/* ---- degenerate-face repair --------------------------------------------
 *
 * Collapse-based repair of near-degenerate faces on a CLOSED MANIFOLD mesh.
 * A face is degenerate when its thinness q = 2*area / Lmax^2 falls below
 * q_min; the repair collapses the face's SHORTEST edge to its midpoint,
 * guarded by
 *   - the link condition (link(a) ^ link(b) == the two vertices opposite the
 *     edge), which preserves the closed-manifold invariant,
 *   - a normal flip guard (no incident face may reverse orientation),
 *   - a hard displacement bound: edges longer than
 *     max_collapse_len * bbox_diagonal are never collapsed.
 * Rounds repeat until a fixed point (or max_rounds, with a stderr warning).
 * Anything unfixable under the guards is left in place and counted in
 * stats->n_unfixable.
 *
 * NOTE: a vertex-onto-edge "weld" operation (for cap faces whose apex hovers
 * over a non-incident edge) was considered and deliberately left out:
 * calibration over the motivating datasets (Voronoi-cut lung cells) found no
 * cap faces in any input -- all degeneracies are blades with a microscopic
 * base edge, which the collapse removes.  Add the weld only if a real input
 * ever needs it.
 *
 * Geometric side effects are bounded and reported: every displaced vertex
 * moves by at most max_collapse_len * bbox_diag / 2 (stats->max_displacement
 * has the realized maximum) and stats->volume_drift the realized |dV|.
 *
 * Intended use: consumers that need a well-conditioned APPROXIMATION of the
 * surface (e.g. medial-axis computation, tetrahedralization oracles).  Do NOT
 * feed repaired surfaces to consumers that require the exact input geometry
 * (volume accounting, watertight cell partitions): independently repaired
 * neighbouring cells are NOT cross-cell consistent.
 */
typedef struct {
    double q_min;            /* face thinness threshold (0 disables repair)  */
    double max_collapse_len; /* max collapsible edge length, relative to the
                                bbox diagonal                                */
    int    max_rounds;
} s_trimesh_repair_opts;

#define TRIMESH_REPAIR_DEFAULTS     (s_trimesh_repair_opts){ .q_min = 1e-3, .max_collapse_len = 1e-2,                              .max_rounds = 50 }

typedef struct {
    int    n_collapses;
    int    n_rounds;
    int    n_unfixable;       /* degenerate faces left (guards refused)      */
    double max_displacement;  /* absolute                                    */
    double volume_drift;      /* |V_out - V_in|                              */
} s_trimesh_repair_stats;

/* Returns a NEW mesh (input untouched) satisfying the same closed-manifold
 * postcondition as the constructors.  opts == NULL uses the defaults;
 * stats == NULL is allowed.  Returns trimesh_NAN on error (invalid input or
 * allocation failure). */
s_trimesh trimesh_repaired(const s_trimesh *in,
                           const s_trimesh_repair_opts *opts,
                           s_trimesh_repair_stats *stats);

#endif
