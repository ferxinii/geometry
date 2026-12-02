#include "boost/geometry/extensions/generic_robust_predicates/strategies/cartesian/detail/expression_tree.hpp"
#include "boost/geometry/extensions/generic_robust_predicates/strategies/cartesian/detail/expressions.hpp"
#include "boost/geometry/extensions/generic_robust_predicates/strategies/cartesian/detail/forward_error_bound.hpp"
#include "boost/geometry/extensions/generic_robust_predicates/strategies/cartesian/detail/stage_d.hpp"
#include "boost/geometry/extensions/generic_robust_predicates/strategies/cartesian/detail/staged_predicate.hpp"

#include <cmath>
#include <vector>
#include "predicates_lp.h"

namespace grp = boost::geometry::detail::generic_robust_predicates;
namespace mp  = boost::mp11;


// ===========================================================================
// Points instead of signs: the point where three constraint boundaries meet.
// Cramer's rule relative to the seed s: X - s = n / (2 D), with n and D
// polynomials in the input. They are evaluated in floating point together with
// the library's forward error bound; the point is kept if the error proven for
// X - s is at most LP3_POINT_TOL * |X - s|_inf. Otherwise n and D are evaluated
// exactly (expansions) and only the last sums and quotients are rounded: each
// expansion is nonoverlapping and summed in increasing magnitude, so it is within
// about 1 ulp of its exact value; after the one division q_k = n_k / D is within
// about 3u |q_k| <= 3u max|q|, far below LP3_POINT_TOL max|q| (u = 2^-53).
// ===========================================================================

namespace lp3_point_impl {

template <int N>
struct int_const : grp::static_constant_interface<double> {
    static constexpr double value = static_cast<double>(N);
    static constexpr bool non_negative = (N >= 0);
};

// Float values v[] of several expressions (shared subexpressions evaluated once)
// and bounds e[] of their errors. The library's bound is meant for a sign: it
// leaves out the rounding of the last sum, added here as 2^-52 |v|.
template <typename... Ex>
struct values {
    template <typename X> using bound = grp::forward_error_bound_expression<X{}, double, grp::robust_rules<true>>;
    template <typename X> using nodes = mp::mp_remove_if<mp::mp_unique<grp::post_order<X>>, grp::is_leaf>;
    using all = mp::mp_unique<mp::mp_append<nodes<Ex>..., nodes<bound<Ex>>...>>;

    template <typename... A>
    static void approx(double *v, double *e, const A &...a)
    {
        std::array<double, sizeof...(A)> in{{a...}};
        std::array<double, mp::mp_size<all>::value> r;
        grp::evaluate_expressions(in, r, all{});
        int i = 0;
        ((v[i] = r[mp::mp_find<all, Ex>::value],
          e[i] = r[mp::mp_find<all, bound<Ex>>::value] + 0x1p-52 * std::fabs(v[i]), i++), ...);
    }
};

// Exact value of X, rounded once (about 1 ulp). stage_d keeps only the top term of
// the LAST operation (enough for a sign): X + _1 is evaluated and X read in full.
// That last operation writes up to size(X) + 1 terms, while stage_d counts one.
template <typename X>
struct exact_value {
    using stage = grp::stage_d<X{} + grp::_1, double>;
    using idx   = mp::mp_find<typename stage::evals, X>;
    static constexpr std::size_t results_size = stage::results_size + grp::expansion_size<X>::value;
    static constexpr std::size_t beg = mp::mp_at<typename stage::accumulated_sizes, idx>::value;
    static constexpr std::size_t len = mp::mp_at<typename stage::sizes, idx>::value;

    template <typename... A>
    static double get(const A &...a)
    {
        static thread_local std::vector<double> buf(results_size);
        double *b = buf.data();
        for (std::size_t k = 0; k < len; k++) b[beg + k] = 0.0;   // unused tail (zero elimination)
        grp::eval_expansions<typename stage::evals, typename stage::sizes,
                             typename stage::accumulated_sizes, double *, double, false,
                             grp::default_zero_elimination_policy,
                             grp::default_fast_expansion_sum_policy>(b, b + results_size, a...);
        double sum = 0.0;
        for (std::size_t k = 0; k < len; k++) sum += b[beg + k];  // increasing magnitude
        return sum;
    }
};

// Point s + (NX, NY, NZ) / (2 D); a = the arguments of the expressions, s first.
// With v, e = value and bound, |v/vD - n/D| <= (e + |v/vD| eD) / (|vD| - eD). The
// factor 9/8, 2^-50 |q| and 2^-1000 cover the roundings (and underflows) of the
// test itself and of q. An inf or a NaN anywhere is never accepted.
template <typename NX, typename NY, typename NZ, typename D, typename... A>
static int point(double out[3], double sx, double sy, double sz, const A &...a)
{
    double v[4], e[4], q[3], m = 0.0;
    values<NX, NY, NZ, D>::approx(v, e, sx, sy, sz, a...);
    double dl = std::fabs(v[3]) - e[3];
    for (int k = 0; k < 3; k++) { q[k] = v[k] / v[3]; m = std::fmax(m, std::fabs(q[k])); }
    bool ok = dl > 0 && std::isfinite(m);
    for (int k = 0; k < 3 && ok; k++)
        ok = 1.125 * ((e[k] + std::fabs(q[k]) * e[3]) / dl) + 0x1p-50 * std::fabs(q[k]) + 0x1p-1000
             <= LP3_POINT_TOL * m;
    if (!ok) {
        double d = exact_value<D>::get(sx, sy, sz, a...);
        if (d == 0) return 0;
        q[0] = exact_value<NX>::get(sx, sy, sz, a...) / d;
        q[1] = exact_value<NY>::get(sx, sy, sz, a...) / d;
        q[2] = exact_value<NZ>::get(sx, sy, sz, a...) / d;
    }
    out[0] = sx + 0.5 * q[0]; out[1] = sy + 0.5 * q[1]; out[2] = sz + 0.5 * q[2];
    return 1;
}

}  // namespace lp3_point_impl


// ---------------------------------------------------------------------------
// lp3_point_SSS -- Voronoi vertex. 2 (X-s).(ti-s) = |ti-s|^2 + ws - wi.
// Inputs: s(_1-_3), t1(_4-_6), t2(_7-_9), t3(_10-_12), ws,w1,w2,w3(_13-_16)
// ---------------------------------------------------------------------------
namespace lp3_point_SSS_impl {
    constexpr auto ax = grp::_4  - grp::_1;
    constexpr auto ay = grp::_5  - grp::_2;
    constexpr auto az = grp::_6  - grp::_3;
    constexpr auto bx = grp::_7  - grp::_1;
    constexpr auto by = grp::_8  - grp::_2;
    constexpr auto bz = grp::_9  - grp::_3;
    constexpr auto cx = grp::_10 - grp::_1;
    constexpr auto cy = grp::_11 - grp::_2;
    constexpr auto cz = grp::_12 - grp::_3;
    constexpr auto ra = (ax*ax + (ay*ay + az*az)) + (grp::_13 - grp::_14);
    constexpr auto rb = (bx*bx + (by*by + bz*bz)) + (grp::_13 - grp::_15);
    constexpr auto rc = (cx*cx + (cy*cy + cz*cz)) + (grp::_13 - grp::_16);

    constexpr auto nx = ra*(by*cz - bz*cy) + (rb*(cy*az - cz*ay) + rc*(ay*bz - az*by));
    constexpr auto ny = ra*(bz*cx - bx*cz) + (rb*(cz*ax - cx*az) + rc*(az*bx - ax*bz));
    constexpr auto nz = ra*(bx*cy - by*cx) + (rb*(cx*ay - cy*ax) + rc*(ax*by - ay*bx));
    constexpr auto d  = ax*(by*cz - bz*cy) + (ay*(bz*cx - bx*cz) + az*(bx*cy - by*cx));
}

extern "C" int lp3_point_SSS(double sx, double sy, double sz,
                             double t1x, double t1y, double t1z,
                             double t2x, double t2y, double t2z,
                             double t3x, double t3y, double t3z,
                             double ws, double w1, double w2, double w3, double X[3])
{
    using namespace lp3_point_SSS_impl;
    return lp3_point_impl::point<std::remove_cv_t<decltype(nx)>, std::remove_cv_t<decltype(ny)>,
                                 std::remove_cv_t<decltype(nz)>, std::remove_cv_t<decltype(d)>>(
                X, sx,sy,sz, t1x,t1y,t1z, t2x,t2y,t2z, t3x,t3y,t3z, ws,w1,w2,w3);
}


// ---------------------------------------------------------------------------
// lp3_point_TSS -- Voronoi edge of s, t1, t2 and the plane AQR with normal
// c = (Q-A) x (R-A): 2 (X-s).c = 2 c.(A-s).
// Inputs: s(_1-_3), t1(_4-_6), t2(_7-_9), A(_10-_12), Q(_13-_15), R(_16-_18),
//         ws,w1,w2(_19-_21)
// ---------------------------------------------------------------------------
namespace lp3_point_TSS_impl {
    constexpr auto ax = grp::_4  - grp::_1;
    constexpr auto ay = grp::_5  - grp::_2;
    constexpr auto az = grp::_6  - grp::_3;
    constexpr auto bx = grp::_7  - grp::_1;
    constexpr auto by = grp::_8  - grp::_2;
    constexpr auto bz = grp::_9  - grp::_3;
    constexpr auto dQAx = grp::_13 - grp::_10;
    constexpr auto dQAy = grp::_14 - grp::_11;
    constexpr auto dQAz = grp::_15 - grp::_12;
    constexpr auto dRAx = grp::_16 - grp::_10;
    constexpr auto dRAy = grp::_17 - grp::_11;
    constexpr auto dRAz = grp::_18 - grp::_12;
    constexpr auto cx = dQAy*dRAz - dQAz*dRAy;
    constexpr auto cy = dQAz*dRAx - dQAx*dRAz;
    constexpr auto cz = dQAx*dRAy - dQAy*dRAx;
    constexpr auto two = lp3_point_impl::int_const<2>{};
    constexpr auto ra = (ax*ax + (ay*ay + az*az)) + (grp::_19 - grp::_20);
    constexpr auto rb = (bx*bx + (by*by + bz*bz)) + (grp::_19 - grp::_21);
    constexpr auto rc = two*(cx*(grp::_10 - grp::_1) + (cy*(grp::_11 - grp::_2) + cz*(grp::_12 - grp::_3)));

    constexpr auto nx = ra*(by*cz - bz*cy) + (rb*(cy*az - cz*ay) + rc*(ay*bz - az*by));
    constexpr auto ny = ra*(bz*cx - bx*cz) + (rb*(cz*ax - cx*az) + rc*(az*bx - ax*bz));
    constexpr auto nz = ra*(bx*cy - by*cx) + (rb*(cx*ay - cy*ax) + rc*(ax*by - ay*bx));
    constexpr auto d  = ax*(by*cz - bz*cy) + (ay*(bz*cx - bx*cz) + az*(bx*cy - by*cx));
}

extern "C" int lp3_point_TSS(double Ax, double Ay, double Az,
                             double Qx, double Qy, double Qz,
                             double Rx, double Ry, double Rz,
                             double sx, double sy, double sz,
                             double t1x, double t1y, double t1z,
                             double t2x, double t2y, double t2z,
                             double ws, double w1, double w2, double X[3])
{
    using namespace lp3_point_TSS_impl;
    return lp3_point_impl::point<std::remove_cv_t<decltype(nx)>, std::remove_cv_t<decltype(ny)>,
                                 std::remove_cv_t<decltype(nz)>, std::remove_cv_t<decltype(d)>>(
                X, sx,sy,sz, t1x,t1y,t1z, t2x,t2y,t2z, Ax,Ay,Az, Qx,Qy,Qz, Rx,Ry,Rz, ws,w1,w2);
}


// ---------------------------------------------------------------------------
// lp3_point_TTS -- line AB and the bisector of s, t: X = A + n/(2d) (B-A),
// n = |t-s|^2 + ws - wt - 2 (t-s).(A-s), d = (t-s).(B-A).
// Inputs: s(_1-_3), t(_4-_6), A(_7-_9), B(_10-_12), ws,wt(_13-_14)
// ---------------------------------------------------------------------------
namespace lp3_point_TTS_impl {
    constexpr auto bx = grp::_4  - grp::_1;
    constexpr auto by = grp::_5  - grp::_2;
    constexpr auto bz = grp::_6  - grp::_3;
    constexpr auto ax = grp::_7  - grp::_1;
    constexpr auto ay = grp::_8  - grp::_2;
    constexpr auto az = grp::_9  - grp::_3;
    constexpr auto ex = grp::_10 - grp::_7;
    constexpr auto ey = grp::_11 - grp::_8;
    constexpr auto ez = grp::_12 - grp::_9;
    constexpr auto two = lp3_point_impl::int_const<2>{};
    constexpr auto n = ((bx*bx + (by*by + bz*bz)) + (grp::_13 - grp::_14))
                     - two*(bx*ax + (by*ay + bz*az));
    constexpr auto d = bx*ex + (by*ey + bz*ez);
}

extern "C" int lp3_point_TTS(double Ax, double Ay, double Az,
                             double Bx, double By, double Bz,
                             double sx, double sy, double sz,
                             double tx, double ty, double tz,
                             double ws, double wt, double X[3])
{
    using namespace lp3_point_impl;
    using N = std::remove_cv_t<decltype(lp3_point_TTS_impl::n)>;
    using D = std::remove_cv_t<decltype(lp3_point_TTS_impl::d)>;
    const double ex = Bx - Ax, ey = By - Ay, ez = Bz - Az;
    const double L = std::fmax(std::fabs(ex), std::fmax(std::fabs(ey), std::fabs(ez)));
    double v[2], e[2];
    values<N, D>::approx(v, e, sx,sy,sz, tx,ty,tz, Ax,Ay,Az, Bx,By,Bz, ws,wt);
    double dl = std::fabs(v[1]) - e[1], lam = v[0] / v[1];
    X[0] = Ax + 0.5*lam*ex; X[1] = Ay + 0.5*lam*ey; X[2] = Az + 0.5*lam*ez;
    double m = std::fmax(std::fabs(X[0] - sx), std::fmax(std::fabs(X[1] - sy), std::fabs(X[2] - sz)));
    // the error of lam moves X along AB
    if (dl > 0 && L <= 0x1p1000 && std::isfinite(m) &&
        1.125 * ((e[0] + std::fabs(lam) * e[1]) / dl) * L + 0x1p-1000 <= LP3_POINT_TOL * m) return 1;
    double d = exact_value<D>::get(sx,sy,sz, tx,ty,tz, Ax,Ay,Az, Bx,By,Bz, ws,wt);
    if (d == 0) return 0;
    lam = exact_value<N>::get(sx,sy,sz, tx,ty,tz, Ax,Ay,Az, Bx,By,Bz, ws,wt) / d;
    X[0] = Ax + 0.5*lam*ex; X[1] = Ay + 0.5*lam*ey; X[2] = Az + 0.5*lam*ez;
    return 1;
}
