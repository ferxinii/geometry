#ifndef PREDICATES_SHEWCHUK_H
#define PREDICATES_SHEWCHUK_H

/* Shewchuk's adaptive insphere: positive if pe is inside the sphere through
 * pa, pb, pc, pd (positively oriented), negative outside, zero on it. Exact
 * under round-to-nearest when no operation underflows or overflows. */
double shewchuk_insphere(double *pa, double *pb, double *pc, double *pd, double *pe);

#endif
