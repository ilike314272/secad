#pragma once
#include <pgmath/pgmath.h>

#include <vector>

#include "pgprob/pgprob.h"

namespace pgp {
/** The normal score with probability p below and q = 1 - p above. */
double normal_quantile(double p, double q);
/** Replace a symmetric positive definite n x n matrix by its inverse. */
bool invert(size_t n, std::vector<double> &a);
}  // namespace pgp
