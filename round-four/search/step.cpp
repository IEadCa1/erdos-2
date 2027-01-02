// Proposal code only, no positive-definiteness claim.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>

using real = double;
template <int n> inline void plus(real *__restrict x, const real *__restrict y, real c) {
    for (int k = 0; k < n; k++)
        x[k] += c * y[k];
}
template <int n> inline real inner(const real *__restrict a, const real *__restrict b) {
    real dot = 0;
    for (int k = 0; k < n; k++)
        dot += a[k] * b[k];
    return dot;
}
template <int n>
void sparse(int order, const int *i, const int *j, const real *w, const real *X, real *Y) {
    for (int a = 0; a < order; a++) {
        real v[n] = {};
        for (int z = i[a]; z < i[a + 1]; z++) {
            plus<n>(v, X + j[z] * n, w[z]);
        }
        for (int k = 0; k < n; k++)
            Y[a * n + k] = v[k];
    }
}
template <int n>
double box(int m, int split, double mu, double heat, const int *ij, const real *p,
           const real *v, const real *X0, const real *X3, const real *X1, const real *X2,
           real *Y0, real *Y3, real *Y1, real *Y2, real *out) {
    double value = 0.;
    for (int t = 0; t < m; t++) {
        int a = ij[2 * t] * n, b = ij[2 * t + 1] * n;
        const real cap = p[t * 4], orig = p[4 * t + 1], loss = p[4 * t + 2],
                   rate = p[4 * t + 3], u = v[t];
        const real gradient =
            1. - loss + mu * inner<n>(X0 + a, X0 + b) + (1. - mu) * inner<n>(X3 + a, X3 + b) +
            2. * inner<n>(X1 + a, X1 + b) + (t >= split ? 4. * inner<n>(X2 + a, X2 + b) : 0.);
        const real step = heat * rate;
        const real x = std::min(cap, std::max(real(0), u + step * gradient));
        const real delta = (x - orig) * .5;
        value += (x - orig) * gradient - (x - u) * (x - u) / std::max(real(1.e-33), 2 * step);
        out[t] = x;
        if (!delta)
            continue;
        plus<n>(Y0 + a, X0 + b, delta);
        plus<n>(Y0 + b, X0 + a, delta);
        plus<n>(Y3 + a, X3 + b, delta);
        plus<n>(Y3 + b, X3 + a, delta);
        plus<n>(Y1 + a, X1 + b, delta);
        plus<n>(Y1 + b, X1 + a, delta);
        if (t >= split) {
            plus<n>(Y2 + a, X2 + b, delta);
            plus<n>(Y2 + b, X2 + a, delta);
        }
    }
    return value;
}
#define ranks(F)                                                                             \
    switch (n) {                                                                             \
    case 8:                                                                                  \
        return F(8);                                                                         \
    case 12:                                                                                 \
        return F(12);                                                                        \
    case 16:                                                                                 \
        return F(16);                                                                        \
    case 20:                                                                                 \
        return F(20);                                                                        \
    case 24:                                                                                 \
        return F(24);                                                                        \
    case 28:                                                                                 \
        return F(28);                                                                        \
    case 32:                                                                                 \
        return F(32);                                                                        \
    case 36:                                                                                 \
        return F(36);                                                                        \
    case 40:                                                                                 \
        return F(40);                                                                        \
    case 48:                                                                                 \
        return F(48);                                                                        \
    case 52:                                                                                 \
        return F(52);                                                                        \
    case 44:                                                                                 \
        return F(44);                                                                        \
    default:                                                                                 \
        std::abort();                                                                        \
    }
extern "C" double shift(int n, int m, int split, double mu, double heat, const int *ij,
                        const real *p, const real *v, const real *X0, const real *X3,
                        const real *X1, const real *X2, real *Y0, real *Y3, real *Y1,
                        real *Y2, real *out) {
#define jump(k) box<k>(m, split, mu, heat, ij, p, v, X0, X3, X1, X2, Y0, Y3, Y1, Y2, out)
    ranks(jump)
}
extern "C" void mult(int n, int order, const int *i, const int *j, const real *w,
                     const real *X, real *Y) {
#define multiply(k) sparse<k>(order, i, j, w, X, Y)
    ranks(multiply)
}
